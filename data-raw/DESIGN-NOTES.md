# Design notes: batching and parallelisation of GMM-OT

Internal notes on how `bot` computes GMM-OT distances and barycenters, what
the measured bottlenecks are, and what the batched mean implementation
replaces. The vignettes describe the current user-facing behaviour; this file
records measurements and design reasoning (including dead ends) that are not
apparent from the code.

## 1. Efficiency diagnosis (measured on macOS arm64, 14 cores)

Two workloads were profiled end-to-end (sequential vs. mizu pool with 2/4/8
workers):

|     | seq | 2w  | 4w  | 8w  |
| --- | --- | --- | --- | --- |
| **dist** (192 streamlines, 18336 pairs, P 176-256) | 102.9 s | 1.71× | 3.13× | 5.56× |
| **dist** (96 streamlines, 4560 pairs, P 128-192) | 21.8 s | 1.77× | 3.28× | 5.70× |
| **dist** (48 streamlines, 1128 pairs, P 80-120) | 4.1 s | 1.77× | 3.31× | 5.37× |
| **mean** (60 streamlines, 150 points, k=4) | 17.6 s | 0.91× | 1.75× | 3.24× |
| **mean** (20 streamlines, 50 points, k=4, batched) | 2.0 s | 0.91× | 1.73× | 3.05× |

### Findings

1. **numpy is Accelerate-single-threaded** (not OpenBLAS). Setting
   `OMP_NUM_THREADS=''` reproduces the recorded 8-worker numbers, so there is
   no BLAS oversubscription.

2. **dist**: per-pair cost is ~3.6-5.6 ms (grows with P: 3.63 ms at
   P 80-120, 4.78 ms at P 128-192, 5.61 ms at P 176-256), all inside Python;
   the R loop and mizu dispatch are negligible (1128 no-op tasks = 0.5 ms; a
   1-worker pool ratio is 1.033). The 8-worker observed/ideal ratio is
   constant ~1.4× across bundle sizes (1.49× at 1128 pairs, 1.40× at 4560
   pairs, 1.44× at 18336 pairs) — a fixed ~1.4× cross-worker contention (8
   Python processes sharing 14 cores/memory bandwidth). Not an R bug, not
   fixable in R.

   **OS scheduling options were investigated and rejected**: this machine is
   an M-series with 10 P-cores + 4 E-cores (14 logical); supply of P-cores is
   the throughput limit (not per-core assignment, which only matters at 8+).
   macOS exposes no unprivileged core-affinity API (`taskset`/`taskpolicy`
   absent from PATH; `setpriority(2)`/`psnice` raises are EACCES for the bot
   case, as tested). Darwin's scheduler already migrates threads among cores
   at µs granularity and idles nothing on a busy machine, so pinning would
   only add EACCES and admin complexity. The measured workers-per-count
   scaling (`1.77×/3.31×/5.37×` at 2/4/8 workers for the 48-streamline
   bundle; `1.71×/3.13×/5.56×` for the 192-streamline one) is directly
   workers-vs-cores, not affinity. Decision: keep `.n_chunks = n_workers`,
   cap workers at 8 (≈10 P-cores minus booking), and let the OS schedule.
   No OS-level priority or affinity changes are planned; the fixed 1.4× is
   scheduler/syscall/memory-bandwidth contention across processes and is not
   reducible from R or Python without (unavailable) root privileges.
   Revisit only if profiling on a Linux/HPC build shows measurable gain.
   Contention clock: each worker runs its own Python interpreter (the GIL is
   per-process, so there is no shared-GIL; the fixed overhead is scheduler +
   syscall + memory-bandwidth contention across independent processes).

3. **mean (old, per-point)**: per-point solve = 554 ms sequential (K=20,
   k=4, 100 iterations). Decomposition: 100 rounds × (K=20 plans @ ~0.07 ms
   each + projection 0.16 ms) = 0.22 s, plus **~0.33 s (60%) per-round
   `get_backend`/`emd()` dispatch overhead**. The inner
   `bures_barycenter_fixpoint` (from `ot.gaussian`, default 1000 iterations ×
   2 `sqrtm` each) dominates: 5.0 ms/round × 100 = 0.5 s per point.

4. **mean parallel ceiling (batched)**: an initial pool implementation
   mapped `seq_len(P)` over the pool, but mizu's default routing calls the
   mapped function once per *element*, so each worker solved one point per
   call — a full fixed-point iteration with a Python bridge round trip
   (~0.25 s per 1-point call vs ~0.116 s/pt batched). That made pool 2
   *slower* than sequential (~0.9×, flat across all sizes) and capped pool 8
   at ~3.1×; the apparent "speedup ≈ workers/2.3" was just the per-call
   overhead spread over more workers. Fix: map over contiguous index slices
   (`.point_slices()`), so each call batch-solves a whole slice in one
   Python call. With slices, pool 2 reaches ~1.9× (S=60, P=150) and the
   parallel mean stays bit-for-bit identical to sequential (`tolerance = 0`).
   Raw compute parallelises cleanly (two standalone Python processes each
   ran the full 150-pt compute concurrently with zero contention), so the
   remaining scaling limits are mizu's per-call shipping overhead and the
   8-core ceiling shared with `dist()`.

5. **`gmm_ot_plan`** = `dist_bures_squared` (~0.053 ms, 70% of the cost) +
   the public `emd()` wrapper (~0.019 ms; the raw `emd_c` is only 0.003 ms).

## 2. Design: batched GMM-OT loss (merged in `2b6ff3e` etc.)

The distance work batches *all* point pairs of a streamline pair into one
Python call (`batched_gmm_ot_loss` in `inst/python/gmm_ot.py`), and the bundle
pairwise map resolves each streamline's GMM views and batch arrays once per
worker (`R/distance.R`), plus a per-streamline cache. This removed the
per-pair R-side assembly cost, which dominates when the per-pair solve is
fast.

Inside Python the per-point OT solves call POT's low-level `emd_c()` directly
(public `emd2()` as fallback), removing the GIL-serialized Python wrapper
dispatch. `emd_c` vs `emd2` plans are bit-identical; only speed differs.

## 3. Design: batched GMM-OT barycenter (new in this branch)

The mean streamline computes, at every resampled position, the GMM-OT
barycenter of the bundle's per-point GMMs with POT's fixed-point solver. The
per-point solves are independent fixed-point iterations, so they can be
*batched* over the P positions in one Python call:

- `batched_gmm_barycenter` (`inst/python/gmm_ot.py`) runs the same rounds as
  `gmm_barycenter_fixed_point` (bures distances → `emd_c` plans → euclidean
  projection → inner Bures fixed point), but with the point dimension vectorised:
  per round it computes one batched `(P, k_ref, k_src)` plan per streamline and
  one batched `(P·k_ref)` inner Bures solve.
- The batch is **bit-for-bit invariant to how the P points are split across
  calls** (all per-(point, component) work is independent), so distributing
  the points over a mizu pool reproduces the sequential result exactly.
- Measured: batched 2.06 s vs POT per-point 20.88 s for P=50, K=20, k=4,
  100 iterations (**~10× faster**); means max diff 0.0, covariances max diff
  8.9e-8 (the inner Bures fixed point stops per slice at eps=1e-7, same
  convergence floor as POT itself).

### Correctness notes (all verified)

- `_batched_bures_squared` matches `ot.gmm.dist_bures_squared` to 3.5e-15;
  `_sqrtm_batch` matches `NumpyBackend.sqrtm` exactly.
- emd vs emd_c plans bit-identical.
- Batch-composition invariance verified: `batched(50) == batched(25+25)`,
  diff exactly 0, so pool-parallel mean == sequential mean.
- The barycenter keeps the **reference** streamline's component count; sources
  with different counts are zero-padded to a common `k_src` and transported
  with `(k_ref, k_src)` plans (as POT's per-point solver does).
- `w_bar` is uniform, matching POT's default when the per-point path passes
  `w_bar = NULL`. Using the reference's own weights would change the plans and
  the result (caught by the k=2 identical-bundle test).

### Vendored / linked code provenance and license (addendum)

`inst/python/gmm_ot.py` links **POT's** `emd_c` (network simplex) as the
hot path with `emd2()` fallback; the batched barycenter uses the same
`emd_c` plans. Full license note:

- POT (`ot` package) is **MIT** — confirmed in
  `pot-0.9.7.post1.dist-info/licenses/LICENSE` (MIT, POT contributors).
- The `emd_c` symbol resolves to `ot.lp.emd_wrap`, a compiled extension of
  **MIT POT** origin; POT's network simplex is authored by Rémi Flamary
  (`_network_simplex.py` header is MIT) and is *not* LEMON-derived in this
  version. No LEMON/Boost headers or sources are present in POT 0.9.7.
- `ot.gmm.gmm_ot_loss` itself calls `emd2` internally (`from .lp import
  emd2`), so the same linkage POT uses for GMM-OT is exactly the linkage
  `bot` uses. Runtime-linking a MIT library's function does not create
  obligations under POT's MIT terms (MIT permits use without notice).
- No code is vendored: `bot` ships *none* of POT, LEMON, or numpy; it only
  imports at runtime (MIT). No redistribution triggers the "vendored code"
  memory rule — this is a runtime dependency on an MIT package, not an
  embedding.
- ACTION: if an HPC/user site reports a LEMON-derived POT (`<0.9` or a
  distro build), the license note still holds (LEMON is BSD-3), but record
  the exact solver provenance there before filing.[^1]

[^1]: LEMON (LEMON Graph Library) is BSD-3-Clause; POT's historical
      `emd_wrap.cpp` carried `// Copyright (c) 2012, LEMON project` headers.
      POT 0.9.7's pure-Python network simplex has no LEMON header, and the
      compiled `emd_wrap.so` contains no LEMON strings, so we see no LEMON
      headers in the installed package. The note above is defensive.

## R/Python bridge gotchas (reticulate)

- `import_main(convert = FALSE)` returns an opaque Python tuple; `res[[1]]` on
  it indexes Python-style and raises "tuple index out of range". Convert with
  `py_to_r()` first, then use R list indexing.
- A batched result sliced per point, `res$means[j, , , drop = FALSE]`, keeps a
  leading singleton `(1, K, d)`; reshape explicitly to `(K, d)` so downstream
  `nrow()` sees K, not 1.
- POT mutates its init arrays in place — initialise from copies (`.as_py`
  forces a writable numpy copy).

## Batch/fallback boundaries

`mean()` ships two parallel paths: `.mean_barycenters_batched` (constant
reference component counts; maps `.point_slices(P, n_workers)` so each worker
batch-solves one slice of points in a single Python call; result is
bit-for-bit identical to sequential) and `.mean_barycenters_bypoint`
(variable counts; one task per point, `.n_chunks = P`; takes the same `pool`
argument). The slice-list routing is required: mizu's default routing invokes
the mapped function once per element, so mapping `seq_len(P)` directly would
solve each point in its own Python call (measured ~2× slower per point than
the batched solve; see finding 4). `.mean_barycenters_bypoint` intentionally
keeps per-element routing because its `f` takes a scalar point index and
indexes `g$w[[i]]`/`g$covs[[i]]` — each element is already one whole
per-point solve there. The standalone `gmm_barycenter()` accepts either the historical
list of per-point GMMs (P = 1, delegating to
`gmm_barycenter_fixed_point` — unchanged) or a list of P point-lists each of S
per-point GMMs, which is solved as one batched call with an optional `pool`
distributing the P points (same `(S, P, ...)` reshape and `w_bar = NULL`→uniform
rule as `.mean_barycenters_batched`; the first GMM of each point-list
initialises that point's barycenter and must have the reference component count
K).

## 4. Open questions

- **SRVF / affine alignment**: a future `mean()` may align streamlines
  (SRVF or affine) before averaging. The per-streamline GMM cache (`2b6ff3e`)
  and the batched mean both assume fixed point correspondence; **the cache
  should stay opt-in (or be reverted) if alignment lands**, since aligned
  inputs invalidate it.
- **Clustering for multiple means** (bundle segmentation): multiple
  barycenters with joint clustering/alignment would need the plan loop
  refactored to expose per-(point, streamline) plans for reuse. The batched
  `batched_gmm_barycenter` already computes those plans per round; exposing
  them is the natural step.
- **Q2 C++ emd_c port**: viable but ~3 µs of a ~2 ms per-point solve — not
  worth it while the numpy path is the bottleneck.
- **Benchmark vignette numbers**: the mean scenario's `mean_seconds` will drop
  roughly 10× under the batched implementation; the vignette is kept about the
  *current* implementation, and the design-note numbers above supersede the
  recorded table until the benchmark is re-run and re-recorded.
