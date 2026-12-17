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
| **dist** (48 streamlines, 1128 pairs) | 4.497 s | 1.86× | 3.49× | 5.93× |
| **mean** (20 streamlines, 50 points, k=4) | 20.71 s | 1.95× | 3.62× | 6.41× |

### Findings

1. **numpy is Accelerate-single-threaded** (not OpenBLAS). Setting
   `OMP_NUM_THREADS=''` reproduces the recorded 8-worker numbers, so there is
   no BLAS oversubscription.

2. **dist**: per-pair cost is ~3.99 ms, all inside Python; the R loop and mizu
   dispatch are negligible (1128 no-op tasks = 0.5 ms; a 1-worker pool ratio
   is 1.033). The 8-worker observed/ideal ratio is constant ~1.3× across
   bundle sizes (1.31× at 276 pairs, 1.27× at 1128 pairs) — a fixed ~1.3×
   cross-worker contention (8 Python processes sharing 14 cores/memory
   bandwidth). Not an R bug, not fixable in R.

3. **mean (old, per-point)**: per-point solve = 554 ms sequential (K=20,
   k=4, 100 iterations). Decomposition: 100 rounds × (K=20 plans @ ~0.07 ms
   each + projection 0.16 ms) = 0.22 s, plus **~0.33 s (60%) per-round
   `get_backend`/`emd()` dispatch overhead**. The inner
   `bures_barycenter_fixpoint` (from `ot.gaussian`, default 1000 iterations ×
   2 `sqrtm` each) dominates: 5.0 ms/round × 100 = 0.5 s per point.

4. **mean parallel ceiling**: per-point parallel cost is flat
   (63.1/62.4/61.4 ms at P=50/100/200); the `ceil(P/8)` tail explains the
   recorded 80% 8-worker efficiency (89.3% cap at P=50, 96.2% at P=100, 100%
   at P=200). The rest of the gap is the ~1.2× contention above.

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

### R/Python bridge gotchas (reticulate)

- `import_main(convert = FALSE)` returns an opaque Python tuple; `res[[1]]` on
  it indexes Python-style and raises "tuple index out of range". Convert with
  `py_to_r()` first, then use R list indexing.
- A batched result sliced per point, `res$means[j, , , drop = FALSE]`, keeps a
  leading singleton `(1, K, d)`; reshape explicitly to `(K, d)` so downstream
  `nrow()` sees K, not 1.
- POT mutates its init arrays in place — initialise from copies (`.as_py`
  forces a writable numpy copy).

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
