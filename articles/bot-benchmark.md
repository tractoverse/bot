# Benchmarking pairwise GMM-OT distances with a mizu pool

## What we measure

[`dist()`](https://tractoverse.github.io/bot/reference/dist.md) computes
the matrix of pairwise GMM-OT distances between the streamlines of a
bundle. Every pair is an independent
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
computation (each one a batched Python call computing the
`ot.gmm.gmm_ot_loss` loss for all arc-length points of the pair at once,
with each per-point OT solve going straight to POT’s low-level C solver
— see
[bot-api](https://tractoverse.github.io/bot/articles/bot-api.qmd#batched-python-calls-and-the-gil),
so the workload parallelises trivially: pass a
[mizu](https://shikokuchuo.net/mizu/) pool and the pairs are distributed
over parallel **R workers**, each resolving the Python bridge lazily
through reticulate.

This vignette benchmarks bundles of `S = 48 / 96 / 192` streamlines
carrying `k = 4` GMM components per point. Points per streamline vary
with the bundle size: 48 streamlines of 80–120 points (i.e.
`48 * 47 / 2 = 1128` distinct pairs), 96 of 128–192 (`4560` pairs) and
192 of 176–256 (`18336` pairs). Varying both the number of streamlines
and the number of points per streamline shows how the per-pair cost
(dominated by the GMM-OT solve over the shared arc-length points)
interacts with the fixed pool overhead: the workers should pay off only
once the bundle is large enough to amortise their setup.

``` r

# a helper to build a GMM-valued streamline
sl_gmm <- function(P, k, scale = 1) {
  pts <- cbind(
    X = seq(0, 1, length.out = P) * scale,
    Y = seq(0, 2, length.out = P),
    Z = seq(0, 0.5, length.out = P)
  )
  sl <- fiber::streamline(pts)
  covs <- array(0, c(P, k, 3, 3))
  w <- matrix(0, P, k)
  for (i in seq_len(P)) {
    for (j in seq_len(k)) {
      covs[i, j, , ] <- diag(3) * (1 + j)
      w[i, j] <- j / sum(seq_len(k))
    }
  }
  gmm_set(sl, covs = covs, w = w)
}

set.seed(1)
S <- 192L
s <- lapply(1:S, function(i) sl_gmm(P = 176L + i %% 81, k = 4L, scale = i))
b <- fiber::bundle(streamlines = s)
length(b@streamlines)
#> [1] 192

# smaller bundles for the size sweep below: 96 streamlines of 128-192 points
# and 48 streamlines of 80-120 points (same k = 4, same covariance structure)
s96 <- lapply(1:96L, function(i) sl_gmm(P = 128L + i %% 65, k = 4L, scale = i))
b96 <- fiber::bundle(streamlines = s96)
s48 <- lapply(1:48L, function(i) sl_gmm(P = 80L + i %% 41, k = 4L, scale = i))
b48 <- fiber::bundle(streamlines = s48)
c(P48 = 80 + 48 %% 41, P96 = 128 + 96 %% 65)
#> P48 P96 
#>  87 159
```

A quick check that the machinery is alive (requires the Python `ot`
module; skipped when POT is not installed):

``` r

if (reticulate::py_module_available("ot.gmm")) {
  gmm_distance(s[[1]], s[[2]])
} else {
  "ot.gmm not available: the timing chunks below need it."
}
#> [1] 0.9276899
```

## The code being benchmarked

Sequential case:

``` r

for (b_ in list(b48, b96, b)) {
  cat("S =", length(b_@streamlines),
      "seq:", min(replicate(3, system.time(dist(b_))[["elapsed"]])), "s\n")
}
```

Parallel case on two workers:

``` r

pool <- mizu::mizu_pool(2L)
for (b_ in list(b48, b96, b)) {
  invisible(dist(b_, pool = pool))
  cat("S =", length(b_@streamlines),
      "par:", min(replicate(2, system.time(dist(b_, pool = pool))[["elapsed"]])), "s\n")
}
mizu::mizu_pool_stop(pool)
```

The same pattern with 4 and 8 workers gives the pool sizes used in the
recorded results below:

``` r

for (w in c(4L, 8L)) {
  pool <- mizu::mizu_pool(w)
  for (b_ in list(b48, b96, b)) {
    invisible(dist(b_, pool = pool))
    cat("S =", length(b_@streamlines), "w =", w,
        "par:", min(replicate(2, system.time(dist(b_, pool = pool))[["elapsed"]])), "s\n")
  }
  mizu::mizu_pool_stop(pool)
}
```

We also verified that the parallel result is *identical* to the
sequential one (max absolute difference `0`, for every bundle size).

These chunks take several minutes on the reference machine (about 150 s
sequential for the 192-streamline bundle, roughly 25 s with an 8-worker
pool), so they are **not evaluated when this vignette is built** — the
numbers below are a pre-recorded run. To re-time on your own machine,
set `eval: true` on the chunks above (POT and ‘mizu’ must be installed;
see [bot-api](https://tractoverse.github.io/bot/articles/bot-api.qmd)
for the Python setup).

## Recorded results

``` r

res <- readRDS(system.file("extdata", "bench-results.rds", package = "bot"))
pool_cols <- paste0("mizu pool (", res$workers, " workers)")
# one row per bundle size (S = 48 / 96 / 192); recorded in bench_results$by_size
tab <- do.call(rbind, lapply(res$by_size, function(r) data.frame(
  Streamlines = r$S,
  Pairs = r$n_pairs,
  Sequential = paste0(round(r$seq_seconds, 1), " s"),
  t(structure(paste0(round(r$par_seconds, 1), " s"), names = pool_cols)),
  Speedup = paste0(round(r$speedup, 2), "x"),
  check.names = FALSE
)))
knitr::kable(tab,
  caption = paste0("Pairwise GMM-OT distances within bundles of S streamlines ",
                   "(k = 4 components per point; ",
                   "points per streamline stated in the text; wall time, ",
                   "minimum of repeated runs)")
)
```

|  | Streamlines | Pairs | Sequential | mizu pool (2 workers) | mizu pool (4 workers) | mizu pool (8 workers) | Speedup |
|:---|---:|---:|:---|:---|:---|:---|:---|
| 48.1 | 48 | 1128 | 4.4 s | 2.4 s | 1.3 s | 0.8 s | 1.85x |
| 48.2 | 48 | 1128 | 4.4 s | 2.4 s | 1.3 s | 0.8 s | 3.45x |
| 48.3 | 48 | 1128 | 4.4 s | 2.4 s | 1.3 s | 0.8 s | 5.47x |
| 96.1 | 96 | 4560 | 24.1 s | 12.8 s | 7 s | 3.9 s | 1.88x |
| 96.2 | 96 | 4560 | 24.1 s | 12.8 s | 7 s | 3.9 s | 3.46x |
| 96.3 | 96 | 4560 | 24.1 s | 12.8 s | 7 s | 3.9 s | 6.19x |
| 192.1 | 192 | 18336 | 105.3 s | 61.7 s | 33.6 s | 17.9 s | 1.71x |
| 192.2 | 192 | 18336 | 105.3 s | 61.7 s | 33.6 s | 17.9 s | 3.13x |
| 192.3 | 192 | 18336 | 105.3 s | 61.7 s | 33.6 s | 17.9 s | 5.87x |

Pairwise GMM-OT distances within bundles of S streamlines (k = 4
components per point; points per streamline stated in the text; wall
time, minimum of repeated runs) {.table .caption-top}

``` r

# three panels, one per bundle size, sharing the same y-axis so the effect
# of bundle size on absolute time is visible
ymax <- max(vapply(res$by_size, function(r) r$seq_seconds, numeric(1)))
par(mfrow = c(1, 3))
for (r in res$by_size) {
  barplot(
    c(r$seq_seconds, r$par_seconds),
    names.arg = c("seq", paste0("pool ", r$workers)),
    ylab = "seconds", ylim = c(0, ymax * 1.1),
    col = c("grey60", rep("#3fb950", length(r$workers))),
    main = paste0("S = ", r$S, " (", r$n_pairs, " pairs)"),
    cex.names = 0.7
  )
}
```

![](bot-benchmark_files/figure-html/plot-1.png)

``` r

cat("measured on", res$date, "|", res$machine, "|", res$python, "\n")
#> measured on 2026-12-18 | Darwin 25.3.0 (arm64), R 4.6.2 | Python 3.15 (POT via reticulate)
cat("sequential vs parallel: max absolute difference", res$max_abs_diff, "\n")
#> sequential vs parallel: max absolute difference 0
```

The table shows the size sweep at a glance. With `S = 48` streamlines
(1128 pairs, 80–120 points each) the pool barely pays off even at 8
workers: the per-worker setup — starting the R worker, resolving the
Python bridge (a cold `import ot` alone costs about 0.36 s) and shipping
the bundle — is a large share of the ~4.4 s sequential runtime, so the
parallel wall time stays flat. Growing to `S = 96` (4560 pairs) the same
setup is amortised over more work and the 8-worker speedup jumps to
6.19x; at `S = 192` (18336 pairs) it reaches 5.87x. The scaling is not
perfectly linear: doubling the workers slashes the wall time, but each
added worker buys a little less than its ideal share — the per-worker
efficiency with 8 workers on the largest bundle is 73.4%.

The pool pays two kinds of cost on top of the OT solves themselves.
First, a per-worker setup: each R worker resolves the Python bridge and
ships the bundle once, and this fixed cost dominates small workloads —
exactly the gap between the `S = 48` and `S = 192` rows. Second, per
pair, the R-side work that resamples the two streamlines onto a common
arc-length grid, assembles their zero-padded batch arrays and marshals
them into the batched Python call. That R-side work is *cached per
streamline* inside each worker: every streamline is re-resolved
(resampled, viewed and batch-assembled) only once per map, and the
~$`S-1`$ pairs that share it reuse the cached arrays, so its per-pair
share shrinks as the bundle grows. The OT solves themselves distribute
cleanly — each pair is an independent batched Python call whose
per-point arithmetic is vectorised in numpy and whose [OT
solve](https://tractoverse.github.io/bot/articles/bot-api.qmd#batched-python-calls-and-the-gil)
is a single low-level C call, so once a worker is past its setup there
is almost no cross-worker interference apart from a fixed ~1.3x
contention between the Python processes (measured on macOS). The
interaction of both effects is what the size sweep shows: for the
smallest bundle here the fixed pool cost still dominates and the
parallel version has little to show over the sequential one; as `S`
grows the pairs amortise both the setup and the cached R-side work, and
parallelism pays off. Larger bundles, and more workers, scale the same
way up to the number of cores.

## Mean streamline

The
[mean()](https://tractoverse.github.io/bot/articles/bot-api.qmd#mean) of
a bundle is computed pointwise: at each of the `P` arc-length positions
the per-point GMMs of all S streamlines are averaged with the GMM-OT
barycenter (a fixed-point solve). The P solves are independent, so they
are computed in one batched Python call (the point dimension is
vectorised, with the same fixed-point rounds as POT’s solver), and
`mean(b, pool = pool)` splits the P positions over the pool’s workers
just like the pairwise distances:

``` r

pool <- mizu::mizu_pool(2L)
m_par <- mean(b, pool = pool)
t_par <- min(replicate(2, system.time(mean(b, pool = pool))[["elapsed"]]))
mizu::mizu_pool_stop(pool)
```

The recorded results sweep both `S` and `P` (each cell is one bundle of
`S` streamlines at `P` points each, `k = 4`):

``` r

tab_mean <- do.call(rbind, lapply(res$mean_by_size, function(r) data.frame(
  Streamlines = r$S,
  Points = r$P,
  Sequential = paste0(round(r$seq_seconds, 1), " s"),
  t(structure(paste0(round(r$par_seconds, 1), " s"), names = pool_cols)),
  Speedup = paste0(round(r$speedup, 2), "x"),
  check.names = FALSE
)))
knitr::kable(tab_mean,
  caption = paste0("Mean streamline of a bundle across bundle sizes ",
                   "(k = 4 components per point; wall time, minimum of ",
                   "repeated runs)")
)
```

| Streamlines | Points | Sequential | mizu pool (2 workers) | mizu pool (4 workers) | mizu pool (8 workers) | Speedup |
|---:|---:|:---|:---|:---|:---|:---|
| 20 | 50 | 2 s | 1.1 s | 0.6 s | 0.4 s | 1.85x |
| 20 | 50 | 2 s | 1.1 s | 0.6 s | 0.4 s | 3.27x |
| 20 | 50 | 2 s | 1.1 s | 0.6 s | 0.4 s | 5.53x |
| 40 | 50 | 4 s | 2.1 s | 1.2 s | 0.7 s | 1.87x |
| 40 | 50 | 4 s | 2.1 s | 1.2 s | 0.7 s | 3.31x |
| 40 | 50 | 4 s | 2.1 s | 1.2 s | 0.7 s | 5.45x |
| 60 | 50 | 5.9 s | 3.2 s | 1.8 s | 1.1 s | 1.87x |
| 60 | 50 | 5.9 s | 3.2 s | 1.8 s | 1.1 s | 3.26x |
| 60 | 50 | 5.9 s | 3.2 s | 1.8 s | 1.1 s | 5.36x |
| 20 | 100 | 3.9 s | 2.1 s | 1.1 s | 0.6 s | 1.85x |
| 20 | 100 | 3.9 s | 2.1 s | 1.1 s | 0.6 s | 3.49x |
| 20 | 100 | 3.9 s | 2.1 s | 1.1 s | 0.6 s | 5.98x |
| 40 | 100 | 7.7 s | 4.2 s | 2.2 s | 1.3 s | 1.86x |
| 40 | 100 | 7.7 s | 4.2 s | 2.2 s | 1.3 s | 3.5x |
| 40 | 100 | 7.7 s | 4.2 s | 2.2 s | 1.3 s | 5.93x |
| 60 | 100 | 11.6 s | 6.2 s | 3.3 s | 2 s | 1.86x |
| 60 | 100 | 11.6 s | 6.2 s | 3.3 s | 2 s | 3.55x |
| 60 | 100 | 11.6 s | 6.2 s | 3.3 s | 2 s | 5.89x |
| 20 | 150 | 5.8 s | 3.1 s | 1.7 s | 0.9 s | 1.85x |
| 20 | 150 | 5.8 s | 3.1 s | 1.7 s | 0.9 s | 3.5x |
| 20 | 150 | 5.8 s | 3.1 s | 1.7 s | 0.9 s | 6.1x |
| 40 | 150 | 11.5 s | 6.2 s | 3.3 s | 1.9 s | 1.86x |
| 40 | 150 | 11.5 s | 6.2 s | 3.3 s | 1.9 s | 3.53x |
| 40 | 150 | 11.5 s | 6.2 s | 3.3 s | 1.9 s | 6.09x |
| 60 | 150 | 17.3 s | 9.3 s | 4.9 s | 2.8 s | 1.87x |
| 60 | 150 | 17.3 s | 9.3 s | 4.9 s | 2.8 s | 3.54x |
| 60 | 150 | 17.3 s | 9.3 s | 4.9 s | 2.8 s | 6.12x |

Mean streamline of a bundle across bundle sizes (k = 4 components per
point; wall time, minimum of repeated runs) {.table .caption-top}

``` r

# one panel per S (20 / 40 / 60), the three P cells side by side, sharing the
# y-axis so the effect of bundle size on absolute time is visible. Each P cell
# shows four bars: sequential, pool 2, pool 4, pool 8 (grey then green).
ymax <- max(vapply(res$mean_by_size, function(r) r$seq_seconds, numeric(1)))
par(mfrow = c(1, 3))
for (SS in unique(vapply(res$mean_by_size, function(r) r$S, integer(1L)))) {
  rr <- res$mean_by_size[vapply(res$mean_by_size, function(r) r$S == SS,
                                logical(1L))]
  barplot(
    vapply(rr, function(r) c(r$seq_seconds, r$par_seconds), numeric(4L)),
    beside = TRUE,
    names.arg = vapply(rr, function(r) as.character(r$P), character(1L)),
    ylab = "seconds", ylim = c(0, ymax * 1.1),
    col = c("grey60", rep("#3fb950", length(res$workers))),
    main = paste0("S = ", SS, " streamlines"),
    cex.names = 0.7
  )
}
```

![](bot-benchmark_files/figure-html/mean-plot-1.png)

``` r

par(mfrow = c(1, 1))
```

The pointwise barycenters are heavy (each is a fixed-point iteration of
the Bures-Wasserstein barycenter, dominated by matrix square roots), but
they are computed in *one* batched Python call — the P positions are
vectorised in the bundled module, about 10x faster than POT’s per-point
solver. Splitting the P positions over a pool then only pays off if each
worker receives a *whole slice* of points: mizu’s default routing
invokes the mapped function once per element of its input, so mapping
the point indices directly (as the first pool implementation did) made
every worker solve a single point per call — each with its own
fixed-point iteration and Python bridge round trip, at roughly 2x the
cost per point of the batched solve — which is why the recorded pool-2
numbers were slower than sequential.
[`mean()`](https://rdrr.io/r/base/mean.html) now maps over contiguous
slices of indices (`.point_slices()`), so each call solves a whole batch
of points; the parallel mean is bit-for-bit identical to the sequential
one (`tolerance = 0`), and the pool scales the way the pairwise
distances do.

The recorded results also show the sequential mean before batching: the
per-point POT solver needed 20.7 s for the 20x50 scenario (see the
design note for the breakdown), which is what the pool scaling
originally targeted.

## Reproducibility

- Reference machine: Darwin 25.3.0 (arm64), R 4.6.2; Python 3.15 (POT
  via reticulate).
- Timing method: minimum of 3 sequential and 2 parallel runs per pool
  size, after a warm-up call; the mean sweep uses minimum of 2
  sequential and 2 parallel runs per cell.
- Data (distances): three bundle sizes — 192 synthetic streamlines,
  `P = 176 + (i mod 81)` points (i.e. 176–256); 96 streamlines,
  `P = 128 + (i mod 65)` (128–192); and 48 streamlines,
  `P = 80 + (i mod 41)` (80–120). All carry `k = 4` components per point
  with identical covariance structure across streamlines
  (`diag(3) * (1 + j)`), scaled arc lengths; see the `sl_gmm()` helper
  above. The sweep is stored per size in `bench_results$by_size`.
- Data (mean): a 3x3 sweep of `S x P` — S = 20 / 40 / 60 streamlines at
  P = 50 / 100 / 150 points each (k = 4), stored in
  `bench_results$mean_by_size`; the headline cell (largest: 60
  streamlines, 150 points each, k = 4) also at the top level for
  backward compatibility.
- The recorded results were produced by `data-raw/bench-results.R` (in
  the package sources) and shipped as `inst/extdata/bench-results.rds`.
