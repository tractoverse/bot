# Benchmarking pairwise GMM-OT distances with a mizu pool

## What we measure

[`dist()`](https://tractoverse.github.io/bot/reference/dist.md) computes
the matrix of pairwise GMM-OT distances between the streamlines of a
bundle. Every pair is an independent
[`gmm_distance()`](https://tractoverse.github.io/bot/reference/gmm_distance.md)
computation (each one a Python `ot.gmm.gmm_ot_loss` call per arc-length
point), so the workload parallelises trivially: pass a
[mizu](https://mizubr.github.io/mizu/) pool and the pairs are
distributed over parallel **R workers**, each resolving the Python
bridge lazily through reticulate.

This vignette benchmarks a bundle of `S = 48` streamlines of 80–120
points carrying `k = 4` GMM components per point, i.e.
`48 * 47 / 2 = 1128` distinct pairs.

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
S <- 48L
s <- lapply(1:S, function(i) sl_gmm(P = 80L + i %% 41, k = 4L, scale = i))
b <- fiber::bundle(streamlines = s)
length(b@streamlines)
#> [1] 48
```

A quick check that the machinery is alive (requires the Python `ot`
module; skipped when POT is not installed):

``` r

if (reticulate::py_module_available("ot.gmm")) {
  gmm_distance(s[[1]], s[[2]])
} else {
  "ot.gmm not available: the timing chunks below need it."
}
#> [1] 0.9277179
```

## The code being benchmarked

Sequential case:

``` r

t_seq <- min(replicate(3, system.time(dist(b))[["elapsed"]]))
```

Parallel case on two workers:

``` r

pool <- mizu::mizu_pool(2L)
d_par <- dist(b, pool = pool)
t_par <- min(replicate(2, system.time(dist(b, pool = pool))[["elapsed"]]))
mizu::mizu_pool_stop(pool)
```

The same pattern with 4 and 8 workers gives the pool sizes used in the
recorded results below:

``` r

for (w in c(4L, 8L)) {
  pool <- mizu::mizu_pool(w)
  invisible(dist(b, pool = pool))
  cat(w, min(replicate(2, system.time(dist(b, pool = pool))[["elapsed"]])), "\n")
  mizu::mizu_pool_stop(pool)
}
```

We also verified that the parallel result is *identical* to the
sequential one (max absolute difference `0`).

These two chunks take several minutes (about 90 s sequential, 15 s with
an 8-worker pool on the reference machine), so they are **not evaluated
when this vignette is built** — the numbers below are a pre-recorded
run. To re-time on your own machine, set `eval: true` on the chunks
above (POT and ‘mizu’ must be installed; see
[bot-api](https://tractoverse.github.io/bot/articles/bot-api.qmd) for
the Python setup).

## Recorded results

``` r

res <- readRDS(system.file("extdata", "bench-results.rds", package = "bot"))
pool_cols <- paste0("mizu pool (", res$workers, " workers)")
tab <- data.frame(
  Sequential = paste0(round(res$seq_seconds, 1), " s"),
  t(structure(paste0(round(res$par_seconds, 1), " s"), names = pool_cols)),
  Speedup = paste0(round(res$speedup, 2), "x"),
  check.names = FALSE
)
knitr::kable(tab,
  caption = paste0("Pairwise GMM-OT distances within a bundle (",
                   res$S, " streamlines, ", res$n_pairs,
                   " pairs; wall time, minimum of repeated runs)")
)
```

| Sequential | mizu pool (2 workers) | mizu pool (4 workers) | mizu pool (8 workers) | Speedup |
|:---|:---|:---|:---|:---|
| 92.8 s | 51 s | 25.9 s | 14.7 s | 1.82x |
| 92.8 s | 51 s | 25.9 s | 14.7 s | 3.58x |
| 92.8 s | 51 s | 25.9 s | 14.7 s | 6.32x |

Pairwise GMM-OT distances within a bundle (48 streamlines, 1128 pairs;
wall time, minimum of repeated runs) {.table .caption-top}

``` r

barplot(
  c(res$seq_seconds, res$par_seconds),
  names.arg = c("sequential", paste0("mizu pool (", res$workers, " workers)")),
  ylab = "seconds", col = c("grey60", rep("#3fb950", length(res$workers))),
  main = "Pairwise GMM-OT distances, 1128 pairs"
)
```

![](bot-benchmark_files/figure-html/plot-1.png)

``` r

cat("measured on", res$date, "|", res$machine, "|", res$python, "\n")
#> measured on 2026-12-16 | Darwin 25.3.0 (arm64), R 4.6.2 | Python 3.15 (POT via reticulate)
cat("sequential vs parallel: max absolute difference", res$max_abs_diff, "\n")
#> sequential vs parallel: max absolute difference 0
```

The `Speedup` column shows speedups from 1.82x with 2 workers up to
6.32x with 8 workers on the reference machine — each worker adds about
`S * (S - 1) / 2 / n_workers` of the pairs, with the remainder absorbed
by pool start-up and serialization of the streamline data. The scaling
is not perfectly linear (up to the number of cores of the machine), but
the trend is clear: doubling the workers roughly halves the wall time in
this regime. Note the contrast with small workloads: for a handful of
short streamlines the fixed pool cost (a few seconds to start the
workers and ship the data) dominates and the parallel version is
*slower* than the sequential one — parallelism only pays off for
realistically large bundles, where the pairs amortise the overhead.
Larger bundles, and more workers, scale the same way up to the number of
cores.

## Reproducibility

- Reference machine: Darwin 25.3.0 (arm64), R 4.6.2; Python 3.15 (POT
  via reticulate).
- Timing method: minimum of 3 sequential and 2 parallel runs per pool
  size, after a warm-up call.
- Data: 48 synthetic streamlines, `P = 80 + (i mod 41)` points
  (i.e. 80–120), `k = 4` components per point, identical covariance
  structure across streamlines (`diag(3) * (1 + j)`), scaled arc
  lengths; see the `sl_gmm()` helper above.
- The recorded results were produced by `data-raw/bench-results.R` (in
  the package sources) and shipped as `inst/extdata/bench-results.rds`.
