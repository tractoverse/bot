## code to prepare the pre-recorded benchmark results used by
## vignettes/bot-benchmark.qmd.

## The timings take several minutes (about 3.5 minutes on the reference
## machine), so they are recorded once and shipped with the package in
## inst/extdata/bench-results.rds. Re-run this script to re-time on
## your own machine:
##
##   RETICULATE_PYTHON=/path/to/python/with/ot Rscript data-raw/bench-results.R
##
## Requires: bot (installed), mizu, reticulate, and a Python
## interpreter with the `ot.gmm` module.

library(bot)

# helper to build a GMM-valued streamline (same as in bot-benchmark.qmd)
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

# --- data ------------------------------------------------------------
# Size sweep: 3 bundle sizes, varying both the number of streamlines S
# and the number of points per streamline P (both grow together, so the
# per-pair cost -- dominated by the GMM-OT solve over the shared
# arc-length points -- also grows with S). Same covariance structure as
# the vignette's sl_gmm() helper, k = 4 components per point.
set.seed(1)
# S = 48, P = 80 + (i mod 41) -> 80-120 points
S <- 48L
s <- lapply(1:S, function(i) sl_gmm(P = 80L + i %% 41, k = 4L, scale = i))
b <- fiber::bundle(streamlines = s)
# S = 24, P = 40 + (i mod 21) -> 40-60 points
s24 <- lapply(1:24L, function(i) sl_gmm(P = 40L + i %% 21, k = 4L, scale = i))
b24 <- fiber::bundle(streamlines = s24)
# S = 12, P = 20 + (i mod 11) -> 20-30 points
s12 <- lapply(1:12L, function(i) sl_gmm(P = 20L + i %% 11, k = 4L, scale = i))
b12 <- fiber::bundle(streamlines = s12)
bundles <- list(b12, b24, b)

# warm-up (also loads the Python bridge / POT)
invisible(gmm_distance(s[[1]], s[[2]]))

stopifnot(requireNamespace("mizu", quietly = TRUE))

# sequential: minimum of 3 runs per bundle
t_seq <- vapply(bundles, function(b_) min(replicate(3, system.time(dist(b_))[["elapsed"]])), numeric(1))

# parallel: pools of 2, 4 and 8 workers
n_pool <- c(2L, 4L, 8L)
t_par <- matrix(NA_real_, nrow = length(bundles), ncol = length(n_pool),
                dimnames = list(NULL, n_pool))
worst <- NULL
for (i in seq_along(n_pool)) {
  pool <- mizu::mizu_pool(n_pool[i])
  on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
  for (j in seq_along(bundles)) {
    # first run ships the data and warms the workers; min of the next two
    invisible(dist(bundles[[j]], pool = pool))
    t_par[j, i] <- min(replicate(2, system.time(dist(bundles[[j]], pool = pool))[["elapsed"]]))
  }
  if (i == 1L) worst <- max(abs(dist(b) - dist(b, pool = pool)))
  mizu::mizu_pool_stop(pool)
  on.exit(NULL)
}

# --- record ----------------------------------------------------------
# keep the headline scenario (largest bundle) at the top level for
# backward compatibility, and the full sweep in $by_size
size_names <- c("12", "24", "48")
by_size <- lapply(seq_along(bundles), function(j) {
  SS <- length(bundles[[j]]@streamlines)
  list(
    S           = SS,
    n_pairs     = SS * (SS - 1L) / 2L,
    seq_seconds = t_seq[j],
    par_seconds = t_par[j, ],
    speedup     = t_seq[j] / t_par[j, ],
    workers     = n_pool
  )
})
names(by_size) <- size_names
scen_pts <- c("12" = "20-30", "24" = "40-60", "48" = "80-120")

bench_results <- list(
  date        = as.character(Sys.Date()),
  machine     = paste0(Sys.info()["sysname"], " ", Sys.info()["release"],
                       " (", Sys.info()["machine"], "), R ",
                       paste(R.version$major, R.version$minor, sep = ".")),
  python      = paste0("Python ", reticulate::py_config()$version,
                       " (POT via reticulate)"),
  scenario    = paste0(S, " synthetic streamlines, 80-120 points each, ",
                       "4 GMM components per point"),
  S           = S,
  n_pairs     = S * (S - 1L) / 2L,
  seq_seconds = t_seq[3],
  par_seconds = t_par[3, ],
  speedup     = t_seq[3] / t_par[3, ],
  max_abs_diff = worst,
  workers     = n_pool,
  method      = "minimum of repeated timings (3 sequential, 2 per pool size)",
  by_size     = by_size,
  size_points = scen_pts
)

# --- mean() scenario --------------------------------------------------
# The pointwise GMM-OT barycenters of a mean streamline are independent
# fixed-point solves (one per point), so they distribute over the pool the
# same way the pairwise distances do. Recorded on a moderate bundle so the
# script stays fast; see vignettes/bot-benchmark.qmd.
set.seed(7)
S_mean <- 20L
P_mean <- 50L
sl_mean <- lapply(1:S_mean, function(i) sl_gmm(P = P_mean, k = 4L, scale = i))
b_mean <- fiber::bundle(streamlines = sl_mean)
invisible(mean(b_mean))  # warm the Python bridge
t_seq_mean <- min(replicate(2, system.time(mean(b_mean))[["elapsed"]]))
t_par_mean <- numeric(length(n_pool))
names(t_par_mean) <- n_pool
for (i in seq_along(n_pool)) {
  pool <- mizu::mizu_pool(n_pool[i])
  on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
  invisible(mean(b_mean, pool = pool))
  t_par_mean[i] <- min(replicate(2, system.time(mean(b_mean, pool = pool))[["elapsed"]]))
  mizu::mizu_pool_stop(pool)
  on.exit(NULL)
}
bench_results$mean_seconds <- t_seq_mean
bench_results$mean_par_seconds <- t_par_mean
bench_results$mean_speedup <- t_seq_mean / t_par_mean
bench_results$mean_scenario <- paste0(
  S_mean, " streamlines, ", P_mean, " points each, k = 4"
)

## These results are internal (used by the benchmark vignette), not a
## user-facing dataset, so they ship in inst/extdata per the Writing R
## Extensions convention (section 1.1.6) rather than in data/.
dir.create("inst/extdata", showWarnings = FALSE, recursive = TRUE)
saveRDS(bench_results, "inst/extdata/bench-results.rds",
        compress = "xz")
