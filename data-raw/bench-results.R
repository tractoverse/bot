## code to prepare the pre-recorded benchmark results used by
## vignettes/bot-benchmark.qmd.

## The timings take about 12 minutes on the reference machine, so they are
## recorded once and shipped with the package in inst/extdata/bench-results.rds.
## Re-run this script to re-time on your own machine:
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

# --- dist() size sweep ---------------------------------------------------
# Three bundle sizes, growing both the number of streamlines S and the
# number of points per streamline P (the per-pair cost -- dominated by the
# GMM-OT solve over the shared arc-length points -- grows with P too, so
# the pairs of the largest bundle are the most expensive). Same covariance
# structure as the vignette's sl_gmm() helper, k = 4 components per point.
set.seed(1)
make_bundle <- function(S, P_min, P_max) {
  s <- lapply(1:S, function(i)
    sl_gmm(P = P_min + i %% (P_max - P_min + 1L), k = 4L, scale = i))
  fiber::bundle(streamlines = s)
}
# S = 48, P = 80-120 points
b48 <- make_bundle(48L, 80L, 120L)
# S = 96, P = 128-192 points
b96 <- make_bundle(96L, 128L, 192L)
# S = 192, P = 176-256 points
b192 <- make_bundle(192L, 176L, 256L)
bundles <- list(b48, b96, b192)

# warm-up (also loads the Python bridge / POT)
invisible(gmm_distance(b48@streamlines[[1]], b48@streamlines[[2]]))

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
  if (i == 1L) worst <- max(abs(dist(b192) - dist(b192, pool = pool)))
  mizu::mizu_pool_stop(pool)
  on.exit(NULL)
}

# --- record (dist) -------------------------------------------------------
# keep the headline scenario (largest bundle) at the top level for
# backward compatibility, and the full sweep in $by_size
size_names <- c("48", "96", "192")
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
scen_pts <- c("48" = "80-120", "96" = "128-192", "192" = "176-256")
S <- 192L

bench_results <- list(
  date        = as.character(Sys.Date()),
  machine     = paste0(Sys.info()["sysname"], " ", Sys.info()["release"],
                       " (", Sys.info()["machine"], "), R ",
                       paste(R.version$major, R.version$minor, sep = ".")),
  python      = paste0("Python ", reticulate::py_config()$version,
                       " (POT via reticulate)"),
  scenario    = paste0(S, " synthetic streamlines, 176-256 points each, ",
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

# --- mean() size sweep ---------------------------------------------------
# The pointwise GMM-OT barycenters of a mean streamline are independent
# fixed-point solves (one per point), so they distribute over the pool the
# same way the pairwise distances do. Sweep both the number of streamlines
# S and the number of points P: S = 20 / 40 / 60 x P = 50 / 100 / 150
# (k = 4 components per point).
set.seed(7)
mean_sizes <- expand.grid(S = c(20L, 40L, 60L), P = c(50L, 100L, 150L))
mean_bundles <- lapply(seq_len(nrow(mean_sizes)), function(i) {
  with(mean_sizes[i, ], fiber::bundle(streamlines = lapply(1:S,
    function(j) sl_gmm(P = P, k = 4L, scale = j))))
})
names(mean_bundles) <- paste0(mean_sizes$S, "x", mean_sizes$P)
invisible(mean(mean_bundles[[1]]))  # warm the Python bridge

t_seq_mean <- vapply(mean_bundles, function(b_)
  min(replicate(2, system.time(mean(b_))[["elapsed"]])), numeric(1))
t_par_mean <- matrix(NA_real_, nrow = length(mean_bundles), ncol = length(n_pool),
                     dimnames = list(NULL, n_pool))
for (i in seq_along(n_pool)) {
  pool <- mizu::mizu_pool(n_pool[i])
  on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
  for (j in seq_along(mean_bundles)) {
    invisible(mean(mean_bundles[[j]], pool = pool))
    t_par_mean[j, i] <- min(replicate(2, system.time(mean(mean_bundles[[j]], pool = pool))[["elapsed"]]))
  }
  mizu::mizu_pool_stop(pool)
  on.exit(NULL)
}
mean_by_size <- lapply(seq_along(mean_bundles), function(j) {
  list(
    S           = mean_sizes$S[j],
    P           = mean_sizes$P[j],
    n_points    = mean_sizes$S[j] * mean_sizes$P[j],
    seq_seconds = t_seq_mean[j],
    par_seconds = t_par_mean[j, ],
    speedup     = t_seq_mean[j] / t_par_mean[j, ],
    workers     = n_pool
  )
})

# headline mean cell (largest: S = 60, P = 150) at the top level for
# backward compatibility; the full sweep in $mean_by_size
mi <- length(mean_bundles)
bench_results$mean_seconds <- t_seq_mean[mi]
bench_results$mean_par_seconds <- t_par_mean[mi, ]
bench_results$mean_speedup <- t_seq_mean[mi] / t_par_mean[mi, ]
bench_results$mean_scenario <- paste0(
  mean_sizes$S[mi], " streamlines, ", mean_sizes$P[mi], " points each, k = 4"
)
bench_results$mean_by_size <- mean_by_size

## These results are internal (used by the benchmark vignette), not a
## user-facing dataset, so they ship in inst/extdata per the Writing R
## Extensions convention (section 1.1.6) rather than in data/.
dir.create("inst/extdata", showWarnings = FALSE, recursive = TRUE)
saveRDS(bench_results, "inst/extdata/bench-results.rds",
        compress = "xz")
