library(tinytest)
library(bot)
if (!reticulate::py_module_available("ot")) {
  exit_file("Python ot module not available")
}

# ---- helpers -------------------------------------------------------------

# P points, k components per point, all covariances diag(3) * (1 + j * spread)
# (same generator as test_mean.R so the solver is known to converge)
sl_gmm <- function(P = 5L, k = 2L, spread = 1) {
  pts <- cbind(
    X = seq(0, 1, length.out = P),
    Y = seq(0, 2, length.out = P),
    Z = seq(0, 0.5, length.out = P)
  )
  sl <- fiber::streamline(pts)
  covs <- array(0, c(P, k, 3L, 3L))
  w <- matrix(0, P, k)
  for (i in seq_len(P)) {
    for (j in seq_len(k)) {
      covs[i, j, , ] <- diag(3) * (1 + j * spread)
      w[i, j] <- j / sum(seq_len(k))
    }
  }
  bot::gmm_set(sl, covs = covs, w = w)
}

# a list of P point-lists; point i holds [s2's GMM at i, s1's GMM at i], so the
# reference component count is constant (k = 2) while the k=1 source is
# zero-padded beneath it (exercising the K_src padding path)
mk_points <- function() {
  s1 <- sl_gmm(P = 5L, k = 1L, spread = 1)
  s2 <- sl_gmm(P = 5L, k = 2L, spread = 1)
  gv1 <- bot::gmm_view(s1)
  gv2 <- bot::gmm_view(s2)
  lapply(seq_len(5L), function(i) {
    list(bot:::.point_gmm(gv2, i), bot:::.point_gmm(gv1, i))
  })
}

# ---- batched: list of P point-lists of S GMMs ------------------------------

lps <- mk_points()
res <- bot:::gmm_barycenter(lps)
expect_true(is.list(res))
expect_length(res, 5L)
# each entry is the per-point barycenter, keeping the first GMM's component count
expect_equal(dim(res[[1]]$means), c(2L, 3L))
expect_equal(dim(res[[1]]$covs), c(2L, 3L, 3L))

# matches the per-point solver (up to the inner Bures fixed-point tolerance)
for (i in seq_along(lps)) {
  gm <- lps[[i]]
  pp <- bot:::.py_gmm_barycenter(
    lapply(gm, function(g) g$means),
    lapply(gm, function(g) g$covs),
    lapply(gm, function(g) g$w),
    rep(1 / length(gm), length(gm))
  )
  expect_equal(res[[i]]$means, pp$means, tolerance = 1e-6)
  expect_equal(res[[i]]$covs, pp$covs, tolerance = 1e-6)
}

# ---- explicit w_bar (vector and matrix) --------------------------------------

res_w <- bot:::gmm_barycenter(lps, w_bar = c(0.25, 0.75))
expect_equal(dim(res_w[[1]]$means), c(2L, 3L))
expect_error(bot:::gmm_barycenter(lps, w_bar = c(0.2, 0.3, 0.5)),
             "one weight per component")

# ---- batched with a pool reproduces the sequential batch exactly -------------

if (requireNamespace("mizu", quietly = TRUE)) {
  test_bary_pool <- function() {
    pool <- mizu::mizu_pool(2L)
    on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
    res_par <- bot:::gmm_barycenter(lps, pool = pool)
    expect_equal(res_par, res, tolerance = 0)
  }
  test_bary_pool()
}

# ---- errors ------------------------------------------------------------------

# empty point-list inside a non-empty top-level list
expect_error(bot:::gmm_barycenter(lapply(seq_len(5L), function(i) list())),
             "at least one GMM")
# inconsistent point-list lengths
expect_error(bot:::gmm_barycenter(list(lps[[1]], lps[[2]][1])),
             "same number of GMMs")
# differing init component counts across point-lists: replace point 2's first
# GMM with a k=1 one (init counts 2, 1, ...)
lps_bad <- mk_points()
lps_bad[[2]][[1]] <- bot:::.point_gmm(bot::gmm_view(sl_gmm(P = 5L, k = 1L)), 2)
expect_error(bot:::gmm_barycenter(lps_bad),
             "first GMM of every point-list")
# empty input
expect_error(bot:::gmm_barycenter(list()), "at least one GMM")
# w_bar of the wrong shape (neither length-K vector nor (P, K) matrix)
expect_error(bot:::gmm_barycenter(lps, w_bar = matrix(1 / 2, 3L, 2L)),
             "w_bar must be")
expect_error(bot:::gmm_barycenter(lps, w_bar = matrix(1 / 2, 5L, 3L)),
             "w_bar must be")

# ---- legacy per-point form still delegates to .py_gmm_barycenter --------------

gm <- lps[[1]]
legacy <- bot:::gmm_barycenter(gm)
pp <- bot:::.py_gmm_barycenter(
  lapply(gm, function(g) g$means),
  lapply(gm, function(g) g$covs),
  lapply(gm, function(g) g$w),
  rep(1 / length(gm), length(gm))
)
expect_equal(legacy$means, pp$means, tolerance = 0)
expect_equal(legacy$covs, pp$covs, tolerance = 0)
