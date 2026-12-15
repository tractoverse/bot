library(tinytest)
library(bot)
if (!reticulate::py_module_available("ot")) {
  exit_file("Python ot module not available")
}

# ---- deprecated `optimal_transport()` wrapper -------------------------------

sl_gmm <- function(P = 5L, k = 2L, scale = 1) {
  pts <- cbind(
    X = seq(0, 1, length.out = P) * scale,
    Y = seq(0, 2, length.out = P),
    Z = seq(0, 0.5, length.out = P)
  )
  sl <- fiber::streamline(pts)
  covs <- array(0, c(P, k, 3L, 3L))
  w <- matrix(0, P, k)
  for (i in seq_len(P)) {
    for (j in seq_len(k)) {
      covs[i, j, , ] <- diag(3) * (1 + j)
      w[i, j] <- j / sum(seq_len(k))
    }
  }
  bot::gmm_set(sl, covs = covs, w = w)
}

# the wrapper still resolves as an exported symbol (tractoverse meta-package
# references it in its unused-imports guard)
expect_true(is.function(bot::optimal_transport))

# test streamlines
s1 <- sl_gmm(P = 6L, k = 2L)
s2 <- sl_gmm(P = 9L, k = 1L, scale = 1.5)

# distance between two streamlines matches gmm_distance(), with a deprecation
# warning
d <- suppressWarnings(optimal_transport(s1, s2))
expect_equal(d, gmm_distance(s1, s2), tolerance = 1e-6)
expect_warning(optimal_transport(s1, s2), "deprecated")

# single-argument form computes the bundle mean
b <- fiber::bundle(streamlines = list(a = s1, b = s1, c = s1))
m <- suppressWarnings(optimal_transport(b))
expect_true(fiber::is_streamline(m))
expect_warning(optimal_transport(b), "deprecated")

# a single streamline with no `y` errors clearly
expect_error(suppressWarnings(optimal_transport(s1)))
