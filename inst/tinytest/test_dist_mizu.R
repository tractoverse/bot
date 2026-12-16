library(tinytest)
library(bot)
if (!requireNamespace("mizu", quietly = TRUE)) {
  exit_file("mizu not installed")
}
# The pool distributes GMM-OT distance computations, which need the Python
# ot.gmm module; skip when POT is not available (see test_distance.R).
if (!reticulate::py_module_available("ot.gmm")) {
  exit_file("Python ot.gmm module not available")
}

# ---- parallel pairwise dist() with a mizu pool ------------------------------
#
# The pool runs plain R workers (launched by mizu_launcher(), not
# mizu_py_launcher()): bot's parallel backend is single-machine R parallelism
# over the lazy reticulate bridge, not mizu's Python interop.

# helper: a GMM streamline (mirrors the other test files)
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

# run the pool-dependent checks inside a function so that on.exit() scopes to
# its frame: under tinytest each top-level expression is evaluated in its own
# context, so a top-level on.exit() would fire immediately after the pool was
# created and close it before use.
test_mizu_dist <- function() {
  s <- lapply(1:5, function(i) sl_gmm(P = 4L + i %% 3, k = 2L, scale = i))
  b <- fiber::bundle(streamlines = s)

  pool <- mizu::mizu_pool(2L)
  on.exit(mizu::mizu_pool_stop(pool), add = TRUE)

  # square symmetric distances match the sequential result
  d_seq <- dist(b)
  d_par <- dist(b, pool = pool)
  expect_equal(as.matrix(d_par), as.matrix(d_seq), tolerance = 1e-6)

  # rectangular distances match the sequential result
  m_seq <- dist(b, b)
  m_par <- dist(b, b, pool = pool)
  expect_equal(m_par, m_seq, tolerance = 1e-6)

  # a single streamline with a pool still returns 0
  expect_equal(dist(s[[1]], pool = pool), 0)

  # the pool is still alive and usable
  expect_true(all(mizu::mizu_pool_info(pool)$workers == "live"))
}

test_mizu_dist()
