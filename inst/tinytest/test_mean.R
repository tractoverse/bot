library(tinytest)
library(bot)
if (!reticulate::py_module_available("ot")) {
  exit_file("Python ot module not available")
}

# ---- helpers -------------------------------------------------------------

# P points, k components per point, all covariances diag(3) * (1 + j * spread)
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

# ---- mean of a bundle of identical streamlines is the streamline itself ----

sl <- sl_gmm(P = 5L, k = 1L)
b <- fiber::bundle(streamlines = list(a = sl, b = sl, c = sl))
m <- mean(b)
expect_true(fiber::is_streamline(m))
expect_equal(m@points, sl@points, tolerance = 1e-8)
expect_equal(gmm_view(m, drop_zeros = FALSE)$w,
             gmm_view(sl, drop_zeros = FALSE)$w, tolerance = 1e-6)
expect_equal(gmm_view(m, drop_zeros = FALSE)$covs,
             gmm_view(sl, drop_zeros = FALSE)$covs, tolerance = 1e-6)

# ---- mean with one-component GMMs: Bures barycenter of the covariances -----

# two streamlines that differ only in their covariance scale; the mean
# covariance should be the Bures-Wasserstein barycenter of 2*I and 4*I with
# equal weights, i.e. ((sqrt(2)+2)/2)^2 * I ~= 2.914 * I
sl_A <- sl_gmm(P = 5L, k = 1L, spread = 1)  # cov = 2 * I
sl_B <- sl_gmm(P = 5L, k = 1L, spread = 3)  # cov = 4 * I
b_ab <- fiber::bundle(streamlines = list(A = sl_A, B = sl_B))
m_ab <- mean(b_ab)
expect_equal(m_ab@points, sl_A@points, tolerance = 1e-8)
expected_cov <- ((sqrt(2) + 2) / 2)^2
expect_equal(gmm_view(m_ab, drop_zeros = FALSE)$covs[1, 1, , ],
             diag(3) * expected_cov, tolerance = 1e-2)
expect_equal(gmm_view(m_ab)$w[[1]], 1)

# ---- mean with a 2-component bundle ----------------------------------------

s2 <- sl_gmm(P = 5L, k = 2L)
b2 <- fiber::bundle(streamlines = list(x = sl, y = s2))
m2 <- mean(b2)
gv <- gmm_view(m2)
# the reference streamline is the one closest (in point-path distance) to the
# mean path; here `sl` and the mean path coincide, so the reference is the
# 1-component `sl` and the barycenter keeps its component count
expect_equal(as.integer(m2@point_data$gmm_k), rep(1L, 5L))
expect_equal(gv$w[[1]], 1)
# covariance of the (single) component is finite and positive
expect_true(all(is.finite(gv$covs[[1]])))
expect_true(all(eigen(gv$covs[[1]][1, , ])$values > 0))

# the mean of identical 2-component streamlines keeps the reference's
# component count and uniform barycentric weights; covariances converge to
# the fixed point of the solver (for components with source covariances 2I
# and 3I at weights 1/3, 2/3 this is 7/3 I and 3 I), not to the source ones
b3 <- fiber::bundle(streamlines = list(a = s2, b = s2))
m3 <- mean(b3)
expect_equal(as.integer(m3@point_data$gmm_k), rep(2L, 5L))
expect_equal(gmm_view(m3)$w[[1]], c(0.5, 0.5), tolerance = 1e-6)
gv3 <- gmm_view(m3, drop_zeros = FALSE)
expect_equal(gv3$covs[1, 1, , ], diag(3) * 7 / 3, tolerance = 1e-3)
expect_equal(gv3$covs[1, 2, , ], diag(3) * 3, tolerance = 1e-3)

# ---- mean is invariant to streamline order ---------------------------------

m_ba <- mean(fiber::bundle(streamlines = list(B = sl_B, A = sl_A)))
expect_equal(m_ab@points, m_ba@points, tolerance = 1e-8)
expect_equal(as.integer(m_ab@point_data$gmm_k), as.integer(m_ba@point_data$gmm_k))

# ---- n_points argument: resamples onto the requested grid -------------------

b_pts <- fiber::bundle(streamlines = list(A = sl_A, B = sl_B))
m_np <- mean(b_pts, n_points = 9L)
expect_equal(m_np@n_points, 9L)
# both streamlines share the same point path, so the mean path is the common
# path resampled to 9 points (not the original 5-point path)
expect_equal(m_np@points,
             fiber::reparametrize(sl_A, n_points = 9L)@points,
             tolerance = 1e-8)
expect_equal(gmm_view(m_np, drop_zeros = FALSE)$covs[1, 1, , ],
             diag(3) * ((sqrt(2) + 2) / 2)^2, tolerance = 1e-2)

# ---- errors ----------------------------------------------------------------

empty <- fiber::bundle(streamlines = list())
expect_error(mean(empty))

# ---- bypoint fallback: reference with varying per-point component counts ----

# When the per-point component counts of the reference streamline vary along
# the bundle, the mean falls back to per-point solves
# (.mean_barycenters_bypoint). A streamline with k = 1 on some points and
# k = 2 on others exercises exactly this path.
sl_vk <- fiber::streamline(cbind(
  X = seq(0, 1, length.out = 5L),
  Y = seq(0, 2, length.out = 5L),
  Z = seq(0, 0.5, length.out = 5L)
))
covs_vk <- list(
  list(diag(3) * 2),
  list(diag(3) * 2, diag(3) * 3),
  list(diag(3) * 4),
  list(diag(3) * 2, diag(3) * 3),
  list(diag(3) * 5)
)
w_vk <- list(1, c(0.5, 0.5), 1, c(0.3, 0.7), 1)
sl_vk <- bot::gmm_set(sl_vk, covs = covs_vk, w = w_vk)
b_vk <- fiber::bundle(streamlines = list(v = sl_vk, v2 = sl_vk))
m_vk <- mean(b_vk)
# the per-point component counts of the mean match those of the varying-k
# reference
expect_equal(as.integer(m_vk@point_data$gmm_k), c(1L, 2L, 1L, 2L, 1L))
gvk <- gmm_view(m_vk)
expect_equal(dim(gvk$covs[[2]]), c(2L, 3L, 3L))
expect_equal(dim(gvk$covs[[4]]), c(2L, 3L, 3L))
# the mean of a bundle of identical streamlines is the streamline itself
expect_equal(m_vk@points, sl_vk@points, tolerance = 0)
# barycentric weights are solver output, so they need not equal the source
# weights; they must be valid (non-negative and summing to 1 per point), and
# single-component points must keep weight 1
expect_true(all(vapply(gvk$w, function(wi) all(wi >= 0) && isTRUE(all.equal(sum(wi), 1)), logical(1L))))
expect_equal(vapply(gvk$w, length, integer(1L)), vapply(w_vk, length, integer(1L)))
expect_equal(gvk$w[c(1, 3, 5)], list(1, 1, 1), tolerance = 0)

# ---- .point_slices: contiguous partition of 1:P ------------------------------

# The pool paths map over slices rather than seq_len(P) so each worker
# batch-solves a whole slice in one Python call (mizu calls f once per input
# element). The slices must be contiguous, cover 1:P, and number min(P, n).
for (case in list(c(P = 150L, n = 2L), c(P = 10L, n = 3L),
                  c(P = 5L, n = 8L), c(P = 1L, n = 4L))) {
  slices <- bot:::.point_slices(case[["P"]], case[["n"]])
  expect_length(slices, min(case[["P"]], case[["n"]]))
  expect_true(all(vapply(slices, function(sl) all(diff(sl) == 1L), logical(1L))))
  expect_equal(unlist(slices, use.names = FALSE), seq_len(case[["P"]]))
}

# ---- parallel mean over a mizu pool -----------------------------------------

# The pointwise barycenters are independent, so with a pool they distribute
# over the workers and must reproduce the sequential mean exactly (verified
# bit-for-bit in the benchmark).
if (requireNamespace("mizu", quietly = TRUE)) {
  test_mean_pool <- function() {
    b_pool <- fiber::bundle(streamlines = list(x = sl, y = s2))
    pool <- mizu::mizu_pool(2L)
    on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
    m_seq <- mean(b_pool)
    m_par <- mean(b_pool, pool = pool)
    expect_equal(m_par@points, m_seq@points, tolerance = 0)
    expect_equal(gmm_view(m_par)$w, gmm_view(m_seq)$w, tolerance = 0)
    expect_equal(gmm_view(m_par, drop_zeros = FALSE)$covs,
                 gmm_view(m_seq, drop_zeros = FALSE)$covs, tolerance = 0)
  }
  test_mean_pool()

  # ... and the same holds when the pool takes the bypoint (variable-k)
  # fallback path
  test_mean_bypoint_pool <- function() {
    pool <- mizu::mizu_pool(2L)
    on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
    m_seq <- mean(b_vk)
    m_par <- mean(b_vk, pool = pool)
    expect_equal(m_par@points, m_seq@points, tolerance = 0)
    expect_equal(gmm_view(m_par)$w, gmm_view(m_seq)$w, tolerance = 0)
    expect_equal(gmm_view(m_par, drop_zeros = FALSE)$covs,
                 gmm_view(m_seq, drop_zeros = FALSE)$covs, tolerance = 1e-12)
  }
  test_mean_bypoint_pool()
}
