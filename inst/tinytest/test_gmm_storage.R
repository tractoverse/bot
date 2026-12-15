library(tinytest)
library(bot)

# ---- helpers -------------------------------------------------------------

# a GMM streamline with P points, k components per point; covariances are
# built per point (array() must not be used to recycle a 3x3 across P)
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

# ---- gmm_set / gmm_view roundtrip ----------------------------------------

# (a) array input is recovered exactly by gmm_view (drop_zeros = FALSE)
sl <- sl_gmm(P = 5L, k = 2L)
gv <- gmm_view(sl, drop_zeros = FALSE)
expect_equal(gv$means, sl@points)
expect_equal(gv$w, matrix(rep(c(1/3, 2/3), 5L), nrow = 5L, byrow = TRUE),
             tolerance = 1e-8)
# component 1 has cov 2*I, component 2 has cov 3*I at every point
for (j in 1:2) {
  got <- gv$covs[, j, , ]
  expected <- array(0, c(5L, 3L, 3L))
  for (i in seq_len(5L)) expected[i, , ] <- diag(3) * (1 + j)
  expect_equal(got, expected)
}

# (b) drop_zeros = TRUE returns per-point lists with k[i] components
gv2 <- gmm_view(sl)
expect_equal(length(gv2$covs), 5L)
expect_equal(dim(gv2$covs[[1]]), c(2L, 3L, 3L))
expect_equal(gv2$w[[1]], c(1/3, 2/3))

# (c) per-point list-of-matrices input roundtrips
sl2 <- bot::gmm_set(
  fiber::streamline(sl@points),
  covs = gv2$covs,
  w = gv2$w
)
expect_equal(gmm_view(sl2, drop_zeros = FALSE)$covs,
             gmm_view(sl, drop_zeros = FALSE)$covs)
expect_equal(gmm_view(sl2, drop_zeros = FALSE)$w,
             gmm_view(sl, drop_zeros = FALSE)$w)

# (d) shared weight vector is accepted and expanded per point
sl3 <- bot::gmm_set(fiber::streamline(sl@points), covs = gv$covs, w = c(0.25, 0.75))
expect_equal(gmm_view(sl3, drop_zeros = FALSE)$w,
             matrix(rep(c(0.25, 0.75), 5L), nrow = 5L, byrow = TRUE))

# (e) heterogeneous component counts per point
covs <- list(
  array(diag(3), c(1L, 3L, 3L)),
  array(diag(3) * 2, c(2L, 3L, 3L)),
  array(diag(3) * 3, c(1L, 3L, 3L))
)
w <- list(1, c(0.5, 0.5), 1)
sl4 <- bot::gmm_set(fiber::streamline(cbind(X = 1:3, Y = 1:3, Z = 1:3)),
                    covs = covs, w = w)
gv4 <- gmm_view(sl4, drop_zeros = FALSE)
expect_equal(unname(gv4$w), matrix(c(1, .5, 1, 0, .5, 0), nrow = 3L))
gv4d <- gmm_view(sl4)
expect_equal(vapply(gv4d$w, length, integer(1L)), c(1L, 2L, 1L))
expect_equal(gv4d$w[[2]], c(0.5, 0.5))

# ---- storage convention ----------------------------------------------------

# keys present and K inferred from weight keys
expect_true("gmm_k" %in% names(sl@point_data))
expect_equal(bot:::.gmm_width(sl), 2L)

# gmm_k records component counts
expect_equal(as.integer(sl@point_data$gmm_k), rep(2L, 5L))
expect_equal(as.integer(sl4@point_data$gmm_k), c(1L, 2L, 1L))

# store-and-replace: calling gmm_set again removes the previous keys
sl5 <- bot::gmm_set(fiber::streamline(cbind(X = 1:3, Y = 1:3, Z = 1:3)),
                    covs = covs, w = w)
expect_equal(bot:::.gmm_width(sl5), 2L)
expect_equal(as.integer(sl5@point_data$gmm_k), c(1L, 2L, 1L))

# gmm_view on a non-GMM streamline errors
plain <- fiber::streamline(cbind(X = 1:3, Y = 1:3, Z = 1:3))
expect_error(gmm_view(plain))

# gmm_view with K == 0 (gmm_k key present, no gmm_w_* keys)
slK0 <- fiber::streamline(cbind(X = 1:3, Y = 1:3, Z = 1:3))
slK0@point_data$gmm_k <- as.numeric(1:3)
gv0 <- gmm_view(slK0)
expect_equal(gv0$means, slK0@points)
expect_null(gv0$covs)
expect_null(gv0$w)

# ---- name/covency helpers ----------------------------------------------------

expect_equal(bot:::.gmm_k_name(), "gmm_k")
expect_equal(bot:::.gmm_w_name(2), "gmm_w_2")
expect_equal(bot:::.gmm_cov_name("12", 3), "gmm_12_3")
expect_equal(bot:::.covs_mat(c(1, 2, 3, 4, 5, 6)),
             matrix(c(1, 2, 3, 2, 4, 5, 3, 5, 6), 3L, 3L))
expect_equal(bot:::.covs_mat_to_vec(bot:::.covs_mat(1:6)), c(1, 2, 3, 4, 5, 6))

# ---- gmm_set: list-of-P-lists input and empty per-point components ----------

# (f) covs as a list of P lists of K matrices
covs_ll <- list(
  list(diag(3), diag(3) * 2),
  list(diag(3) * 3)
)
w_ll <- list(c(0.5, 0.5), 1)
sl6 <- bot::gmm_set(fiber::streamline(cbind(X = 1:2, Y = 1:2, Z = 1:2)),
                    covs = covs_ll, w = w_ll)
gv6 <- gmm_view(sl6, drop_zeros = FALSE)
expect_equal(gv6$covs[1, 1, , ], diag(3))
expect_equal(gv6$covs[2, 1, , ], diag(3) * 3)
expect_equal(gv6$w[1, ], c(0.5, 0.5))

# (g) a point with zero components (empty list) roundtrips
sl7 <- bot::gmm_set(fiber::streamline(cbind(X = 1:2, Y = 1:2, Z = 1:2)),
                    covs = list(list(), list(diag(3) * 2)), w = list(1, 1))
gv7 <- gmm_view(sl7, drop_zeros = FALSE)
expect_equal(as.integer(sl7@point_data$gmm_k), c(1L, 1L))
expect_equal(gv7$covs[1, , , ], matrix(0, 3, 3))

# ---- gmm_set: invalid inputs error -------------------------------------------

expect_error(bot::gmm_set(plain, covs = "junk", w = list(1)),
             pattern = "`covs` must be")
expect_error(bot::gmm_set(plain, covs = array(diag(3), c(3, 1, 3, 3)), w = "junk"),
             pattern = "`w` must be")

# ---- .fix_gmm_k_after_reparam ----------------------------------------------

# a streamline whose component count varies across points (2 at the start,
# 4 at the end): interpolation makes gmm_k non-integer, the fixer rounds it
# back and zeroes every column past the rounded count
slA <- bot::gmm_set(
  fiber::streamline(cbind(X = 1:4, Y = 1:4, Z = 1:4)),
  covs = list(
    array(diag(3), c(2L, 3L, 3L)),
    array(diag(3) * 2, c(2L, 3L, 3L)),
    array(diag(3), c(4L, 3L, 3L)),
    array(diag(3) * 2, c(4L, 3L, 3L))
  ),
  w = list(c(.5, .5), c(.5, .5), rep(.25, 4), rep(.25, 4))
)
slA_re <- fiber::reparametrize(slA, n_points = 7L)
expect_true(any(slA_re@point_data$gmm_k %% 1 != 0))
slA_fixed <- bot:::.fix_gmm_k_after_reparam(slA_re)
expect_true(all(slA_fixed@point_data$gmm_k %% 1 == 0))
expect_true(all(slA_fixed@point_data$gmm_k >= 1))
# weights past the rounded count are exactly zeroed
pd <- slA_fixed@point_data
# interpolated counts: 2 2 2 3 4 4 4 for this geometry
expect_equal(pd$gmm_k, c(2, 2, 2, 3, 4, 4, 4), tolerance = 0)
for (i in seq_len(slA_fixed@n_points)) {
  k <- as.integer(pd$gmm_k[i])
  if (k < bot:::.gmm_width(slA_fixed)) {
    # component k+1 must be zeroed
    expect_equal(pd[[bot:::.gmm_w_name(k + 1L)]][i], 0, tolerance = 0)
    for (q in seq_along(bot:::.gmm_cov_lls)) {
      ll <- bot:::.gmm_cov_lls[q]
      expect_equal(pd[[bot:::.gmm_cov_name(ll, k + 1L)]][i], 0, tolerance = 0)
    }
  }
  if (k < bot:::.gmm_width(slA_fixed)) {
    for (j in seq.int(k + 1L, bot:::.gmm_width(slA_fixed))) {
      expect_equal(pd[[bot:::.gmm_w_name(j)]][i], 0, tolerance = 0)
    }
  }
}

# gmm_view on a fixed streamline reconstructs well-formed per-point GMMs
gvF <- gmm_view(slA_fixed)
expect_equal(length(gvF$covs), slA_fixed@n_points)
expect_true(all(vapply(gvF$covs, function(C) dim(C)[2], integer(1L)) == 3L))
