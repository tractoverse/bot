library(tinytest)
library(bot)
if (!reticulate::py_module_available("ot")) {
  exit_file("Python ot module not available")
}

# ---- helpers -------------------------------------------------------------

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

# ---- distance: symmetry, positivity, self-zero -----------------------------

s1 <- sl_gmm(P = 6L, k = 2L)
s2 <- sl_gmm(P = 9L, k = 1L, scale = 1.5)

# different point counts get resampled to a common grid
d12 <- gmm_distance(s1, s2)
d21 <- gmm_distance(s2, s1)
expect_true(is.finite(d12))
expect_equal(d12, d21, tolerance = 1e-6)

# self-distance is ~0 (not exactly 0 because of resampling/reparam checks)
expect_true(gmm_distance(s1, s1) < 1e-6)
expect_true(gmm_distance(s2, s2) < 1e-6)

# distance is positive for distinct streamlines
expect_true(d12 > 0)

# scaling up coordinates increases the distance
d_scaled <- gmm_distance(sl_gmm(P = 6L, k = 2L, scale = 2), s2)
expect_true(d_scaled > d12)

# ---- gmm_distance on bundles -----------------------------------------------

# bundles give a pairwise distance matrix (same semantics as dist()), not a
# scalar
b1 <- fiber::bundle(streamlines = list(s1 = s1, s2 = s2))
b2 <- fiber::bundle(streamlines = list(s2 = s2))
d_b <- gmm_distance(b1, b2)
expect_true(is.matrix(d_b))
expect_equal(dim(d_b), c(2L, 1L))
# equals the pairwise dist() result
expect_equal(d_b, dist(b1, b2), tolerance = 1e-12)
# bundle vs streamline gives a 1-column matrix
d_bs <- gmm_distance(b1, s2)
expect_true(is.matrix(d_bs))
expect_equal(dim(d_bs), c(2L, 1L))
expect_equal(d_bs, dist(b1, s2), tolerance = 1e-12)

# ---- dist -------------------------------------------------------------------

d <- dist(b1)
expect_true(inherits(d, "dist"))
m <- as.matrix(d)
expect_equal(dim(m), c(2L, 2L))
expect_equal(m[1, 2], m[2, 1])
expect_equal(unname(diag(m)), c(0, 0))

# rectangular distances: streamline vs streamline
m12 <- dist(s1, s2)
expect_true(is.matrix(m12))
expect_equal(dim(m12), c(1L, 1L))

# rectangular between bundles of different sizes
b3 <- fiber::bundle(streamlines = list(a = s1, b = s2, c = s2))
m_b <- dist(b3, b1)
expect_equal(dim(m_b), c(3L, 2L))

# dist on a single streamline is 0
expect_equal(dist(s1), 0)

# dist on a 1-streamline bundle returns the zero dist of length 0
b_1 <- fiber::bundle(streamlines = list(a = s1))
d_1 <- dist(b_1)
expect_true(inherits(d_1, "dist"))
expect_equal(length(d_1), 0)

# attaching bot must not break stats::dist() for ordinary objects: the
# class_any fallback delegates to base dist()
dm <- matrix(c(0, 1, 1, 0, 2, 2, 0, 3, 3), nrow = 3)
d_base <- dist(dm)
expect_true(inherits(d_base, "dist"))
expect_equal(as.matrix(d_base), as.matrix(stats::dist(dm)))
# ... including methods with extra arguments
expect_equal(as.matrix(dist(dm, method = "manhattan")),
             as.matrix(stats::dist(dm, method = "manhattan")))

# gmm_distance with an explicit n_points resamples both inputs onto it
d_np <- gmm_distance(s1, s2, n_points = 20L)
expect_true(is.finite(d_np))
expect_equal(d_np, gmm_distance(s2, s1, n_points = 20L), tolerance = 1e-6)
# n_points = current count leaves the streamline untouched (identity result)
expect_equal(gmm_distance(s1, s1, n_points = s1@n_points), 0, tolerance = 1e-8)

# gmm_distance on an empty bundle gives an empty pairwise matrix
d_empty <- gmm_distance(fiber::bundle(streamlines = list()), s1)
expect_true(is.matrix(d_empty))
expect_equal(dim(d_empty), c(0L, 1L))

# ---- worker-side per-streamline cache in .map_pair_distances() ---------------
# The same pairwise values must come out of the cached path (used for both the
# sequential and mizu-pool maps) as from the generated dist object, and the
# cache must stay correct when streamlines repeat across pairs (rectangular
# case with different bundles on the two sides).
pairs <- which(lower.tri(matrix(0, length(b1@streamlines), length(b1@streamlines))), arr.ind = TRUE)
vals_cache <- bot:::.map_pair_distances(pairs, b1@streamlines, b1@streamlines, NULL)
d_cache <- matrix(0, length(b1@streamlines), length(b1@streamlines))
for (r in seq_len(nrow(pairs))) {
  d_cache[pairs[r, 1L], pairs[r, 2L]] <- d_cache[pairs[r, 2L], pairs[r, 1L]] <- vals_cache[r]
}
expect_equal(unname(d_cache), unname(as.matrix(dist(b1))), tolerance = 1e-12)
# rectangular: distinct Sx/Sy share no cache entries
rect <- expand.grid(i = seq_along(b3@streamlines), j = seq_along(b1@streamlines))
vals_rect <- bot:::.map_pair_distances(rect, b3@streamlines, b1@streamlines, NULL)
expect_equal(unname(matrix(vals_rect, nrow = length(b3@streamlines))),
             unname(dist(b3, b1)), tolerance = 1e-12)
