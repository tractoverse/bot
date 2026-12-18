# Distance between two streams (or bundles) in the GMM-optimal-transport sense.
#
# Both inputs are first resampled onto a common number of points
# P = max(n_points(x), n_points(y)) via `fiber::reparametrize()`, which
# linearly interpolates every scalar-wise `@point_data` vector along the
# arc-length grid. Then, at each arc-length position, the squared GMM-OT
# distance (batched across all positions in one Python call; see
# inst/python/gmm_ot.py, `ot.gmm.gmm_ot_loss` per point) between the two
# per-point GMMs is integrated with the trapezoidal rule and the square root
# is taken.

#' Distance between two GMM-valued streamlines or bundles
#'
#' @description
#' Computes the GMM optimal transport distance between two fibre bundles, seen
#' as sets of streamlines carrying a per-point Gaussian mixture model
#' (stored in `@point_data`, see [gmm_set()]).
#'
#' Two streamlines are compared by resampling (via [fiber::reparametrize()])
#' onto a common number of points `P = max(n_points(x), n_points(y))`, then
#' integrating the squared GMM-OT distance (the `ot.gmm.gmm_ot_loss` of Delon
#' & Desolneux, computed for all positions in one batched call) between the
#' two GMMs attached to each arc-length position with the trapezoidal rule
#' along the symmetric arc-length grid; the square root of the integral is
#' the distance.
#'
#' When at least one of `x`, `y` is a bundle, the result is the pairwise
#' matrix of distances between the constituent streamlines (see [dist()]),
#' not a scalar: this makes `gmm_distance()` on bundles consistent with the
#' pairwise semantics of [dist()].
#'
#' @param x,y A `fiber::streamline` or `fiber::bundle` with per-point GMMs
#'   stored in `@point_data`.
#' @param n_points Optional. If given, both inputs are resampled onto exactly
#'   this many points regardless of their original counts.
#' @param ... Unused, for extensibility.
#'
#' @returns A single non-negative number when both `x` and `y` are
#'   streamlines; otherwise a matrix of pairwise distances (see [dist()]).
#'
#' @examplesIf reticulate::py_available(initialize = FALSE) && reticulate::py_module_available("ot.gmm")
#' sl <- fiber::streamline(cbind(
#'   X = seq(0, 1, length.out = 8),
#'   Y = seq(0, 2, length.out = 8),
#'   Z = seq(0, 0.5, length.out = 8)
#' ))
#' covs <- array(0, c(8, 2, 3, 3))
#' for (i in 1:8) {
#'   covs[i, 1, , ] <- diag(3)
#'   covs[i, 2, , ] <- 2 * diag(3)
#' }
#' sl <- gmm_set(sl, covs = covs, w = c(0.5, 0.5))
#' gmm_distance(sl, sl)
#' sl2 <- gmm_set(
#'   fiber::streamline(cbind(
#'     X = seq(0, 2, length.out = 8),
#'     Y = seq(0, 2, length.out = 8),
#'     Z = seq(0, 0.5, length.out = 8)
#'   )),
#'   covs = covs, w = c(0.5, 0.5)
#' )
#' gmm_distance(sl, sl2)
#'
#' @export
gmm_distance <- function(x, y, n_points = NULL, ...) {
  if (fiber::is_bundle(x) || fiber::is_bundle(y)) {
    return(dist(x, y, ...))
  }
  nx <- x@n_points
  ny <- y@n_points
  P <- if (is.null(n_points)) max(nx, ny) else n_points
  if (P != nx) x <- .reparam(x, P)
  if (P != ny) y <- .reparam(y, P)
  sqrt(.gmm_distance2(x, y))
}

# helper: reparametrize a GMM-streamline and fix the interpolated gmm_k
.reparam <- function(s, P) {
  s <- fiber::reparametrize(s, n_points = P)
  .fix_gmm_k_after_reparam(s)
}

# Squared distance between two same-length GMM-valued streamlines.
.gmm_distance2 <- function(x, y) {
  nx <- x@n_points
  stopifnot(nx == y@n_points)
  gx <- gmm_view(x)
  gy <- gmm_view(y)
  # symmetric arc-length weights: mean of the two segment-length grids
  seg <- (sqrt(rowSums(diff(x@points)^2)) + sqrt(rowSums(diff(y@points)^2))) / 2
  n <- nx
  # one batched Python call for all n point pairs: assemble the (n, K, 3) /
  # (n, K, 3, 3) / (n, K) arrays, zero-padding per-point component counts to
  # the *common* width K over both streamlines (zero-weight components
  # contribute nothing to the OT)
  K <- max(vapply(gx$w, length, integer(1L)), vapply(gy$w, length, integer(1L)))
  bx <- .gmm_batch_arrays(gx, n, K)
  by <- .gmm_batch_arrays(gy, n, K)
  vals <- .gmm_ot_loss_batched_py(bx$means, bx$covs, bx$w, by$means, by$covs, by$w)
  # trapezoidal integration: length of each segment times mean of endpoints
  sum(seg * (vals[-1] + vals[-n]) / 2)
}

# Assemble the per-point GMMs of a streamline into zero-padded batch arrays:
# `g` is the list from gmm_view(x, drop_zeros = TRUE) (means (n, 3), covs and
# w lists of per-point entries with k[i] components). Returns a list with
# means (n, K, 3), covs (n, K, 3, 3), w (n, K), where K is the (shared, both
# streamlines) maximum component count; points with fewer components are
# zero-padded, which the batched Python loss treats as contributing nothing.
.gmm_batch_arrays <- function(g, n, K) {
  # `n` must be the number of points of `g`: the means are assigned whole into
  # each component slice (m[, j, ] <- g$means), so a mismatch would silently
  # mis-assign. Callers pass n = nrow(g$means) (the resampled point count).
  stopifnot(n == nrow(g$means))
  k <- vapply(g$w, length, integer(1L))
  m <- array(0, c(n, K, 3L))
  for (j in seq_len(K)) m[, j, ] <- g$means
  C <- array(0, c(n, K, 3L, 3L))
  W <- matrix(0, n, K)
  for (i in seq_len(n)) {
    C[i, seq_len(k[i]), , ] <- g$covs[[i]]
    W[i, seq_len(k[i])] <- g$w[[i]]
  }
  list(means = m, covs = C, w = W)
}

# Distance between one pair of streamlines, reusing per-streamline resampled
# GMM views from a worker-side cache. In a pairwise dist() map each streamline
# participates in ~(S-1) pairs, but its resampled points, gmm_view() and batch
# arrays are identical across those pairs, so the cache (a per-worker
# environment keyed by the streamline's index in the bundle, see
# .map_pair_distances()) stores one prep per (index, point count) and one set
# of K-padded batch arrays per (index, point count, K).
.pair_dist_cached <- function(x, y, cache_x, cache_y, ix, iy) {
  nx <- x@n_points
  ny <- y@n_points
  P <- if (nx == ny) nx else max(nx, ny)
  px <- .prep_cached(cache_x, ix, x, P)
  py <- .prep_cached(cache_y, iy, y, P)
  K <- max(
    vapply(px$view$w, length, integer(1L)),
    vapply(py$view$w, length, integer(1L))
  )
  bx <- .batch_cached(px, K)
  by <- .batch_cached(py, K)
  # symmetric arc-length weights: mean of the two segment-length grids
  seg <- (sqrt(rowSums(diff(px$s@points)^2)) +
    sqrt(rowSums(diff(py$s@points)^2))) / 2
  n <- px$n
  vals <- .gmm_ot_loss_batched_py(
    bx$means, bx$covs, bx$w,
    by$means, by$covs, by$w
  )
  sqrt(sum(seg * (vals[-1] + vals[-n]) / 2))
}

# lazily compute and cache the resampled (to P points) streamline, its
# gmm_view() and a slot for the K-padded batch arrays; one entry per
# (streamline index, point count)
.prep_cached <- function(cache, idx, s, P) {
  key_idx <- as.character(idx)
  if (is.null(cache[[key_idx]])) cache[[key_idx]] <- new.env(parent = emptyenv())
  sub <- cache[[key_idx]]
  key <- as.character(P)
  prep <- sub[[key]]
  if (is.null(prep)) {
    xs <- if (s@n_points != P) .reparam(s, P) else s
    prep <- sub[[key]] <- list(
      s = xs,
      n = xs@n_points,
      view = gmm_view(xs),
      batch = new.env(parent = emptyenv())
    )
  }
  prep
}

# K-zero-padded batch arrays of a prepped streamline, cached per K (K takes
# only the component widths present in the bundle, so at most a few entries)
.batch_cached <- function(prep, K) {
  key <- as.character(K)
  if (is.null(prep$batch[[key]])) {
    prep$batch[[key]] <- .gmm_batch_arrays(prep$view, prep$n, K)
  }
  prep$batch[[key]]
}
