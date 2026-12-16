# Distance between two streams (or bundles) in the GMM-optimal-transport sense.
#
# Both inputs are first resampled onto a common number of points
# P = max(n_points(x), n_points(y)) via `fiber::reparametrize()`, which
# linearly interpolates every scalar-wise `@point_data` vector along the
# arc-length grid. Then, at each arc-length position, the squared GMM-OT
# distance (ot.gmm.gmm_ot_loss) between the two per-point GMMs is integrated
# with the trapezoidal rule and the square root is taken.

#' Distance between two GMM-valued streamlines or bundles
#'
#' @description
#' Computes the GMM optimal transport distance between two fibre bundles, seen
#' as sets of streamlines carrying a per-point Gaussian mixture model
#' (stored in `@point_data`, see [gmm_set()]).
#'
#' Two streamlines are compared by resampling (via [fiber::reparametrize()])
#' onto a common number of points `P = max(n_points(x), n_points(y))`, then
#' integrating the squared GMM-OT distance (from `ot.gmm.gmm_ot_loss`) between
#' the two GMMs attached to each arc-length position with the trapezoidal rule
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
  # integrate pointwise squared GMM-OT distances with the trapezoidal rule
  vals <- numeric(n)
  for (i in seq_len(n)) {
    px <- .point_gmm(gx, i)
    py <- .point_gmm(gy, i)
    vals[i] <- .gmm_ot_loss_py(px$means, px$covs, px$w, py$means, py$covs, py$w)
  }
  # trapezoidal integration: length of each segment times mean of endpoints
  sum(seg * (vals[-1] + vals[-n]) / 2)
}
