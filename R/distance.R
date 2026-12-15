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
#' The two inputs are first resampled (via [fiber::reparametrize()]) onto a
#' common number of points `P = max(n_points(x), n_points(y))`, then the
#' squared GMM-OT distance (from `ot.gmm.gmm_ot_loss`) between the two GMMs
#' attached to each arc-length position is integrated with the trapezoidal
#' rule along the symmetric arc-length grid, and the square root of the
#' integral is returned.
#'
#' @param x,y A `fiber::streamline` or `fiber::bundle` with per-point GMMs
#'   stored in `@point_data`.
#' @param n_points Optional. If given, both inputs are resampled onto exactly
#'   this many points regardless of their original counts.
#' @param ... Unused, for extensibility.
#'
#' @returns A single non-negative number, the GMM-OT distance between `x` and
#'   `y`.
#'
#' @export
gmm_distance <- function(x, y, n_points = NULL, ...) {
  if (fiber::is_bundle(x)) {
    x <- .bundle_to_streamline(x)
  }
  if (fiber::is_bundle(y)) {
    y <- .bundle_to_streamline(y)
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

# collapse a bundle to a single streamline by binding all streamlines end to
# end. Used when a user passes a bundle to gmm_distance() so that the
# distance is between the union of the bundles' constituent streamlines.
.bundle_to_streamline <- function(b) {
  if (length(b@streamlines) == 0L) stop("Empty bundle.")
  points <- do.call(rbind, lapply(b@streamlines, function(s) s@points))
  K <- max(vapply(b@streamlines, .gmm_width, integer(1L)))
  n <- nrow(points)
  w <- matrix(0, n, K)
  C <- array(0, c(n, K, 6L))
  off <- 0L
  for (s in b@streamlines) {
    p <- s@n_points
    pd <- s@point_data
    for (j in seq_len(.gmm_width(s))) w[off + seq_len(p), j] <- pd[[.gmm_w_name(j)]]
    for (j in seq_len(.gmm_width(s))) {
      for (q in seq_along(.gmm_cov_lls)) {
        ll <- .gmm_cov_lls[q]
        C[off + seq_len(p), j, q] <- pd[[.gmm_cov_name(ll, j)]]
      }
    }
    off <- off + p
  }
  out <- fiber::streamline(points)
  k <- unlist(lapply(b@streamlines, function(s) as.integer(s@point_data$gmm_k)))
  out@point_data$gmm_k <- as.numeric(k)
  for (j in seq_len(K)) out@point_data[[.gmm_w_name(j)]] <- w[, j]
  for (j in seq_len(K)) {
    for (q in seq_along(.gmm_cov_lls)) {
      out@point_data[[.gmm_cov_name(.gmm_cov_lls[q], j)]] <- C[, j, q]
    }
  }
  out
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
