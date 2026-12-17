# Mean streamline of a bundle in the GMM-OT sense.
#
# The mean is computed by aligning all streamlines to a common number of
# points P = max over the bundle of n_points(s), and then taking, at each
# point:
#   * the mean point location (arithmetic mean of the resampled coordinates),
#   * the GMM-OT barycenter of the per-point GMMs, using ot.gmm's fixed-point
#     solver. The barycenter components are initialised from the GMM of the
#     streamline closest to the arithmetic-mean streamline (chosen by
#     gmm_distance), and the barycentric weights are uniform.
#
# The returned streamline keeps the same `@point_data` keys and stores the
# barycentric GMM in them.

gmm_barycenter <- function(list_of_gmms, w_bar = NULL, iterations = 100L) {
  K <- length(list_of_gmms)
  means_list <- lapply(list_of_gmms, function(gm) gm$means)
  covs_list <- lapply(list_of_gmms, function(gm) gm$covs)
  w_list <- lapply(list_of_gmms, function(gm) gm$w)
  weights <- rep(1 / K, K)
  .py_gmm_barycenter(means_list, covs_list, w_list, weights,
                     w_bar = w_bar, iterations = iterations)
}

.mean_streamline <- function(bundle, n_points = NULL, pool = NULL) {
  S <- length(bundle@streamlines)
  if (S == 0L) stop("Cannot compute the mean of an empty bundle.")
  # common point count
  counts <- vapply(bundle@streamlines, function(s) s@n_points, integer(1L))
  P <- if (is.null(n_points)) max(counts) else n_points
  sls <- lapply(bundle@streamlines, function(s)
    if (s@n_points == P) s else .reparam(s, P))
  # mean point locations
  pts <- array(0, c(P, 3))
  for (sl in sls) pts <- pts + sl@points
  pts <- pts / S
  # reference streamline: closest to the mean point path; its per-point GMMs
  # determine the initialisation (and hence the component counts) of the
  # pointwise barycenters
  ref_idx <- which.min(vapply(sls, function(s) {
    sum(sqrt(rowSums((s@points - pts)^2)))
  }, numeric(1)))
  # per-point barycenter, initialised from the reference GMM
  gv <- lapply(sls, gmm_view)
  barys <- .mean_barycenters(gv, ref_idx, P, pool)
  covs <- lapply(barys, function(bary) bary$covs)
  w <- lapply(barys, function(bary) {
    n_comp <- nrow(bary$means)
    rep(1 / n_comp, n_comp)
  })
  # assemble into a single streamline: the barycentric covariance at each point
  # has as many components as the reference GMM at that point
  out <- fiber::streamline(pts)
  out <- gmm_set(out, covs = covs, w = w)
  out
}

# Pointwise GMM-OT barycenters of the bundle at every position i in 1..P.
# Each position's barycenter is an independent fixed-point solve, so with a
# mizu pool the P positions are distributed over the pool's R worker
# processes (like .map_pair_distances() for dist()); without one (or when
# mizu is unavailable) they run sequentially in this session. The returned
# list is indexed by position.
.mean_barycenters <- function(gv, ref_idx, P, pool) {
  f <- function(i, gv, ref_idx) {
    gm <- lapply(gv, .point_gmm, i = i)
    # order so the reference GMM comes first; gmm_barycenter initialises the
    # fixed-point solver from the first input
    gm <- c(gm[ref_idx], gm[-ref_idx])
    gmm_barycenter(gm)
  }
  if (is.null(pool) ||
      !requireNamespace("mizu", quietly = TRUE) ||
      !inherits(pool, "mizu_pool")) {
    return(lapply(seq_len(P), function(i) f(i, gv, ref_idx)))
  }
  handle <- mizu::mizu_map(pool, seq_len(P), f,
                           gv = gv, ref_idx = ref_idx,
                           .n_chunks = P)
  mizu::mizu_collect(handle)
}

#' [mean()] method for `bundle` objects
#'
#' @description
#' Returns the mean streamline of a bundle, where the mean is computed
#' point-wise with the GMM optimal transport barycenter (ot.gmm's
#' `gmm_barycenter_fixed_point`).
#'
#' The mean is aligned to the maximally-resampled grid: every streamline is
#' resampled to `P = max(n_points(s))` points, the mean point path is the
#' arithmetic mean of the resampled coordinates, and at each point the
#' per-point GMMs are averaged with the GMM-OT barycenter. The barycenter is
#' initialised from the GMM of the streamline closest (in GMM-OT distance) to
#' the mean point path.
#'
#' `x` must be a `fiber::bundle` of GMM-valued streamlines. The optional
#' `n_points` forces every streamline onto exactly this many points before the
#' mean is computed; by default the maximally-resampled grid is used.
#'
#' With a [mizu](https://shikokuchuo.net/mizu/) pool (see below), the pointwise
#' barycenters are distributed over the pool's R worker processes; without one
#' (the default) they run sequentially in the calling session. Workers must
#' have `bot` installed; they re-resolve the Python bridge lazily (see
#' [gmm_distance()]). Further arguments in `...` are unused and only kept for
#' extensibility.
#'
#' @param pool Optional. A mizu pool handle (see `mizu::mizu_pool()`) whose R
#'   workers compute the per-point barycenters in parallel. `NULL` (the
#'   default) runs sequentially. Ignored (falling back to sequential) when
#'   mizu is not available.
#'
#' @returns A `fiber::streamline` carrying the mean per-point GMMs in
#'   `@point_data`.
#'
#' @seealso [mean()]
#' @name mean-fiber-bundle-method
#' @aliases mean,fiber::bundle-method
#' @usage NULL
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
#' sl2 <- gmm_set(
#'   fiber::streamline(cbind(
#'     X = seq(0, 2, length.out = 8),
#'     Y = seq(0, 2, length.out = 8),
#'     Z = seq(0, 0.5, length.out = 8)
#'   )),
#'   covs = covs, w = c(0.5, 0.5)
#' )
#' m <- mean(fiber::bundle(streamlines = list(sl, sl2)))
#' m
#' @export
S7::method(mean, fiber::bundle) <- function(x, n_points = NULL, pool = NULL, ...) {
  .mean_streamline(x, n_points = n_points, pool = pool)
}

