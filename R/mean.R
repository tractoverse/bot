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

gmm_barycenter <- function(list_of_gmms, w_bar = NULL, iterations = 100L,
                           pool = NULL) {
  if (length(list_of_gmms) == 0L) {
    stop("list_of_gmms must contain at least one GMM (or point-list of GMMs).")
  }
  if (is.null(list_of_gmms[[1L]]$means)) {
    # list of P point-lists, each with the S per-point GMMs at that position:
    # solved as ONE batched call, with an optional pool distributing the P
    # points over the pool's R worker processes
    return(.gmm_barycenter_batched(list_of_gmms, w_bar, iterations, pool))
  }
  # Historical per-point form (P = 1): a list of S per-point GMMs, mirroring
  # POT's gmm_barycenter_fixed_point signature. Delegates unchanged.
  K <- length(list_of_gmms)
  means_list <- lapply(list_of_gmms, function(gm) gm$means)
  covs_list <- lapply(list_of_gmms, function(gm) gm$covs)
  w_list <- lapply(list_of_gmms, function(gm) gm$w)
  weights <- rep(1 / K, K)
  .py_gmm_barycenter(means_list, covs_list, w_list, weights,
                     w_bar = w_bar, iterations = iterations)
}

# Batched form of gmm_barycenter(): list_of_gmms is a list of P point-lists,
# each holding the S per-point GMMs (means (k, 3), covs (k, 3, 3), w (k,), as
# built by .point_gmm()) at that position. One batched Python call solves all P
# points (batched_gmm_barycenter, inst/python/gmm_ot.py); with a pool the P
# points are distributed over the pool's R workers like .mean_barycenters().
# Returns a list indexed by position, each entry a list(means = (K, 3),
# covs = (K, 3, 3)) with K the component count of the first GMM of each
# point-list (the fixed-point init, as in POT's per-point solver). w_bar is
# uniform unless supplied.
.gmm_barycenter_batched <- function(list_of_gmms, w_bar, iterations, pool) {
  P <- length(list_of_gmms)
  S <- length(list_of_gmms[[1L]])
  if (S == 0L) stop("Each point-list must contain at least one GMM.")
  counts <- vapply(list_of_gmms, length, integer(1L))
  if (any(counts != S)) {
    stop("All point-lists must contain the same number of GMMs (found ",
         paste(counts, collapse = ", "), ").")
  }
  K <- length(list_of_gmms[[1L]][[1L]]$w)
  # the batched solver needs one common component count K for the barycenters
  # (m_init is (P, K, 3)); the first GMM of each point-list initialises its
  # point's barycenter and must therefore have exactly K components. Source
  # GMMs may vary (zero-padded below).
  init_counts <- vapply(list_of_gmms, function(pt) length(pt[[1L]]$w),
                        integer(1L))
  if (any(init_counts != K)) {
    stop("The first GMM of every point-list must have the same number of ",
         "components (found ", paste(init_counts, collapse = ", "),
         ", expected ", K, ").")
  }
  # a source GMM may have more components than the reference's K; zero-pad
  # components beyond each GMM's own count (zero-weight components contribute
  # nothing to the OT)
  K_src <- max(vapply(list_of_gmms, function(pt) {
    max(vapply(pt, function(gm) length(gm$w), integer(1L)))
  }, integer(1L)))
  m_s <- array(0, c(S, P, K_src, 3L))
  C_s <- array(0, c(S, P, K_src, 3L, 3L))
  w_s <- array(0, c(S, P, K_src))
  for (i in seq_len(P)) {
    pt <- list_of_gmms[[i]]
    for (s in seq_len(S)) {
      k_i <- length(pt[[s]]$w)
      m_s[s, i, seq_len(k_i), ] <- pt[[s]]$means
      C_s[s, i, seq_len(k_i), , ] <- pt[[s]]$covs
      w_s[s, i, seq_len(k_i)] <- pt[[s]]$w
    }
  }
  # initialise each point from the first GMM of its point-list. w_bar is
  # uniform by default (as in the per-point path), not the init GMM's weights.
  m_init <- array(0, c(P, K, 3L))
  C_init <- array(0, c(P, K, 3L, 3L))
  for (i in seq_len(P)) {
    k_i <- length(list_of_gmms[[i]][[1L]]$w)
    m_init[i, seq_len(k_i), ] <- list_of_gmms[[i]][[1L]]$means
    C_init[i, seq_len(k_i), , ] <- list_of_gmms[[i]][[1L]]$covs
  }
  if (is.null(w_bar)) {
    w_bar <- matrix(1 / K, P, K)
  } else if (is.numeric(w_bar) && is.null(dim(w_bar))) {
    if (length(w_bar) != K) {
      stop("w_bar must have one weight per component (length ", K, ").")
    }
    w_bar <- matrix(w_bar, P, K, byrow = TRUE)
  } else if (!is.matrix(w_bar) || nrow(w_bar) != P || ncol(w_bar) != K) {
    stop("w_bar must be a length-", K, " vector or a (", P, ", ", K,
         ") matrix.")
  }
  weights <- rep(1 / S, S)
  f <- function(idx, m_s, C_s, w_s, m_init, C_init, w_bar, weights, K,
                iterations) {
    idx <- as.integer(idx)
    res <- .gmm_barycenter_batched_py(
      m_s[, idx, , , drop = FALSE], C_s[, idx, , , , drop = FALSE],
      w_s[, idx, , drop = FALSE],
      m_init[idx, , , drop = FALSE], C_init[idx, , , , drop = FALSE],
      w_bar[idx, , drop = FALSE], weights,
      iterations = iterations
    )
    lapply(seq_along(idx), function(j) {
      list(
        means = array(res$means[j, , , drop = FALSE], dim = c(K, 3L)),
        covs = array(res$covs[j, , , , drop = FALSE], dim = c(K, 3L, 3L))
      )
    })
  }
  if (is.null(pool) ||
      !requireNamespace("mizu", quietly = TRUE) ||
      !inherits(pool, "mizu_pool")) {
    return(f(seq_len(P), m_s, C_s, w_s, m_init, C_init, w_bar, weights, K,
             iterations))
  }
  n_workers <- length(mizu::mizu_pool_info(pool)$workers)
  # mizu's default routing calls `f` once per element of the mapped input. A
  # per-element call would solve single points (each a full fixed-point
  # iteration with a Python bridge round trip); map instead over contiguous
  # index slices so each call solves a whole batch of points in ONE Python
  # call. Result order is preserved (slices are contiguous and mizu splices
  # them back in order).
  slices <- .point_slices(P, n_workers)
  handle <- mizu::mizu_map(
    pool, slices, f,
    m_s = m_s, C_s = C_s, w_s = w_s,
    m_init = m_init, C_init = C_init, w_bar = w_bar, weights = weights, K = K,
    iterations = iterations
  )
  unlist(mizu::mizu_collect(handle), recursive = FALSE)
}

# Split the P point indices into `n` contiguous slices, one per pool worker,
# so a mizu map over the result solves each slice in one batched Python call.
.point_slices <- function(P, n) {
  n <- min(P, n)
  lapply(seq_len(n), function(k) {
    lo <- floor((k - 1) * P / n) + 1L
    hi <- floor(k * P / n)
    lo:hi
  })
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
# All P positions are solved in ONE batched Python call (batched_gmm_barycenter,
# see inst/python/gmm_ot.py): the per-point solves are independent fixed point
# iterations, so the batch is bit-for-bit invariant to how the P points are
# split across calls. With a mizu pool the P points are therefore distributed
# over the pool's R worker processes (like .map_pair_distances() for dist()),
# each worker computing the batch for its slice of points; without one (or when
# mizu is unavailable) the whole batch runs in this session. The returned list
# is indexed by position.
.mean_barycenters <- function(gv, ref_idx, P, pool) {
  # The batched path requires every point's barycenter to have the same number
  # of components (the projection scale n in POT's solver is the reference
  # component count of that point). This holds whenever the reference GMM's
  # per-point counts are constant; otherwise fall back to per-point solves.
  k_ref <- vapply(gv[[ref_idx]]$w, length, integer(1L))
  if (length(unique(k_ref)) == 1L) {
    .mean_barycenters_batched(gv, ref_idx, P, pool)
  } else {
    .mean_barycenters_bypoint(gv, ref_idx, P, pool)
  }
}

# Batched path: all P positions' barycenters share the reference's K
# components, so they group into one (S, P, K, ...) array and are solved in a
# single Python call per worker (see R/python.R, .gmm_barycenter_batched_py).
# With a pool the P points are split into one chunk per worker; without one
# (or when mizu is unavailable) the whole batch runs in this session. Each
# worker's batch is bit-for-bit invariant to the point split, so the pool
# result equals the sequential one exactly.
.mean_barycenters_batched <- function(gv, ref_idx, P, pool) {
  S <- length(gv)
  K <- length(gv[[ref_idx]]$w[[1L]])
  # The barycenter keeps the reference's component count K, but a source
  # streamline may have more components (its per-point GMM is then transported
  # with a (K, k_src) plan, as in POT's per-point solver). Assemble the source
  # arrays with the max component count over all streamlines and points;
  # components beyond each point's own count are zero-padded and contribute
  # nothing to the OT.
  K_src <- max(vapply(gv, function(g)
    max(vapply(g$w, length, integer(1L))), integer(1L)))
  # assemble the per-streamline arrays, zero-padding components beyond each
  # point's own count (zero-weight components contribute nothing to the OT)
  m_s <- array(0, c(S, P, K_src, 3L))
  C_s <- array(0, c(S, P, K_src, 3L, 3L))
  w_s <- array(0, c(S, P, K_src))
  for (s in seq_len(S)) {
    g <- gv[[s]]
    for (i in seq_len(P)) {
      k_i <- length(g$w[[i]])
      m_s[s, i, seq_len(k_i), ] <- matrix(rep(g$means[i, ], each = k_i), nrow = k_i)
      C_s[s, i, seq_len(k_i), , ] <- g$covs[[i]]
      w_s[s, i, seq_len(k_i)] <- g$w[[i]]
    }
  }
  # initialise every point's barycenter from the reference GMM at that point;
  # w_bar is uniform (POT's fixed-point solver defaults to uniform when the
  # per-point path passes w_bar = NULL), not the reference's own weights
  m_init <- array(0, c(P, K, 3L))
  C_init <- array(0, c(P, K, 3L, 3L))
  w_bar <- matrix(1 / K, P, K)
  for (i in seq_len(P)) {
    k_i <- length(gv[[ref_idx]]$w[[i]])
    m_init[i, seq_len(k_i), ] <- matrix(
      rep(gv[[ref_idx]]$means[i, ], each = k_i), nrow = k_i)
    C_init[i, seq_len(k_i), , ] <- gv[[ref_idx]]$covs[[i]]
  }
  weights <- rep(1 / S, S)
  # solve a slice of points; returns a list (one entry per point) of the
  # per-point barycenter means/covs, each shaped (K, d)/(K, d, d)
  f <- function(idx, m_s, C_s, w_s, m_init, C_init, w_bar, weights, K) {
    idx <- as.integer(idx)
    res <- .gmm_barycenter_batched_py(
      m_s[, idx, , , drop = FALSE], C_s[, idx, , , , drop = FALSE],
      w_s[, idx, , drop = FALSE],
      m_init[idx, , , drop = FALSE], C_init[idx, , , , drop = FALSE],
      w_bar[idx, , drop = FALSE], weights
    )
    lapply(seq_along(idx), function(j) {
      # res$means[j, , , drop = FALSE] keeps a leading singleton (1, K, d);
      # unfold it so nrow(means) == K downstream
      list(
        means = array(res$means[j, , , drop = FALSE], dim = c(K, 3L)),
        covs = array(res$covs[j, , , , drop = FALSE], dim = c(K, 3L, 3L))
      )
    })
  }
  if (is.null(pool) ||
      !requireNamespace("mizu", quietly = TRUE) ||
      !inherits(pool, "mizu_pool")) {
    return(f(seq_len(P), m_s, C_s, w_s, m_init, C_init, w_bar, weights, K))
  }
  # one slice per worker so each worker batch-solves its points in ONE Python
  # call (mizu maps per input element, so mapping seq_len(P) would solve one
  # point per call; see .point_slices())
  n_workers <- length(mizu::mizu_pool_info(pool)$workers)
  handle <- mizu::mizu_map(
    pool, .point_slices(P, n_workers), f,
    m_s = m_s, C_s = C_s, w_s = w_s,
    m_init = m_init, C_init = C_init, w_bar = w_bar, weights = weights, K = K
  )
  unlist(mizu::mizu_collect(handle), recursive = FALSE)
}

# Fallback: per-point sequential/pooled solves (variable component counts).
# Each position's barycenter is an independent fixed-point solve, so with a
# pool the P positions are distributed over the pool's R worker processes like
# .map_pair_distances() for dist().
.mean_barycenters_bypoint <- function(gv, ref_idx, P, pool) {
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

