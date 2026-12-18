# Pairwise GMM-OT distances within a bundle.
#
# We define a `dist` S7 generic that dispatches on fiber bundle (and
# streamline) objects. Note that base `stats::dist` is *not* an S3 generic, so
# we cannot register a method on it with S7; instead bot exports its own
# generic. This mirrors the approach of packages like `proxy`.

#' Pairwise distances between GMM-valued streamlines
#'
#' @description
#' Computes the matrix of pairwise GMM optimal transport distances between all
#' streamlines of a bundle (or between a pair of streamlines / a streamline and
#' a bundle), using [gmm_distance()] on every pair.
#'
#' With a [mizu](https://shikokuchuo.net/mizu/) pool (see below), the pairwise
#' computations are distributed over the pool's R worker processes; without one
#' the computation runs sequentially in the calling session.
#'
#' For any input that is not a bot object (e.g. a numeric matrix or data
#' frame), the call is delegated to [stats::dist()], so attaching `bot` does
#' not mask the base function.
#'
#' @param x A `fiber::bundle` (or a single `fiber::streamline`).
#' @param y Optional. If given, the distances between `x` and `y` are computed
#'   (rectangular), otherwise within `x` (square symmetric). Both must carry
#'   per-point GMMs.
#' @param pool Optional. A mizu pool handle (see `mizu::mizu_pool()`) whose R
#'   workers compute the pairwise distances in parallel. `NULL` (the default)
#'   runs sequentially. The workers must have `bot` installed (they re-resolve
#'   the Python bridge lazily; see [gmm_distance()]), and the mizu package must
#'   be installed. Ignored (falling back to sequential) when mizu is not
#'   available.
#' @param ... Unused, for extensibility.
#'
#' @returns An object of class `dist` (like [stats::dist()]) when `y` is
#'   missing, or a numeric matrix when `y` is given.
#'
#' @importFrom stats as.dist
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
#' b <- fiber::bundle(streamlines = list(sl, sl2))
#' dist(b)
#' @export
dist <- S7::new_generic("dist", "x", function(x, y = NULL, pool = NULL, ...) {
  S7::S7_dispatch()
})

# Everything that is not a bot S7 object falls through to base [stats::dist()],
# so attaching bot never breaks `dist()` for ordinary matrices / data frames
# (stats::dist is a plain function, not an S3 generic, so S7 cannot register
# methods on it directly; the class_any fallback keeps base dispatch intact).
S7::method(dist, S7::class_any) <- function(x, y = NULL, pool = NULL, ...) {
  stats::dist(x, ...)
}

S7::method(dist, fiber::bundle) <- function(x, y = NULL, pool = NULL, ...) {
  if (!is.null(y)) {
    return(.pairwise_distance(x, y, pool = pool))
  }
  S <- length(x@streamlines)
  d <- matrix(0, S, S)
  if (S < 2L) {
    return(stats::as.dist(d))
  }
  pairs <- which(lower.tri(d), arr.ind = TRUE)
  vals <- .map_pair_distances(pairs, x@streamlines, x@streamlines, pool)
  for (r in seq_len(nrow(pairs))) {
    i <- pairs[r, 1L]
    j <- pairs[r, 2L]
    d[i, j] <- d[j, i] <- vals[r]
  }
  stats::as.dist(d)
}

S7::method(dist, fiber::streamline) <- function(x, y = NULL, pool = NULL, ...) {
  if (is.null(y)) {
    # distance of a streamline to itself is 0
    return(0)
  }
  .pairwise_distance(x, y, pool = pool)
}

.pairwise_distance <- function(x, y, pool = NULL) {
  Sx <- if (fiber::is_bundle(x)) x@streamlines else list(x)
  Sy <- if (fiber::is_bundle(y)) y@streamlines else list(y)
  pairs <- expand.grid(i = seq_along(Sx), j = seq_along(Sy))
  vals <- .map_pair_distances(pairs, Sx, Sy, pool)
  matrix(vals, nrow = length(Sx), ncol = length(Sy))
}

# Compute gmm_distance() over a data frame of (i, j) streamline index pairs.
# With a mizu pool, the pairs are mapped over the pool's workers; the function
# is serialized with its (small) enclosing environment, and the streamlines and
# the pair indices travel as constant arguments / map input.
.map_pair_distances <- function(pairs, Sx, Sy, pool) {
  # normalise to a plain unnamed 2-column matrix (callers produce either a
  # data frame from expand.grid() or a matrix from which(..., arr.ind=TRUE))
  pairs <- unname(as.matrix(pairs))
  # worker-side cache of resampled per-streamline GMM views; each streamline
  # participates in ~(S-1) pairs and is re-resolved for every one of them, so
  # the cache (populated lazily by .pair_dist_cached()) saves the reparam,
  # gmm_view() and batch-array assembly on all but the first use. The cache
  # lives in the closure environment, so each mizu worker gets its own copy
  # when `.f` is serialized once per map.
  cache <- new.env(parent = emptyenv())
  cache$x <- new.env(parent = emptyenv())
  # in the square-symmetric case (dist(bundle)) both sides are the same
  # streamlines, so share one cache and prep each streamline only once
  cache$y <- if (identical(Sx, Sy)) cache$x else new.env(parent = emptyenv())
  f <- function(k, Sx, Sy) {
    .pair_dist_cached(Sx[[pairs[k, 1L]]], Sy[[pairs[k, 2L]]],
                      cache$x, cache$y, pairs[k, 1L], pairs[k, 2L])
  }
  if (is.null(pool) ||
      !requireNamespace("mizu", quietly = TRUE) ||
      !inherits(pool, "mizu_pool")) {
    return(vapply(seq_len(nrow(pairs)), function(r) {
      f(r, Sx, Sy)
    }, numeric(1L)))
  }
  handle <- mizu::mizu_map(pool, seq_len(nrow(pairs)), f,
                           Sx = Sx, Sy = Sy, .template = numeric(1L),
                           .n_chunks = nrow(pairs))
  mizu::mizu_collect(handle)
}
