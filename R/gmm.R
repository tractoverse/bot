# Internal helpers to encode / decode a per-point Gaussian mixture model in the
# scalar-wise slot structure of a `fiber::streamline`.
#
# Convention (one streamline, P points, GMMs all centred at their point, so
# the mean is given by the point location):
#
#   @point_data$gmm_k          numeric vector of length P
#                              gmm_k[i] = number of components of the GMM at
#                              point i
#   @point_data$gmm_w_<j>      numeric vectors of length P, j = 1..K
#                              weight of component j at every point
#   @point_data$gmm_<ll>_<j>   numeric vectors of length P, j = 1..K,
#                              ll in 11, 12, 13, 22, 23, 33
#                              upper-triangular entries of the covariance of
#                              component j at every point
#
# because `@point_data` entries must be numeric vectors of length nrow(@points):
# the GMM parameters are stored scalar-wise, one vector of pointwise scalars
# per (component, parameter). K is the maximum number of components over the
# points of the streamline; points with fewer components store 0 weight and a
# zero covariance past gmm_k[i]. K is not stored: it is inferred from the
# number of `gmm_w_*` / `gmm_*_*` keys, so GMMs with different numbers of
# components can coexist and upsampling (`fiber::reparametrize()`) works by
# linear interpolation of each scalar-wise vector.

.gmm_k_name <- function() "gmm_k"
.gmm_w_name <- function(j) paste0("gmm_w_", j)
.gmm_cov_name <- function(ll, j) paste0("gmm_", ll, "_", j)
.gmm_cov_lls <- c("11", "12", "13", "22", "23", "33")

.gmm_keys <- function(x) grep("^gmm_", names(x@point_data), value = TRUE)

.is_gmm_streamline <- function(x) {
  fiber::is_streamline(x) && "gmm_k" %in% names(x@point_data)
}

.gmm_width <- function(x) {
  # K inferred from the number of weight keys
  sum(grepl("^gmm_w_", names(x@point_data)))
}

# Extract the (P, K) matrix of weights (zero-padded past gmm_k)
.gmm_w_mat <- function(pd, P, K) {
  w <- matrix(0, P, K)
  for (j in seq_len(K)) w[, j] <- pd[[.gmm_w_name(j)]]
  w
}

# Extract the (P, K, 3, 3) array of covariances (zero-padded past gmm_k)
.gmm_cov_array <- function(pd, P, K) {
  a <- array(0, c(P, K, 3L, 3L))
  for (j in seq_len(K)) {
    for (q in seq_along(.gmm_cov_lls)) {
      ll <- .gmm_cov_lls[q]
      v <- pd[[.gmm_cov_name(ll, j)]]
      ij <- as.integer(strsplit(ll, "")[[1]])
      a[, j, ij[1], ij[2]] <- v
      a[, j, ij[2], ij[1]] <- v
    }
  }
  a
}

.covs_mat_to_vec <- function(M) {
  c(M[1, 1], M[1, 2], M[1, 3], M[2, 2], M[2, 3], M[3, 3])
}

.covs_mat <- function(v) {
  # v: numeric vector of length 6 -> 3x3 symmetric matrix
  matrix(
    c(v[1], v[2], v[3], v[2], v[4], v[5], v[3], v[5], v[6]),
    nrow = 3L, ncol = 3L
  )
}

#' View the per-point GMM parameters of a streamline
#'
#' @description
#' Extracts the per-point Gaussian mixture models stored in a streamline and
#' returns them as arrays suitable for the `ot.gmm` module of the Python
#' Optimal Transport library: `$means` `(P, 3)`, `$covs` `(P, K, 3, 3)`,
#' `$w` `(P, K)`, where `K` is the (fixed) storage width.
#'
#' With `drop_zeros = TRUE`, the zero-padded components beyond each point's
#' `gmm_k` are removed and `$covs` / `$w` become lists (one entry per point,
#' with `k[i]` components each), the form expected by [gmm_distance()].
#'
#' @param x A `fiber::streamline` storing per-point GMMs (key `gmm_k` plus the
#'   `gmm_w_*`, `gmm_*_*` scalar-wise keys in `@point_data`).
#' @param drop_zeros Logical. If `TRUE` (default) the zero-padded components
#'   beyond each point's `gmm_k` are dropped.
#'
#' @returns A named list with elements `means` (matrix), `covs` and `w`.
#'
#' @examples
#' # a streamline with one 2-component GMM per point (distinct covariances)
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
#' gmm_view(sl)
#'
#' @export
gmm_view <- function(x, drop_zeros = TRUE) {
  stopifnot(.is_gmm_streamline(x))
  n <- x@n_points
  k <- as.integer(x@point_data$gmm_k)
  K <- .gmm_width(x)
  means <- x@points
  if (K == 0L) {
    return(list(means = means, covs = NULL, w = NULL))
  }
  w <- .gmm_w_mat(x@point_data, n, K)
  C <- .gmm_cov_array(x@point_data, n, K)
  if (drop_zeros) {
    covs <- lapply(seq_len(n), function(i) {
      kk <- k[i]
      out <- array(0, c(kk, 3L, 3L))
      for (j in seq_len(kk)) out[j, , ] <- C[i, j, , ]
      out
    })
    w <- lapply(seq_len(n), function(i) w[i, seq_len(k[i])])
    return(list(means = means, covs = covs, w = w))
  }
  list(means = means, covs = C, w = w)
}

#' Store per-point GMM parameters on a streamline
#'
#' @description
#' Stores the per-point Gaussian mixture models into the `@point_data` of a
#' `fiber::streamline` using the scalar-wise storage convention of
#' [gmm_view()]. Means are *not* stored: the GMMs are centred at their point,
#' so the mean of each component is the point location itself.
#'
#' @param x A `fiber::streamline` whose `@point_data` will receive the `gmm_k`,
#'   `gmm_w_*` and `gmm_*_*` keys.
#' @param covs Either an array of shape `(P, K, 3, 3)`, a list of `P` matrices
#'   of shape `(K, 3, 3)`, or a list of `P` lists of `K` covariance matrices of
#'   shape `(3, 3)` (one covariance per component, per point).
#' @param w Either a matrix of shape `(P, K)`, a list of `P` numeric vectors
#'   of component weights, or a single numeric vector shared by all points.
#'
#' @returns A copy of `x` with the GMM parameters stored in `@point_data`.
#'   Since S7 objects are copy-on-modify, the result must be assigned, e.g.
#'   `x <- gmm_set(x, covs, w)`.
#'
#' @examples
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
#' gmm_view(sl)
#'
#' @export
gmm_set <- function(x, covs, w) {
  stopifnot(fiber::is_streamline(x))
  n <- x@n_points
  # -- normalise `covs` to a list of per-point (k_i, 6) matrices ---------------
  if (is.array(covs) && length(dim(covs)) == 4L) {
    stopifnot(dim(covs)[1] == n, dim(covs)[3] == 3L, dim(covs)[4] == 3L)
    Kc <- dim(covs)[2]
    covs <- lapply(seq_len(n), function(i) {
      m <- matrix(0, Kc, 6L)
      for (k in seq_len(Kc)) m[k, ] <- .covs_mat_to_vec(covs[i, k, , ])
      m
    })
  } else if (is.list(covs)) {
    if (all(vapply(covs, function(C) is.matrix(C) || is.array(C), logical(1L)))) {
      # list of P per-point covariances: each is a (K_i, 3, 3) matrix/array
      stopifnot(length(covs) == n)
      covs <- lapply(covs, function(C) {
        C <- array(C, dim = c(nrow(C), 3L, 3L))
        t(apply(C, 1L, .covs_mat_to_vec))
      })
    } else {
      # list of P lists of K_i matrices (3, 3)
      stopifnot(length(covs) == n)
      covs <- lapply(covs, function(l) {
        if (length(l) == 0L) return(matrix(0, 0, 6L))
        t(vapply(l, function(C) .covs_mat_to_vec(array(C, c(3L, 3L))),
                 numeric(6L)))
      })
    }
  } else {
    .abort("`covs` must be an array (P, K, 3, 3) or a list of covariance matrices.")
  }
  k_c <- vapply(covs, nrow, integer(1L))
  # -- normalise `w` to a list of per-point weight vectors ----------------------
  if (is.matrix(w)) {
    stopifnot(nrow(w) == n)
    w <- lapply(seq_len(n), function(i) w[i, ])
  } else if (is.numeric(w) && is.null(dim(w))) {
    w <- rep(list(w), n)
  } else if (is.list(w)) {
    stopifnot(length(w) == n)
  } else {
    .abort("`w` must be a matrix (P, K) or a list of weight vectors.")
  }
  k <- pmax(k_c, vapply(w, length, integer(1L)))
  K <- max(k)
  # -- assemble the scalar-wise vectors ------------------------------------------
  # remove any previously stored GMM keys
  x@point_data[.gmm_keys(x)] <- NULL
  x@point_data$gmm_k <- as.numeric(k)
  W <- matrix(0, n, K)
  Cov <- array(0, c(n, K, 6L))
  for (i in seq_len(n)) {
    ki <- k[i]
    W[i, seq_len(ki)] <- w[[i]]
    if (k_c[i] > 0L) Cov[i, seq_len(k_c[i]), ] <- covs[[i]]
  }
  for (j in seq_len(K)) {
    x@point_data[[.gmm_w_name(j)]] <- W[, j]
  }
  for (j in seq_len(K)) {
    for (q in seq_along(.gmm_cov_lls)) {
      x@point_data[[.gmm_cov_name(.gmm_cov_lls[q], j)]] <- Cov[, j, q]
    }
  }
  invisible(x)
}

# Per-point GMM triple in ot.gmm form: the mean repeated k times (all
# components of the GMM at point i share the point location as their mean).
.point_gmm <- function(g, i) {
  k <- length(g$w[[i]])
  list(
    means = matrix(rep(g$means[i, ], each = k), nrow = k),
    covs = g$covs[[i]],
    w = g$w[[i]]
  )
}

# Re-round the per-point component counts after linear interpolation by
# `fiber::reparametrize()` and zero out weights / covariances past them.
.fix_gmm_k_after_reparam <- function(x) {
  pd <- x@point_data
  k <- round(pd$gmm_k)
  k <- pmax(k, 1L)
  K <- .gmm_width(x)
  n <- x@n_points
  for (i in seq_len(n)) {
    if (k[i] < K) {
      # zero every component past the rounded count: linear interpolation can
      # leave nonzero weights/covariances in all columns > k[i], not just
      # k[i] + 1 (e.g. a k=2 point between k=4 points)
      for (j in (k[i] + 1L):K) {
        pd[[.gmm_w_name(j)]][i] <- 0
        for (q in seq_along(.gmm_cov_lls)) {
          pd[[.gmm_cov_name(.gmm_cov_lls[q], j)]][i] <- 0
        }
      }
    }
  }
  pd$gmm_k <- as.numeric(k)
  x@point_data <- pd
  x
}
