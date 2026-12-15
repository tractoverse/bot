# Deprecated placeholder entry point.
#
# bot historically exported `optimal_transport()` as a scaffold stub so that
# the tractoverse meta-package could reference a real exported symbol from bot
# (its `ignore_unused_imports()` in R/tractoverse-package.R resolves
# `bot::optimal_transport`), which keeps bot declared in `Imports:` without
# R CMD check flagging it as an unused import. The real bundle optimal
# transport API is now [gmm_distance()] / [gmm_barycenter()]; this function is
# kept as a thin deprecated wrapper and will be removed once the meta-package
# switches its guard symbol.

#' Optimal transport between bundles (deprecated)
#'
#' @description
#' Deprecated placeholder kept for backward compatibility with the tractoverse
#' meta-package. The bundle optimal transport API is now implemented: use
#' [gmm_distance()] for the GMM-OT distance between two streamlines or bundles,
#' and [mean()] (the `mean,fiber::bundle-method`, see
#' `?mean.fiber..bundle-method` in the rendered manual) for the mean per-point
#' GMMs of a bundle. The methods are documented on their own pages:
#' [gmm_distance()], [dist()], [mean()], [gmm_view()], [gmm_set()].
#'
#' @param x A `fiber::streamline` or `fiber::bundle` with per-point GMMs.
#' @param y A `fiber::streamline` or `fiber::bundle` with per-point GMMs.
#' @param ... Further arguments passed to [gmm_distance()].
#'
#' @return If `y` is missing, the mean streamline of `x` (see
#'   [mean-fiber-bundle-method][mean()]); otherwise the GMM-OT distance between
#'   `x` and `y`.
#'
#' @export
optimal_transport <- function(x, y = NULL, ...) {
  .Deprecated("gmm_distance")
  if (missing(y) || is.null(y)) {
    if (!fiber::is_bundle(x)) {
      stop("`x` must be a bundle when `y` is missing; use gmm_distance(x, y) ",
           "for the distance between two streamlines.")
    }
    mean(x)
  } else {
    gmm_distance(x, y, ...)
  }
}
