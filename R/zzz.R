# Package load-time setup (reticulate packaging guidance; see
#   https://rstudio.github.io/reticulate/articles/package.html)
#
#   * the Python dependency is declared with py_require() so a suitable
#     environment can be set up or checked;
#   * the ot.gmm module is imported lazily on first use (see `.gmm_py()` in
#     R/python.R) and cached in the package namespace, so the package loads
#     and documents cleanly even when `ot` is missing or Python is already
#     initialized to an environment without it (e.g. the Positron console).
#
# py_require() must only run while Python is not yet initialized: once Python
# runs (Positron initializes it eagerly to its managed interpreter), the
# declaration triggers resilient resolving against that interpreter and can
# print a misleading "no versions of ot / unsatisfiable" dump, or raise.
.onLoad <- function(libname, pkgname) {
  S7::methods_register()
  if (!reticulate::py_available(initialize = FALSE)) {
    tryCatch(
      reticulate::py_require("ot"),
      error = function(e) NULL
    )
  }
}
