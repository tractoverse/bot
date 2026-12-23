# Bridge to the Python Optimal Transport (POT) library's Gaussian mixture
# module (`ot.gmm`). Follows the reticulate packaging guidance
# (https://rstudio.github.io/reticulate/articles/package.html):
#
#   * the Python dependency is declared with `reticulate::py_require()` in
#     `.onLoad()` — note the *distribution* name "POT" (PyPI), not the module
#     name "ot"; reticulate resolves `py_require()` with uv;
#   * the module is imported *lazily on first use* and cached in the package
#     namespace (`ot_gmm`). This keeps the package loadable and documentable
#     even when `ot` is missing or Python is already initialized to an
#     environment without it; the delay-load import of the vignette only
#     defers when Python is not yet initialized, and would otherwise fail at
#     load time with a raw ModuleNotFoundError.

# Cache for the lazily-resolved Python handles, stored in an environment (not
# a plain namespace variable) so that it stays assignable even from code
# running in a locked namespace, e.g. on a mizu worker: `x <<- ...` on a
# namespace binding errors with "cannot change value of locked binding".
.gmm_cache <- new.env(parent = emptyenv())

# Path of the bundled Python module implementing batched GMM-OT losses
# (inst/python/gmm_ot.py, at runtime <libpath>/python/gmm_ot.py).
.python_module_path <- function() {
  system.file("python", "gmm_ot.py", package = "bot")
}

# Resolve the ot.gmm module, importing it on first use. Raises an informative
# error (not a bare ModuleNotFoundError) when the required Python module is
# not available.
.gmm_py <- function() {
  if (is.null(.gmm_cache$ot_gmm)) {
    if (!reticulate::py_module_available("ot.gmm")) {
      py <- if (reticulate::py_available()) {
        reticulate::py_config()$python
      } else {
        "(none)"
      }
      .abort(c(
        "bot requires the Python 'ot' module (POT) with the gmm submodule.",
        "Install it in the active Python environment, e.g.",
        "  reticulate::py_install(\"ot\", envname = <your environment>)",
        "or set RETICULATE_PYTHON to an environment that has POT installed.",
        paste0("Active Python: ", py)
      ))
    }
    .gmm_cache$ot_gmm <- reticulate::import("ot.gmm", convert = TRUE)
  }
  .gmm_cache$ot_gmm
}

# Resolve (and cache) the bundled `batched_gmm_ot_loss` Python function,
# sourcing inst/python/gmm_ot.py on first use. Returns a Python function
# handle; import_main() keeps it independent of the source path across runs.
.batched_gmm_ot_loss_py <- function() {
  if (is.null(.gmm_cache$batched_loss)) {
    .load_python_module()
    .gmm_cache$batched_loss <- reticulate::import_main(convert = FALSE)$batched_gmm_ot_loss
  }
  .gmm_cache$batched_loss
}

# Resolve (and cache) the bundled `batched_gmm_barycenter` Python function.
.batched_gmm_barycenter_py <- function() {
  if (is.null(.gmm_cache$batched_barycenter)) {
    .load_python_module()
    .gmm_cache$batched_barycenter <- reticulate::import_main(convert = FALSE)$batched_gmm_barycenter
  }
  .gmm_cache$batched_barycenter
}

# Source inst/python/gmm_ot.py into the main Python module (shared by the two
# batched bridges). Validates the ot.gmm dependency first so that a missing
# POT yields the informative bot error instead of a raw ModuleNotFoundError
# from `from ot.lp import emd2`.
.load_python_module <- function() {
  .gmm_py()
  path <- .python_module_path()
  if (!nzchar(path) || !file.exists(path)) {
    .abort(c(
      "bot's bundled Python module inst/python/gmm_ot.py is missing.",
      "Reinstall the package (the module is installed under <libpath>/python/)."
    ))
  }
  reticulate::py_run_file(path)
  invisible(NULL)
}

# Convert an R vector/matrix/array to a writable numpy float64 array (POT's
# backend requires all inputs to be numpy arrays of a common type; bare R
# vectors would arrive as Python lists). `np_array` alone may produce read-only
# arrays; POT's barycenter mutates its init arrays in place, so we force a
# writable copy via numpy's `copy()`.
.as_py <- function(x) {
  if (inherits(x, "numpy.ndarray")) return(x)
  np <- reticulate::import("numpy", convert = FALSE)
  np$copy(reticulate::np_array(x, dtype = "float64"))
}

# Squared GMM-OT distance between two per-point GMMs (single points).
# ot.gmm signature: gmm_ot_loss(m_s, m_t, C_s, C_t, w_s, w_t).
# m_s, m_t are (k, 3) matrices; C_s, C_t are (k, 3, 3); w_s, w_t are (k,).
.gmm_ot_loss_py <- function(m_s, C_s, w_s, m_t, C_t, w_t) {
  as.numeric(.gmm_py()$gmm_ot_loss(
    .as_py(m_s), .as_py(m_t), .as_py(C_s), .as_py(C_t),
    .as_py(w_s), .as_py(w_t)
  ))
}

# Batch bridge: squared GMM-OT losses for P point pairs in ONE Python call.
# m_s, m_t are (P, K, 3) arrays; C_s, C_t (P, K, 3, 3); w_s, w_t (P, K).
# Points with fewer than K components are zero-padded (the bundled module
# treats zero-weight components as contributing nothing). Returns a length-P
# numeric vector. Inside Python, the per-point OT solves call POT's
# low-level emd_c() (with public emd2() as fallback) — see inst/python/
# gmm_ot.py for the reasoning (GIL-serialized wrapper overhead removed).
.gmm_ot_loss_batched_py <- function(m_s, C_s, w_s, m_t, C_t, w_t) {
  # validate first: gives the informative bot error when POT is missing,
  # before py_run_file() trips on `from ot.lp import emd2` with a raw
  # ModuleNotFoundError
  .gmm_py()
  fn <- .batched_gmm_ot_loss_py()
  as.numeric(fn(
    .as_py(m_s), .as_py(m_t), .as_py(C_s), .as_py(C_t),
    .as_py(w_s), .as_py(w_t)
  ))
}

# Batch bridge: GMM-OT barycenters for P points in ONE Python call.
# m_s, C_s, w_s are the (S, P, K, 3) / (S, P, K, 3, 3) / (S, P, K) arrays of
# the bundle's streamlines (S of them); m_init, C_init, w_bar are the (P, K, 3)
# / (P, K, 3, 3) / (P, K) initialisation (reference GMM), weights the length-S
# barycenter coefficients. Returns list(means = (P, K, 3), covs = (P, K, 3, 3)).
# See inst/python/gmm_ot.py (batched_gmm_barycenter) for the algorithm.
.gmm_barycenter_batched_py <- function(m_s, C_s, w_s, m_init, C_init, w_bar,
                                       weights, iterations = 100L) {
  .gmm_py()
  fn <- .batched_gmm_barycenter_py()
  # convert = FALSE (import_main) keeps the result an opaque Python tuple, on
  # which res[[1]]/res[[2]] would index Python-style (x[1]/x[2]) and raise
  # "tuple index out of range"; convert it to an R list first.
  res <- reticulate::py_to_r(fn(
    .as_py(m_s), .as_py(C_s), .as_py(w_s),
    .as_py(m_init), .as_py(C_init), .as_py(w_bar),
    .as_py(weights), iterations = as.integer(iterations)
  ))
  list(
    means = array(as.numeric(res[[1]]), dim = dim(res[[1]])),
    covs = array(as.numeric(res[[2]]), dim = dim(res[[2]]))
  )
}

# Compute the GMM-OT barycenter of a list of per-point GMMs, all centred at a
# common (zero) mean, with POT's fixed-point solver. Returns a list with the
# barycentric means (n, d) and covariances (n, d, d).
.py_gmm_barycenter <- function(means_list, covs_list, w_list, weights,
                               w_bar = NULL, iterations = 100L) {
  # unname() is essential: named R lists become Python dicts on conversion,
  # which breaks POT's list indexing (means_list[0] -> KeyError). Streamline
  # names, carried through lapply, trigger this.
  means_list <- unname(lapply(means_list, .as_py))
  covs_list <- unname(lapply(covs_list, .as_py))
  w_list <- unname(lapply(w_list, .as_py))
  weights <- .as_py(weights)
  # POT's fixed-point solver mutates its init arrays in place, so passing the
  # first input GMM directly as init would overwrite that input (and, through
  # R's shared list elements, the caller's data). Initialise from copies.
  np <- reticulate::import("numpy", convert = FALSE)
  means_init <- np$copy(means_list[[1L]])
  covs_init <- np$copy(covs_list[[1L]])
  res <- .gmm_py()$gmm_barycenter_fixed_point(
    means_list, covs_list, w_list,
    means_init, covs_init, weights,
    w_bar = if (is.null(w_bar)) NULL else .as_py(w_bar),
    iterations = as.integer(iterations)
  )
  if (is.list(res) && length(res) == 3L && !is.null(res[[3]])) {
    res <- res[1:2]
  }
  n <- nrow(means_init)
  d <- ncol(means_init)
  list(
    means = matrix(as.numeric(res[[1]]), nrow = n, ncol = d),
    covs = array(as.numeric(res[[2]]), dim = c(n, d, d))
  )
}
