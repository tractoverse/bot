# Coverage for the unexported reticulate bridge (R/python.R) and the package
# load-time hook (R/zzz.R). These run only when the Python ot module is
# available; the pure-R storage/mean/distance behaviour is covered in the
# other files.

library(tinytest)
library(bot)
if (!reticulate::py_module_available("ot.gmm")) {
  exit_file("Python ot.gmm module not available")
}
# helper: run `code` with mocked reticulate::py_available / py_require, then
# restore the real bindings. (tinytest has no mock helper; reticulates's
# namespace bindings are locked, so we unlock/assign/restore manually.)
.mock_py <- function(py_available_val, py_require_fn, code) {
  ns <- asNamespace("reticulate")
  real_pa <- get("py_available", ns)
  real_pr <- get("py_require", ns)
  unlockBinding("py_available", ns)
  unlockBinding("py_require", ns)
  on.exit({
    assign("py_available", real_pa, envir = ns)
    assign("py_require", real_pr, envir = ns)
    lockBinding("py_available", ns)
    lockBinding("py_require", ns)
  }, add = TRUE)
  assign("py_available", function(initialize = FALSE) py_available_val, envir = ns)
  assign("py_require", py_require_fn, envir = ns)
  force(code)
}

# ---- R/zzz.R: methods_register() makes S7 dispatch work ---------------------

# `dist` is bot's own S7 generic; dispatching on a streamline would fail with
# "no applicable method" if .onLoad()'s S7::methods_register() had not run.
# (Different point counts is fine: dispatch is what we are testing.)
sl_d <- fiber::streamline(cbind(X = 1:3, Y = 1:3, Z = 1:3))
expect_equal(bot::dist(sl_d), 0)

# ---- R/python.R: .gmm_py() caches and reuses the module --------------------

# first call imports and populates the cache
m1 <- bot:::.gmm_py()
expect_true(!is.null(m1))
expect_true(!is.null(bot:::.gmm_cache$ot_gmm))
# second call returns the same cached handle
m2 <- bot:::.gmm_py()
expect_identical(m1, m2)

# the error branch: when the module is unavailable, .gmm_py() raises bot's
# informative error (not a bare ModuleNotFoundError). Exercised in a clean
# subprocess against a Python interpreter without `ot`, because mutating
# reticulate's locked namespace in-process is fragile. Skipped on platforms
# without a guaranteed system python3 (e.g. Windows).
if (.Platform$OS.type == "unix" && nzchar(Sys.which("python3"))) {
  script <- tempfile(fileext = ".R")
  writeLines(c(
    "library(bot)",
    "res <- tryCatch(bot:::.gmm_py(), error = identity)",
    "if (inherits(res, 'error')) {",
    "  cat('HIT\\n')",
    "  cat(conditionMessage(res), '\\n')",
    "} else cat('MISS\\n')"
  ), script)
  out <- suppressWarnings(system2(
    "Rscript", c("--vanilla", shQuote(script)),
    stdout = TRUE, stderr = TRUE,
    env = c("RETICULATE_PYTHON=/usr/bin/python3")
  ))
  unlink(script)
  # the subprocess must have hit the informative error mentioning the module
  expect_true(any(grepl("^HIT$", out)))
  expect_true(any(grepl("ot", out, fixed = TRUE)))
}

# The error branch, traced in-process for coverage (a subprocess is invisible
# to covr): with the cache cleared and py_module_available() mocked to FALSE,
# .gmm_py() must raise the informative error, and the "Active Python" suffix
# must use the configured interpreter when one is initialized and "(none)"
# otherwise.
.mock_py_module <- function(py_module_available_val, py_available_val, code) {
  ns <- asNamespace("reticulate")
  rpma <- get("py_module_available", ns)
  rpa <- get("py_available", ns)
  unlockBinding("py_module_available", ns)
  unlockBinding("py_available", ns)
  on.exit({
    assign("py_module_available", rpma, envir = ns)
    assign("py_available", rpa, envir = ns)
    lockBinding("py_module_available", ns)
    lockBinding("py_available", ns)
  }, add = TRUE)
  assign("py_module_available", function(module) py_module_available_val, envir = ns)
  assign("py_available", function(initialize = FALSE) py_available_val, envir = ns)
  force(code)
}
.gmm_cache_handle <- get("ot_gmm", envir = bot:::.gmm_cache)
assign("ot_gmm", NULL, envir = bot:::.gmm_cache)
.mock_py_module(FALSE, TRUE, {
  err <- tryCatch(bot:::.gmm_py(), error = identity)
  expect_true(grepl("requires the Python 'ot' module", conditionMessage(err), fixed = TRUE))
  expect_true(grepl("Active Python:", conditionMessage(err), fixed = TRUE))
})
assign("ot_gmm", NULL, envir = bot:::.gmm_cache)
.mock_py_module(FALSE, FALSE, {
  err <- tryCatch(bot:::.gmm_py(), error = identity)
  expect_true(grepl("(none)", conditionMessage(err), fixed = TRUE))
})
assign("ot_gmm", .gmm_cache_handle, envir = bot:::.gmm_cache)

# ---- R/python.R: .as_py() passes numpy arrays through -----------------------

np <- reticulate::import("numpy", convert = FALSE)
arr <- np$array(c(1, 2, 3), dtype = "float64")
expect_identical(bot:::.as_py(arr), arr)   # early-return for numpy.ndarray
out <- bot:::.as_py(1:3)
expect_true(inherits(out, "numpy.ndarray"))

# ---- R/python.R: .gmm_ot_loss_py() returns a scalar -------------------------

m <- matrix(c(0, 0, 0), nrow = 1)
C <- array(diag(1, 3), dim = c(1, 3, 3))
w <- 1
d <- bot:::.gmm_ot_loss_py(m, C, w, m, C, w)
expect_true(is.numeric(d) && length(d) == 1 && is.finite(d))
expect_true(d < 1e-8)

# ---- R/python.R: .py_gmm_barycenter() explicit w_bar and 3-list return ------

# two 1-component GMMs at the same (zero) location, covariances I and 2I
mk <- matrix(c(0, 0, 0), nrow = 1)
Ck1 <- array(diag(1, 3), dim = c(1, 3, 3))
Ck2 <- array(diag(2, 3), dim = c(1, 3, 3))
res <- bot:::.py_gmm_barycenter(
  list(mk, mk), list(Ck1, Ck2), list(1, 1), c(0.5, 0.5),
  w_bar = NULL
)
expect_true(is.list(res))
expect_equal(dim(res$means), c(1L, 3L))
expect_equal(dim(res$covs), c(1L, 3L, 3L))

# explicit w_bar (POT 0.9.7 returns a 3-list with means, covs, weights)
res3 <- bot:::.py_gmm_barycenter(
  list(mk, mk), list(Ck1, Ck2), list(1, 1), c(0.5, 0.5),
  w_bar = c(1)
)
expect_true(is.list(res3))
expect_equal(dim(res3$means), c(1L, 3L))

# POT versions that return a 3-element list (means, covs, weights): the
# wrapper must drop the weights element. Simulated with a fake module so the
# branch runs regardless of the installed POT's return arity.
real_handle <- get("ot_gmm", envir = bot:::.gmm_cache)
fake_handle <- list(gmm_barycenter_fixed_point = function(
    means_list, covs_list, w_list, means_init, covs_init, weights,
    w_bar = NULL, iterations = 100L) {
  list(matrix(0, 1, 3), array(0, c(1, 3, 3)), c(1))
})
res_fake <- tryCatch({
  assign("ot_gmm", fake_handle, envir = bot:::.gmm_cache)
  bot:::.py_gmm_barycenter(
    list(mk, mk), list(Ck1, Ck2), list(1, 1), c(0.5, 0.5),
    w_bar = c(1)
  )
}, finally = {
  assign("ot_gmm", real_handle, envir = bot:::.gmm_cache)
})
expect_true(is.list(res_fake))
expect_equal(dim(res_fake$means), c(1L, 3L))
expect_equal(dim(res_fake$covs), c(1L, 3L, 3L))
expect_identical(get("ot_gmm", envir = bot:::.gmm_cache), real_handle)

# ---- R/zzz.R: .onLoad() branches --------------------------------------------

# .onLoad() must run S7::methods_register() and only declare the Python
# dependency through py_require() while Python is not yet initialized. Both
# branches are exercised with mocked reticulate bindings (restored after).
called <- NULL
.mock_py(FALSE, function(...) { called <<- c(called, "require"); invisible() }, {
  bot:::.onLoad(NULL, "bot")
  expect_identical(called, "require")
})
called2 <- NULL
.mock_py(TRUE, function(...) { called2 <<- c(called2, "require"); invisible() }, {
  bot:::.onLoad(NULL, "bot")
  expect_null(called2)
})
