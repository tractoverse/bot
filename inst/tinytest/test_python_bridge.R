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

# ---- R/python.R: .gmm_ot_loss_batched_py() matches per-point POT -------------

# The batched path replaces the per-point R->Python loop in .gmm_distance2;
# it must reproduce ot.gmm.gmm_ot_loss numerically (variable per-point
# component counts, so both zero-padding directions are exercised).
set.seed(2026)
.batched_ref_data <- function() {
  n <- 11L
  mk <- function() {
    k <- sample(1:4, n, replace = TRUE)
    means <- matrix(rnorm(3 * n, sd = 2), n, 3)
    covs <- lapply(seq_len(n), function(i) {
      out <- array(0, c(k[i], 3L, 3L))
      for (j in seq_len(k[i])) {
        A <- matrix(rnorm(9), 3, 3)
        out[j, , ] <- t(A) %*% A + 0.5 * diag(3)
      }
      out
    })
    w <- lapply(seq_len(n), function(i) {
      v <- runif(k[i]); v / sum(v)
    })
    list(k = k, means = means, covs = covs, w = w)
  }
  list(a = mk(), b = mk(), n = n)
}
.bat <- .batched_ref_data()
n <- .bat$n
kmax <- max(c(unlist(lapply(.bat$a$k, max)), unlist(lapply(.bat$b$k, max))))
# assemble zero-padded (n, K, 3) / (n, K, 3, 3) / (n, K) arrays, as
# .gmm_batch_arrays() does
.batchify <- function(g) {
  n <- length(g$w)
  K <- kmax
  m <- array(0, c(n, K, 3L))
  for (j in seq_len(K)) m[, j, ] <- g$means
  C <- array(0, c(n, K, 3L, 3L))
  W <- matrix(0, n, K)
  for (i in seq_len(n)) {
    k <- length(g$w[[i]])
    C[i, seq_len(k), , ] <- g$covs[[i]]
    W[i, seq_len(k)] <- g$w[[i]]
  }
  list(means = m, covs = C, w = W)
}
ba <- .batchify(.bat$a)
bb <- .batchify(.bat$b)
# per-point POT reference
.bat_ref <- numeric(n)
for (i in seq_len(n)) {
  g <- function(x, i) {
    k <- length(x$w[[i]])
    list(
      means = matrix(rep(x$means[i, ], each = k), nrow = k),
      covs = x$covs[[i]],
      w = x$w[[i]]
    )
  }
  pa <- g(.bat$a, i); pb <- g(.bat$b, i)
  .bat_ref[i] <- bot:::.gmm_ot_loss_py(pa$means, pa$covs, pa$w, pb$means, pb$covs, pb$w)
}
.bat_res <- bot:::.gmm_ot_loss_batched_py(ba$means, ba$covs, ba$w, bb$means, bb$covs, bb$w)
expect_true(is.numeric(.bat_res) && length(.bat_res) == n)
expect_equal(.bat_res, .bat_ref, tolerance = 1e-10)

# The missing-module error branch of .batched_gmm_ot_loss_py(). Traced
# in-process (a subprocess is invisible to covr): with the cache cleared and
# .python_module_path() mocked to a nonexistent path, the resolver must raise
# the reinstal hint. bot's namespace bindings are locked, so unlock/assign/
# restore around the call.
.mock_bot_path <- function(path, code) {
  ns <- asNamespace("bot")
  real <- get(".python_module_path", ns)
  unlockBinding(".python_module_path", ns)
  on.exit({
    assign(".python_module_path", real, envir = ns)
    lockBinding(".python_module_path", ns)
  }, add = TRUE)
  assign(".python_module_path", function() path, envir = ns)
  force(code)
}
.batched_handle <- get("batched_loss", envir = bot:::.gmm_cache)
assign("batched_loss", NULL, envir = bot:::.gmm_cache)
.mock_bot_path(file.path(tempdir(), "no-such-dir", "gmm_ot.py"), {
  err <- tryCatch(bot:::.batched_gmm_ot_loss_py(), error = identity)
  expect_true(grepl("gmm_ot.py is missing", conditionMessage(err), fixed = TRUE))
})
assign("batched_loss", .batched_handle, envir = bot:::.gmm_cache)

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
