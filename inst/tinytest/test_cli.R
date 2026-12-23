library(tinytest)
library(bot)

# ---- R/cli.R: message formatting wrappers -----------------------------------
#
# .abort()/.warn()/.inform() must emit the same text whether cli is installed
# or not. The cli path is exercised when cli is installed (the usual case);
# the base-R path is forced by mocking .cli_ok() to FALSE in bot's namespace.

# .msg_collapse() joins a message vector with newlines and drops names
expect_equal(bot:::.msg_collapse(c("a", "b")), "a\nb")
expect_equal(bot:::.msg_collapse(c(x = "a", y = "b")), "a\nb")

# .abort() with cli installed: raises an error carrying the message
err_cli <- tryCatch(bot:::.abort(c("line one", "line two")), error = identity)
expect_true(inherits(err_cli, "error"))
expect_true(grepl("line one", conditionMessage(err_cli), fixed = TRUE))
expect_true(grepl("line two", conditionMessage(err_cli), fixed = TRUE))

# .abort() base-R path: same text, no cli needed
.mock_cli_ok <- function(val, code) {
  ns <- asNamespace("bot")
  real <- get(".cli_ok", ns)
  unlockBinding(".cli_ok", ns)
  on.exit({
    assign(".cli_ok", real, envir = ns)
    lockBinding(".cli_ok", ns)
  }, add = TRUE)
  assign(".cli_ok", function() val, envir = ns)
  force(code)
}
.mock_cli_ok(FALSE, {
  err_base <- tryCatch(bot:::.abort(c("line one", "line two")), error = identity)
  expect_true(grepl("line one", conditionMessage(err_base), fixed = TRUE))
  expect_true(grepl("line two", conditionMessage(err_base), fixed = TRUE))
})

# .warn() both paths
warn_cli <- tryCatch(withCallingHandlers(
  bot:::.warn("a warning"),
  warning = function(w) {
    expect_true(grepl("a warning", conditionMessage(w), fixed = TRUE))
    invokeRestart("muffleWarning")
  }
), error = identity)
.mock_cli_ok(FALSE, {
  warn_base <- tryCatch(withCallingHandlers(
    bot:::.warn("a warning"),
    warning = function(w) {
      expect_true(grepl("a warning", conditionMessage(w), fixed = TRUE))
      invokeRestart("muffleWarning")
    }
  ), error = identity)
})

# .inform() both paths
inform_cli <- tryCatch(withCallingHandlers(
  bot:::.inform("an update"),
  message = function(m) {
    expect_true(grepl("an update", conditionMessage(m), fixed = TRUE))
    invokeRestart("muffleMessage")
  }
), error = identity)
.mock_cli_ok(FALSE, {
  inform_base <- tryCatch(withCallingHandlers(
    bot:::.inform("an update"),
    message = function(m) {
      expect_true(grepl("an update", conditionMessage(m), fixed = TRUE))
      invokeRestart("muffleMessage")
    }
  ), error = identity)
})
