# Conditional cli messaging.
#
# cli is a suggested (not imported) dependency: it is used to format errors,
# warnings and messages when installed, with base R equivalents used otherwise.
# Callers pass plain character vectors (already interpolated); with cli, a
# length>1 (or named) vector renders as a cli message with bullets/lines, and
# without cli it collapses to newline-separated text. Both paths therefore
# print the same text.

# Whether cli is installed (checked once per call; cheap).
.cli_ok <- function() requireNamespace("cli", quietly = TRUE)

# Collapse a cli-style message vector to a plain single string (base R path).
.msg_collapse <- function(message) {
  paste0(unname(message), collapse = "\n")
}

# Abort with an error: cli::cli_abort() when cli is installed, base stop()
# otherwise.
.abort <- function(message, call. = FALSE) {
  if (.cli_ok()) {
    cli::cli_abort(message, call. = call.)
  } else {
    stop(.msg_collapse(message), call. = call.)
  }
}

# Warn: cli::cli_warn() when cli is installed, base warning() otherwise.
.warn <- function(message, call. = FALSE) {
  if (.cli_ok()) {
    cli::cli_warn(message, call. = call.)
  } else {
    warning(.msg_collapse(message), call. = call.)
  }
}

# Inform: cli::cli_inform() when cli is installed, base message() otherwise.
.inform <- function(message) {
  if (.cli_ok()) {
    cli::cli_inform(message)
  } else {
    message(.msg_collapse(message))
  }
}
