#' Set caller context at the beginning of a function
#' @noRd
set_caller_context <- function() {
  rlang::local_error_call(rlang::caller_env())
}

#' Centralized warning function for the repair package
#' Each element of `...` prints on a new line. If an element is a vector
#' (`c()`), its elements are concatenated with spaces. This is helpful to keep
#' messages from going over the line width.
#' @noRd
repair_warn <- function(..., .class = "repair_warning",
                        .call, .envir = rlang::caller_env()) {
  if (.class != "repair_warning") {
    .class <- c("repair_warning", .class)
  }

  dots <- list(...)
  msg <- if (length(dots)) {
    unname(vapply(dots, paste, collapse = " ", character(1)))
  } else {
    ""
  }

  if (missing(.call)) {
    cli::cli_warn(msg, class = .class, .envir = .envir)
  } else {
    cli::cli_warn(msg, class = .class, call = .call, .envir = .envir)
  }
}

#' Centralized error function for the repair package
#' Each element of `...` prints on a new line. If an element is a vector
#' (`c()`), its elements are concatenated with spaces. This is helpful to keep
#' messages from going over the line width.
#' @noRd
repair_error <- function(..., .class = "repair_error",
                         .call, .envir = rlang::caller_env()) {
  if (.class != "repair_error") {
    .class <- c("repair_error", .class)
  }

  dots <- list(...)
  msg <- if (length(dots)) {
    unname(vapply(dots, paste, collapse = " ", character(1)))
  } else {
    ""
  }

  if (missing(.call)) {
    cli::cli_abort(msg, class = .class, .envir = .envir)
  } else {
    cli::cli_abort(msg, class = .class, call = .call, .envir = .envir)
  }
}

#' Centralized message function for the repair package
#' Each element of `...` prints on a new line. If an element is a vector
#' (`c()`), its elements are concatenated with spaces. This is helpful to keep
#' messages from going over the line width.
#' @noRd
repair_message <- function(..., .class = "repair_message",
                           .call, .envir = rlang::caller_env()) {
  if (.class != "repair_message") {
    .class <- c("repair_message", .class)
  }

  dots <- list(...)
  msg <- if (length(dots)) {
    unname(vapply(dots, paste, collapse = " ", character(1)))
  } else {
    ""
  }

  if (missing(.call)) {
    cli::cli_inform(msg, class = .class, .envir = .envir)
  } else {
    cli::cli_inform(msg, class = .class, call = .call, .envir = .envir)
  }
}

#' Output header for the repair package
#' @noRd
repair_output_header <- function(title) {
  version <- as.character(utils::packageVersion("repair"))
  cat("repair v", version, sprintf(" %s\n", title), sep = "")
}

#' Fall back to value if first one is NULL
#' @noRd
`%||%` <- function(value, fallback) if (is.null(value)) fallback else value
