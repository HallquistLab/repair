#' @title Refer to a MLM random effect using `re()`
#'
#' @description `re()` should only be used inside a structural formula passed to
#' pass to [repair()] or [repair_data()]. Inspect available names with
#' [repair_effects()].
#'
#' @param term Random effect name, either a literal string (`re("day")`) or an
#'   unquoted name (`re(day)`). Names are read literally, without evaluating
#'   variables in the data or formula environment. Use backticks for
#'   nonsyntactic names, or keep the quoted form. Use `"(Intercept)"` or `"1"`
#'   for an intercept.
#' @param model Name of the model that contains the random effect May be omitted
#'   if unambiguous.
#' @param group Target grouping-factor name (i.e., the term after the `|` in the
#'   random effect specification). May be omitted if the random effect is
#'   unambiguous. Select one target group per model; other groups must
#'   have every fitted level contained within that target.
#'
#' @details `model` is optional whenever the random effect reference is unique;
#'   this includes a single MLM. One MLM can still contain several grouping
#'   factors with the same random effect name, requiring `group`. With several
#'   MLMs, use `model` to resolve shared names. `model` and `group` must be
#'   literal strings.
#'
#'   Expressions such as `re(get("day"))` are not evaluated. If
#'   a variable `term <- "day"` exists, `re(term)` refers to a random effect
#'   literally named `term`, not to `day`. Construct the formula explicitly when
#'   inserting programmatically chosen names.
#'
#' @return NULL; `re()` should only be used inside a structural formula passed
#' to [repair()] or [repair_data()].
#'
#' @examples
#' equation <- re("day", model = "growth") ~ practice
#' equation
#' concise <- re(day) ~ practice
#' concise
#' # Use this formula with models = list(growth = your_fitted_model).
#' @export
re <- function(term, model = NULL, group = NULL) {
  repair_error("`re()` should be used inside `repair()` or `repair_data()`.")
}

#' Deliberately parse a small grammar rather than evaluating arbitrary re()
#' calls.
#' @noRd
parse_structural_formula <- function(formula, catalog) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    repair_error("Supply one two-sided structural formula.")
  }
  effects <- list()
  observed <- character()
  # parse a single term in the formula
  parse_atom <- function(expr) {
    if (is.symbol(expr) && as.character(expr) != ".") {
      name <- as.character(expr)
      if (startsWith(name, ".repair_")) {
        repair_error("Names beginning with `.repair_` are reserved.")
      }
      observed <<- union(observed, name)
      return(expr)
    }
    if (!is.call(expr) || !identical(expr[[1L]], as.name("re"))) {
      repair_error(
        c("Use bare variable names and `re(term)` or",
          "`re(\"term\", model = \"name\", group = \"target\")`."),
        "Interactions, transformations, offsets, and `.` are not currently supported.",
        "Recompute transformations of observed variables in {.arg data}."
      )
    }
    matched <- tryCatch(match.call(definition = re, call = expr),
      error = function(e) {
        repair_error(
          "Use `re(term)` or `re(\"term\")`; `model` and `group` must be literal strings."
        )
      }
    )
    args <- list(term = matched$term)
    # re() doesn't require the random effect to be quoted; unquoted terms
    # are converted to character strings (not evaluated).
    if (is.symbol(args$term) && as.character(args$term) != ".")
      args$term <- as.character(args$term)
    if (!is.null(matched$model)) args$model <- matched$model
    if (!is.null(matched$group)) args$group <- matched$group
    if (!all(vapply(args, function(x) {
      is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    }, logical(1)))) {
      repair_error(
        "Use a bare random effect name or literal string in `re()`.",
        "`model` and `group` must be literal strings."
      )
    }
    term <- args$term
    if (term %in% c("1", "Intercept")) term <- "(Intercept)"
    # match the term against the catalog to find the correct model and group
    candidates <- catalog[catalog$term == term, , drop = FALSE]
    if (!is.null(args$model)) {
      candidates <- candidates[candidates$model == args$model, , drop = FALSE]
    }
    if (!is.null(args$group)) {
      candidates <- candidates[candidates$group == args$group, , drop = FALSE]
    }
    if (nrow(candidates) != 1L) {
      if (!nrow(candidates))
        repair_error(
          c("Random-effect reference is unknown or ambiguous:",
            "no match for {.val {term}} with the supplied qualifiers."),
          c("Use `repair_effects(models)` to inspect random effect names,",
            "model and group names.")
        )
      qualifiers <- c(if (length(unique(candidates$model)) > 1L) "model",
        if (any(table(candidates$model) > 1L)) "group")
      matches <- unique(
        paste(candidates$model, candidates$group, candidates$term, sep = " / ")
      )
      repair_error(
        c("Random-effect reference is unknown or ambiguous:",
          "{.val {term}} matches {.val {matches}}."),
        c("Specify {.arg {qualifiers}} using literal strings;",
          "inspect `repair_effects(models)`.")
      )
    }
    entry <- candidates[1L, , drop = FALSE]
    key <- paste(entry$model, entry$group, entry$term, sep = "\r")
    existing <- which(
      vapply(effects, function(x) identical(x$key, key), logical(1))
    )
    if (length(existing)) return(as.name(effects[[existing]]$column))
    column <- paste0(".repair_re", length(effects) + 1L)
    label_call <- call("re", entry$term, model = entry$model)
    if (length(unique(catalog$group[catalog$model == entry$model])) > 1L) {
      label_call$group <- entry$group
    }
    label <- paste(deparse(label_call), collapse = "")
    effects[[length(effects) + 1L]] <<- list(
      key = key, column = column, label = label,
      model = entry$model, group = entry$group, term = entry$term
    )
    as.name(column)
  }
  # separate the right-hand side of the formula into individual terms and parse
  parse_rhs <- function(expr) {
    if (is.call(expr) && identical(expr[[1L]], as.name("+")) &&
          length(expr) == 3L) {
      return(call("+", parse_rhs(expr[[2L]]), parse_rhs(expr[[3L]])))
    }
    if (is.numeric(expr) && identical(as.numeric(expr), 1)) return(1)
    parse_atom(expr)
  }
  lhs <- parse_atom(formula[[2L]])
  rhs <- parse_rhs(formula[[3L]])
  parsed <- stats::as.formula(call("~", lhs, rhs), env = baseenv())
  tt <- stats::terms(parsed)
  if (!length(attr(tt, "term.labels"))) {
    repair_error("At least one structural predictor is required.")
  }
  if (as.character(lhs) %in% all.vars(rhs)) {
    repair_error("The outcome cannot also be a predictor.")
  }
  if (!length(effects)) {
    repair_error(
      "The structural formula must contain at least one `re()` reference."
    )
  }
  used_models <- unique(vapply(effects, `[[`, character(1), "model"))
  for (name in used_models) {
    selected <- effects[
      vapply(effects, function(e) e$model == name, logical(1))
    ]
    if (length(unique(vapply(selected, `[[`, character(1), "group"))) != 1L) {
      repair_error(c(
        "All selected random effects from model {.val {name}}",
        "must use one target grouping factor."
      ))
    }
  }
  class_structural_formula(
    formula = parsed,
    original = formula,
    effects = effects,
    observed = observed,
    model = used_models,
    outcome = as.character(lhs)
  )
}
