#' @title Specify a first-step multilevel model for REPAIR
#'
#' @description Provides a wrapper for specifying a first-step multilevel model
#' to pass to \code{\link{repair}} \textit{without} fitting the model first. The
#' model is fit once the REPAIR model runs using the specified `data`. The
#' default backend is `lmer` from the `lme4` package. The wrapper can be used
#' directly in the `models` argument of \code{\link{repair}}.
#'
#' @param formula A two-sided formula. For `engine = "lmer"` (default), include
#'   random effects using lme4 syntax. For `engine = "lme"`, this is the
#'   fixed-effects formula; supply `random` separately in `...`.
#' @param data A nonempty repeated-observation data frame. This is separate from
#'   the one-row-per-unit structural `data` supplied to [repair()].
#' @param engine MLM fitting backend: `"lmer"` (default) or `"lme"`.
#' @param ... Fully named arguments to the selected backend, such as
#'   `REML`, `method`, `random`, `control`, `contrasts`, `weights`, `offset`,
#'   `correlation`, `subset`, or `na.action`, as supported by that fitter.
#'   For lmer, `weights`, `offset`, and `subset` use native data expressions;
#'   for lme, `subset` does. Other arguments are evaluated at construction.
#'
#' @details Fitting uses [lme4::lmer()] or [nlme::lme()] with native defaults,
#'   controls, warnings and errors; no optimizer retries or model selection are
#'   added. Formula and data are retained in the specification. For lme,
#'   `random` is required and `keep.data = FALSE` is rejected because prediction
#'   extraction needs the data. The optional nlme package is required for that
#'   engine. Existing Gaussian-model, grouping, residual-structure,
#'   structural-scope and cross-model covariance restrictions still apply. This
#'   helper changes neither the structural estimator nor its inference.
#'
#' @return An unfitted `class_repair_mlm_spec` S7 object, accepted wherever
#'   REPAIR accepts first-step MLMs. Its print method displays the formula,
#'   engine, observation count and supplied argument names without fitting.
#'
#' @examples
#' data(repair_example)
#' growth <- repair_mlm(score ~ day + (day | person),
#'   repair_example$repeated,
#'   REML = TRUE
#' )
#' fit <- repair(
#'   re("day", "growth") ~ practice, list(growth = growth),
#'   repair_example$people, "person"
#' )
#' repair_coefficients(fit)
#' if (requireNamespace("nlme", quietly = TRUE)) {
#'   growth_lme <- repair_mlm(score ~ day, repair_example$repeated,
#'     engine = "lme", random = ~ day | person
#'   )
#'   repair_effects(list(growth = growth_lme))
#' }
#' @export
repair_mlm <- function(formula, data, engine = c("lmer", "lme"), ...) {
  engine <- match.arg(engine)
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    repair_error("`formula` must be a two-sided MLM formula.")
  }
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
    anyNA(names(data)) || any(!nzchar(names(data)))) {
    repair_error(
      "MLM `data` must be a nonempty data frame with unique column names."
    )
  }
  expressions <- as.list(substitute(list(...)))[-1L]
  if (length(expressions) && (is.null(names(expressions)) ||
    anyNA(names(expressions)) || any(!nzchar(names(expressions))) ||
    anyDuplicated(names(expressions)))) {
    repair_error(
      "All native fitting arguments in `...` must be uniquely and fully named."
    )
  }
  if (engine == "lme") repair_check_pkg("nlme")
  fitter <- if (engine == "lmer") lme4::lmer else nlme::lme
  allowed <- setdiff(
    names(formals(fitter)),
    c("formula", "fixed", "data", "...")
  )
  unknown <- setdiff(names(expressions), allowed)
  if (length(unknown)) {
    repair_error(
      "Unsupported {.val {engine}} fitting argument(s): {.val {unknown}}.",
      "Use full native argument names."
    )
  }
  nse <- intersect(
    names(expressions),
    if (engine == "lmer") c("weights", "offset", "subset") else "subset"
  )
  caller <- parent.frame()
  arguments <- lapply(
    expressions[setdiff(names(expressions), nse)], eval,
    envir = caller
  )
  if (engine == "lmer" && "devFunOnly" %in% names(arguments) &&
    !identical(arguments$devFunOnly, FALSE)) {
    repair_error(
      "The lmer engine requires `devFunOnly = FALSE` to return a fitted MLM."
    )
  }
  if (engine == "lme") {
    if (is.null(arguments$random)) {
      repair_error(
        "Supply an explicit `random` argument for `engine = \"lme\"."
      )
    }
    if ("keep.data" %in% names(arguments) && !isTRUE(arguments$keep.data)) {
      repair_error("The lme engine requires `keep.data = TRUE`.")
    }
    arguments$keep.data <- TRUE
  }
  class_repair_mlm_spec(
    formula = formula,
    data = data,
    engine = engine,
    arguments = arguments,
    expressions = expressions[nse]
  )
}

#' Check if an object is a `class_repair_mlm_spec` instance
#' @noRd
repair_is_mlm_spec <- function(x) {
  S7::S7_inherits(x, class_repair_mlm_spec)
}


S7::method(print, class_repair_mlm_spec) <- function(x, ...) {
  repair_output_header(sprintf("First-step MLM Specification (%s)", x@engine))
  print(x@formula)
  cat("Observations:", nrow(x@data), "\n")
  arguments <- c(names(x@arguments), names(x@expressions))
  if (length(arguments)) {
    cat("Native arguments:", paste(arguments, collapse = ", "), "\n")
  }
  invisible(x)
}

#' Fit an MLM specified by a `class_repair_mlm_spec` object
#' @noRd
repair_fit_mlm_spec <- function(spec, name) {
  engine <- spec@engine
  if (engine == "lme") repair_check_pkg("nlme")

  # Create a new environment for the MLM fitting process
  env <- new.env(parent = environment(spec@formula))
  env$.repair_mlm_data <- spec@data
  formula <- spec@formula
  environment(formula) <- env
  env$.repair_mlm_formula <- formula

  # Prepare the arguments for the MLM fitting call
  arguments <- list(.repair_mlm_formula = as.name(".repair_mlm_formula"))
  names(arguments) <- if (engine == "lmer") "formula" else "fixed"
  arguments$data <- as.name(".repair_mlm_data")
  for (argument in names(spec@arguments)) {
    key <- paste0(".repair_mlm_arg_", argument)
    assign(key, spec@arguments[[argument]], envir = env)
    arguments[[argument]] <- as.name(key)
  }
  arguments <- c(arguments, spec@expressions)

  # Construct the call to the MLM fitting function
  fn <- if (engine == "lmer") quote(lme4::lmer) else quote(nlme::lme)
  call <- as.call(c(list(fn), arguments))
  model <- tryCatch(
    eval(call, env),
    error = function(e) {
      repair_error(
        "Fitting MLM {.val {name}} with {.val {engine}} failed:",
        "{conditionMessage(e)}"
      )
    }
  )
  # Resolve helper-local symbols in the stored native call. Data expressions
  # remain expressions so replay can evaluate them on replacement observations.
  recorded <- stats::getCall(model)
  recorded[[1L]] <- fn
  recorded[[if (engine == "lmer") "formula" else "fixed"]] <- formula
  for (argument in names(spec@arguments)) {
    recorded[argument] <- spec@arguments[argument]
  }
  if (engine == "lmer") {
    model@call <- recorded
  } else {
    model$call <- recorded
  }
  model
}


#' Normalize already fitted models and fit any MLM specifications if present
#' @noRd
normalize_repair_models <- function(models) {
  if (inherits(models, "brmsfit") || inherits(models, "stanreg")) {
    repair_error(
      "Bayesian fits require explicit opt-in with `repair_bayes_plugin()`;",
      "see its supported scope and inference limits."
    )
  }
  if (inherits(models, "lmerMod") || inherits(models, "lme") ||
    repair_is_mlm_spec(models) || repair_is_bayes_plugin(models)) {
    models <- list(mlm = models)
  }
  if (!is.list(models) || !length(models) || is.null(names(models)) ||
    anyNA(names(models)) || any(!nzchar(names(models))) ||
    anyDuplicated(names(models))) {
    repair_error(
      "`models` must be a fitted lmer/lme model,",
      "a `repair_mlm()` specification, a `repair_bayes_plugin()` snapshot,",
      "or a uniquely named list of these."
    )
  }
  is_supported <- vapply(
    models, function(x) {
      inherits(x, "lmerMod") ||
        (inherits(x, "lme") && !inherits(x, "nlme")) ||
        repair_is_mlm_spec(x) ||
        repair_is_bayes_plugin(x)
    },
    logical(1)
  )
  if (!all(is_supported)) {
    repair_error(
      "Supply Gaussian `lme4::lmer()` or linear `nlme::lme()` models,",
      "or explicitly opt in with `repair_bayes_plugin()` for supported",
      "Bayesian fits."
    )
  }
  # Fit any MLM specifications (these haven't been fit yet)
  for (name in names(models)) {
    if (!repair_is_mlm_spec(models[[name]])) next
    models[[name]] <- repair_fit_mlm_spec(models[[name]], name)
  }
  models
}

#' @title Inspect available random effects
#'
#' @description Parse one or more fitted models into a table containing
#' random effect grouping variables, their corresponding terms, and the
#' number of levels for each group.
#'
#' @param models A fitted Gaussian `lme4::lmer()` or linear `nlme::lme()` model,
#'   a [repair_mlm()] specification, an experimental [repair_bayes_plugin()]
#'   snapshot, or a named list mixing these types. Specifications are fitted
#'   once during this call.
#'
#' @return A data frame with `model`, `group`, `term`, and `n_levels` columns.
#'   An unnamed model is named `mlm`. Terms are scalar coefficient names. You
#'   can match a random effect to its corresponding model using `group=` in
#'   [re()].
#'
#' @examples
#' data(repair_example)
#' growth <- lme4::lmer(score ~ day + (day | person), repair_example$repeated)
#' repair_effects(list(growth = growth))
#' @export
repair_effects <- function(models) {
  models <- normalize_repair_models(models)
  dfs <- lapply(names(models), function(name) {
    model <- models[[name]]
    if (inherits(model, "lmerMod")) {
      groups <- lme4::ranef(model, condVar = FALSE)
    } else if (repair_is_bayes_plugin(model)) {
      groups <- model$elements@ranef
    } else {
      repair_check_pkg("nlme")
      groups <- stats::setNames(
        lapply(
          seq_len(ncol(model$groups)),
          function(level) {
            nlme::ranef(model, level = level)
          }
        ),
        names(model$groups)
      )
    }
    group_df <- lapply(names(groups), function(group) {
      data.frame(
        model = name,
        group = group,
        term = colnames(groups[[group]]),
        n_levels = nrow(groups[[group]]),
        row.names = NULL
      )
    })
    do.call(rbind, group_df)
  })

  do.call(rbind, unname(dfs))
}

# Internal function for retrieving model diagnostics
#' @noRd
repair_mlm_diagnostics <- function(model) {
  if (repair_is_bayes_plugin(model)) {
    return(model$diagnostics)
  }
  if (inherits(model, "lmerMod")) {
    return(list(
      mlm_backend = "lme4", mlm_singular = lme4::isSingular(model),
      mlm_messages = model@optinfo$conv$lme4$messages %||% character()
    ))
  }
  list(
    mlm_backend = "nlme",
    mlm_singular = NA,
    mlm_messages = if (is.character(model$apVar)) {
      paste("nlme variance-parameter uncertainty:", model$apVar)
    } else {
      character()
    }
  )
}

# Internal function for making sure the target group (i.e., term after |)
# does not share levels with other groups (nuisance groups). In other words,
# each level of the target group should be unique within each level of the
# nuisance group because otherwise, the residual error covariance terms
# wouldn't be separable.
#' @noRd
repair_validate_target <- function(model, group, name) {
  groups <- if (repair_is_bayes_plugin(model)) {
    model$elements@grouping
  } else if (inherits(model, "lmerMod")) {
    lme4::getME(model, "flist")
  } else {
    model$groups
  }
  if (inherits(model, "lme") && length(groups) != 1L) {
    repair_error(
      "nlme structural fitting requires exactly one grouping factor."
    )
  }
  nuisance <- setdiff(names(groups), group)
  target <- as.character(groups[[group]])
  for (other in nuisance) {
    # Split the target group by the nuisance group to check for shared levels
    owners <- split(target, as.character(groups[[other]]), drop = TRUE)
    shared <- names(owners)[
      vapply(owners, function(x) length(unique(x)) > 1L, logical(1))
    ]
    if (length(shared)) {
      examples <- paste(utils::head(shared, 3L), collapse = ", ")
      repair_error(
        "Model {.val {name}} has nuisance group {.val {other}} with levels",
        "shared across target group {.val {group}} (e.g. {examples}).",
        "Cross-unit prediction-error covariance is currently not supported,",
        "even with `na_action = \"omit\"`."
      )
    }
  }
  nuisance
}
