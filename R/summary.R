#' Extract and summarize a REPAIR fit
#'
#' Standard extraction methods operate on [repair()] results. `summary()`
#' returns an S7 object containing coefficient estimates, effect sources,
#' sample accounting, regularization, MLM messages, posterior reliability,
#' weight concentration, and the inference convention. See
#' [repair_reliability()] and [repair_diagnostics()] for definitions and
#' diagnostic tables.
#'
#' Printing focuses on the structural model, MLMs, random effects, reliability,
#' and estimates. Use `summary(x, diagnostics = TRUE)` to print estimator and
#' diagnostic details; important warnings are printed regardless.
#' Use [repair_coefficients()] for a plain coefficient table with a chosen
#' confidence level, and [repair_predictions()] for ID-keyed MLM predictions.
#' Results from [repair_refit()] also expose the replay audit in
#' `summary(fit)$refit`.
#'
#' `nobs()` counts analyzed units, not repeated observations. `confint()` uses
#' normal quantiles and supports named or integer coefficient selection.
#' Failed numerical fits remain inspectable with `summary()`; coefficient and
#' covariance accessors stop rather than presenting failed estimates.
#' @name repair-methods
#' @docType methods
#' @aliases coef
#' @aliases vcov
#' @aliases nobs
#' @aliases confint
#' @aliases summary
#' @aliases print
#' @importFrom stats coef vcov nobs confint
#' @param object,x A fitted REPAIR model or REPAIR data object.
#' @param parm Coefficient names or integer positions; missing selects all.
#' @param level Confidence level strictly between zero and one.
#' @param diagnostics If `TRUE`, print estimator and diagnostic details.
#' @param ... Reserved for generic compatibility.
#' @return `coef()` returns a named numeric vector; `vcov()` a matrix;
#'   `confint()` a two-column matrix; `nobs()` an integer; `summary()` an S7
#'   summary object.
NULL

repair_require_fit <- function(object) {
  if (!isTRUE(object@struc_fit@converged)) {
    message <- object@struc_fit@message
    repair_error("Structural fit did not converge: {message}")
  }
  object@struc_fit
}

#' @rdname repair-methods
#' @export
S7::method(coef, class_repair_mod) <- function(object, ...) {
  fit <- repair_require_fit(object)
  stats::setNames(fit@coefficients$estimate, fit@coefficients$term)
}

#' @rdname repair-methods
#' @export
S7::method(vcov, class_repair_mod) <- function(object, ...) {
  repair_require_fit(object)@vcov
}

#' @rdname repair-methods
#' @export
S7::method(nobs, class_repair_mod) <- function(object, ...) {
  length(object@analysis_data@ids)
}

#' @rdname repair-methods
#' @export
S7::method(confint, class_repair_mod) <- function(
  object,
  parm,
  level = 0.95,
  ...
) {
  beta <- stats::coef(object)
  if (!is.numeric(level) || length(level) != 1L ||
    !is.finite(level) || level <= 0 || level >= 1) {
    repair_error(
      "`level` must be a finite number strictly between zero and one."
    )
  }
  if (missing(parm)) {
    parm <- names(beta)
  }
  if (is.numeric(parm)) {
    if (anyNA(parm) || any(!is.finite(parm)) || any(parm %% 1 != 0) ||
      any(parm < 1 | parm > length(beta))) {
      repair_error("Invalid coefficient positions in `parm`.")
    }
    parm <- names(beta)[parm]
  }
  if (!is.character(parm) || anyNA(parm) ||
    any(!parm %in% names(beta))) {
    repair_error("Unknown coefficient names in `parm`.")
  }

  width <- stats::qnorm((1 + level) / 2) *
    sqrt(diag(stats::vcov(object)))[parm]
  result <- cbind(beta[parm] - width, beta[parm] + width)
  colnames(result) <- paste0(
    format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE),
    " %"
  )
  result
}

#' @rdname repair-methods
#' @export
S7::method(summary, class_repair_mod) <- function(
  object,
  diagnostics = FALSE,
  ...
) {
  if (!is.logical(diagnostics) || length(diagnostics) != 1L ||
    is.na(diagnostics)) {
    repair_error("`diagnostics` must be TRUE or FALSE.")
  }

  fit <- object@struc_fit
  data <- object@analysis_data
  class_summary_repair(
    call = object@call,
    formula = data@formula,
    converged = isTRUE(fit@converged),
    message = fit@message,
    coefficients = fit@coefficients,
    effects = data@effects,
    n_requested = data@diagnostics$n_requested,
    n_analyzed = length(data@ids),
    excluded = data@diagnostics$excluded,
    unused_prediction_ids = data@diagnostics$unused_prediction_ids,
    mlm_backend = data@diagnostics$mlm_backend,
    mlm_singular = data@diagnostics$mlm_singular,
    mlm_messages = data@diagnostics$mlm_messages,
    mlm_models = data@diagnostics$mlm_models,
    cross_model_error = data@diagnostics$cross_model_error,
    regularization = fit@diagnostics[c(
      "preliminary_moment_control",
      "final_moment_control",
      "correction_prelim",
      "correction_final"
    )],
    diagnostics = fit@diagnostics,
    reliability = repair_reliability(object),
    structural_diagnostics = repair_structural_diagnostics(object),
    refit = data@diagnostics$refit[setdiff(
      names(data@diagnostics$refit),
      "spec"
    )],
    inference = paste(
      "Conditional on fitted MLM parameters;",
      "model-based normal SEs and intervals."
    ),
    print_diagnostics = diagnostics
  )
}

#' @rdname repair-methods
#' @export
S7::method(print, class_summary_repair) <- function(
  x,
  diagnostics = isTRUE(x@print_diagnostics),
  ...
) {
  if (!is.logical(diagnostics) || length(diagnostics) != 1L ||
    is.na(diagnostics)) {
    repair_error("`diagnostics` must be TRUE or FALSE.")
  }

  indent <- function(lines) {
    cat(paste0("  ", lines, collapse = "\n"), "\n", sep = "")
  }

  warnings <- character()
  for (name in names(x@mlm_models)) {
    model <- x@mlm_models[[name]]
    if (isTRUE(model$mlm_singular)) {
      warnings <- c(
        warnings,
        paste0(name, " has a singular random-effects covariance.")
      )
    }
    if (length(model$mlm_messages)) {
      warnings <- c(
        warnings,
        paste0(name, ": ", model$mlm_messages)
      )
    }
    if (identical(model$mlm_backend, "nlme")) {
      warnings <- c(
        warnings,
        paste0(
          name,
          ": singularity is not assessed by nlme; inspect the fit and warnings."
        )
      )
    }
  }
  if (!x@converged) {
    warnings <- c(
      warnings,
      paste0("Structural fit failed: ", x@message)
    )
  }
  if (any(x@reliability$n_undefined > 0)) {
    warnings <- c(
      warnings,
      paste(
        "Some posterior reliability values are undefined;",
        "inspect repair_reliability(fit)."
      )
    )
  }
  if (!is.null(x@refit) && length(unlist(x@refit$warnings))) {
    warnings <- c(
      warnings,
      "Refit warnings were recorded; inspect summary(fit)$refit$warnings."
    )
  }

  version <- as.character(utils::packageVersion("repair"))
  cat("repair v", version, " Structural Model\n", sep = "")
  if (length(warnings)) {
    cat("\nWarnings and Important Notes\n\n")
    indent(paste0("- ", unique(warnings)))
  }
  cat(
    "\n",
    paste(deparse(x@formula, width.cutoff = 500L), collapse = " "),
    "\n",
    sep = ""
  )
  cat(
    "Fit: ",
    if (x@converged) "converged" else "failed",
    "; Units: ",
    x@n_analyzed,
    " analyzed / ",
    x@n_requested,
    " requested; ",
    nrow(x@excluded),
    " excluded\n",
    sep = ""
  )

  cat("\nMLMs\n\n")
  for (name in names(x@mlm_models)) {
    model <- x@mlm_models[[name]]
    indent(paste0(
      name, " (", model$mlm_backend,
      "; group ", model$group,
      "; ", length(model$unused_prediction_ids),
      " IDs outside scope)"
    ))
    if (length(model$nuisance_groups)) {
      indent(paste0(
        "Nested nuisance groups: ",
        paste(model$nuisance_groups, collapse = ", "),
        " (each fitted level contained within ", model$group, ")"
      ))
    }
  }

  cat("\nRandom Effects\n\n")
  effects <- x@effects[, c("model", "group", "term", "role"), drop = FALSE]
  names(effects) <- c("Model", "Group", "Term", "Role")
  indent(capture.output(print(effects, row.names = FALSE)))

  cat("\nPosterior Reliability\n\n")
  reliability <- as.data.frame(x@reliability)[, c(
    "model", "term", "role", "measure", "reliability",
    "n_units", "n_defined"
  ), drop = FALSE]
  names(reliability) <- c(
    "Model", "Term", "Role", "Measure", "Reliability", "Units", "Defined"
  )
  indent(capture.output(print(
    reliability,
    row.names = FALSE,
    digits = 3
  )))

  if (x@converged) {
    cat("\nStructural Estimates\n\n")
    table <- x@coefficients
    terms <- table$term
    significance <- cut(
      table$pval,
      breaks = c(-Inf, 0.001, 0.01, 0.05, 0.1, Inf),
      labels = c("***", "**", "*", ".", ""),
      right = FALSE
    )
    table$sig <- as.character(significance)
    table$sig[is.na(table$pval)] <- ""

    effect_index <- match(terms, x@effects$label)
    display_terms <- terms
    has_effect <- !is.na(effect_index)
    display_terms[has_effect] <- paste0(
      "re(", x@effects$term[effect_index[has_effect]], ")"
    )
    duplicated_display <- duplicated(display_terms) |
      duplicated(display_terms, fromLast = TRUE)
    display_terms[duplicated_display & has_effect] <-
      terms[duplicated_display & has_effect]
    rownames(table) <- display_terms
    table$term <- NULL
    table$pval <- base::format.pval(
      table$pval,
      digits = 4,
      eps = 1e-16
    )
    names(table) <- c(
      "Estimate", "SE", "Z", "Pr(>|z|)", "2.5 %", "97.5 %", "Sig."
    )
    indent(capture.output(print(table, digits = 4)))
    indent("---")
    indent("Signif. codes: 0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1")
    indent(
      paste(
        "Model-based SEs and normal 95% CIs;",
        "conditional on fitted MLM parameters."
      )
    )
  } else {
    cat("\nStructural Estimates\n\n")
    indent("Unavailable because the fit failed.")
  }

  if (diagnostics) {
    cat("\nEstimator and Diagnostics\n\n")
    rows <- list()
    add_row <- function(label, value = "", colon = TRUE) {
      rows[[length(rows) + 1L]] <<- list(
        label = label,
        value = paste(value, collapse = " "),
        colon = colon
      )
    }
    add_row(
      "Cross-model prediction errors",
      switch(
        x@cross_model_error$policy,
        independent = "assumed independent (zero covariance)",
        supplied = "user-supplied covariance blocks (conditional inference)",
        not_applicable = "not applicable (one model)"
      )
    )
    if (!is.null(x@refit)) {
      add_row("Refit", paste0(
        "original-data replay verified; ", x@refit$mode,
        " (", x@refit$adapter, ")"
      ))
      if (length(unlist(x@refit$warnings))) {
        add_row(
          "Refit warnings",
          "recorded; inspect summary(fit)$refit$warnings"
        )
      }
    }
    if (x@converged) {
      add_row(
        "Regularization (preliminary / final)",
        paste(
          x@regularization$preliminary_moment_control$correction,
          "/",
          x@regularization$final_moment_control$correction
        )
      )
      add_row(
        "Error-moment subtraction multipliers",
        paste(
          format(x@regularization$correction_prelim, digits = 4),
          "/",
          format(x@regularization$correction_final, digits = 4)
        )
      )
      if (length(x@diagnostics$step_up)) {
        for (stage in names(x@diagnostics$step_up)) {
          search <- x@diagnostics$step_up[[stage]]
          add_row(paste0("Step-up ", stage), paste0(
            "alpha = ", format(search$alpha, digits = 5),
            if (search$met_criteria) {
              "; conditioning criteria met"
            } else {
              "; fallback to minimum alpha, conditioning criteria not met"
            }
          ))
        }
      }
      weight <- x@structural_diagnostics$weight_summary
      add_row("Analysis weights", colon = FALSE)
      add_row(
        "  Largest fraction",
        format(weight$max_fraction, digits = 3)
      )
      add_row(
        "  Weight-equivalent units",
        format(weight$weight_equivalent_n, digits = 3)
      )
      add_row(
        "Moment conditioning and unit weights",
        "repair_diagnostics(fit)"
      )
    }
    if (nrow(x@excluded)) {
      add_row("Excluded IDs and reasons", "inspect summary(fit)$excluded")
    }

    label_width <- max(vapply(rows, function(row) {
      if (row$colon) nchar(row$label) else 0L
    }, integer(1)))
    for (row in rows) {
      if (row$colon) {
        cat(
          "  ", row$label,
          strrep(" ", label_width - nchar(row$label)),
          " : ", row$value, "\n",
          sep = ""
        )
      } else {
        cat("  ", row$label, "\n", sep = "")
      }
    }
  }
  invisible(x)
}

#' @rdname repair-methods
#' @export
S7::method(print, class_repair_mod) <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' @rdname repair-methods
#' @export
S7::method(print, class_repair_data) <- function(x, ...) {
  cat(
    "REPAIR analysis data:",
    length(x@ids),
    "people,",
    ncol(x@predictors),
    "predictor columns\n"
  )
  cat(
    "Excluded:",
    nrow(x@diagnostics$excluded),
    "of",
    x@diagnostics$n_requested,
    "requested IDs\n"
  )
  print(x@effects, row.names = FALSE)
  invisible(x)
}
