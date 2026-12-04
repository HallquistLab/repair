repair_mlm_pkg <- function(mlm) {
  if (inherits(mlm, "lme")) {
    return("nlme")
  } else if (inherits(mlm, "lmerMod")) {
    return("lme4")
  } else if (inherits(mlm, "glmerMod")) {
    return("lme4")
  } else if (inherits(mlm, "brmsfit")) {
    return("brms")
  } else {
    repair_error("Unsupported mlm object class: ", class(mlm))
  }
}

repair_check_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    repair_error("Package '", pkg, "' is required but not installed.")
  }
}

# get rows corresponding to each level of a grouping variable
repair_group_rows <- function(grouping, levels) {
  grouping <- as.character(grouping)
  rows <- split(
    seq_along(grouping),
    grouping,
    drop = TRUE
  )
  rows[levels]
}

# Functions for retrieving relevant elements from mixed-model fits.
repair_get_mlm_elements <- S7::new_generic(
  name = "repair_get_mlm_elements",
  dispatch_args = "model"
)

S7::method(repair_get_mlm_elements, class_merMod) <- function(model) {
  if (!requireNamespace("lme4", quietly = TRUE)) {
    repair_error(
      "The {.pkg lme4} package is required but not installed."
    )
  }

  # Fixed-effects model components
  model_frame <- stats::model.frame(model)
  fixed_design <- as.matrix(lme4::getME(model, "X"))
  fixed_coefs <- lme4::fixef(model)
  response <- as.numeric(
    stats::model.response(model_frame)
  )
  offset <- stats::model.offset(model_frame)
  if (is.null(offset)) {
    offset <- rep(0, length(response))
  }
  offset <- as.numeric(offset)
  observation_weights <- stats::model.weights(model_frame)
  if (is.null(observation_weights)) {
    observation_weights <- rep(1, length(response))
  }
  observation_weights <- as.numeric(observation_weights)
  if (any(!is.finite(observation_weights)) ||
    any(observation_weights <= 0)) {
    repair_error(
      "The fitted model has invalid prior weights."
    )
  }

  # Basic dimensions and checks
  nobs <- nrow(fixed_design)
  if (length(response) != nobs ||
    length(offset) != nobs ||
    length(observation_weights) != nobs) {
    repair_error(
      paste(
        "Extracted {.pkg lme4} model components have",
        "inconsistent row counts."
      )
    )
  }

  # Random-effects components
  ranef_object <- lme4::ranef(model, condVar = FALSE)
  block_terms <- lme4::getME(model, "cnms")
  grouping <- lme4::getME(model, "flist")
  group_names <- names(grouping)
  # lme4 can represent one grouping factor with several independent blocks
  # (for example, (Days || Subject)). Merge these in level-major order.
  random_terms <- stats::setNames(lapply(group_names, function(group) {
    unlist(block_terms[names(block_terms) == group], use.names = FALSE)
  }), group_names)
  if (!length(group_names)) {
    repair_error(
      "The fitted model has no random-effects grouping factors."
    )
  }
  if (!setequal(names(block_terms), group_names)) {
    repair_error(
      "The random-effects terms and grouping factors have",
      "inconsistent names."
    )
  }
  group_levels <- setNames(
    lapply(
      group_names,
      function(group_name) {
        rownames(ranef_object[[group_name]])
      }
    ),
    group_names
  )
  group_rows <- setNames(
    lapply(
      group_names,
      function(group_name) {
        repair_group_rows(
          grouping = grouping[[group_name]],
          levels = group_levels[[group_name]]
        )
      }
    ),
    group_names
  )

  # Full random-effects design matrix
  random_design_full <- as.matrix(lme4::getME(model, "Z"))
  if (nrow(random_design_full) != nobs) {
    repair_error(
      "The random-effects design has an invalid number of rows."
    )
  }
  group_ptr <- lme4::getME(model, "Gp")
  if (length(group_ptr) != length(block_terms) + 1L) {
    repair_error(
      "The random-effects column pointers have an invalid length."
    )
  }
  random_design <-
    random_covariance <-
    setNames(
      vector("list", length(group_names)),
      group_names
    )
  variance_components <- lme4::VarCorr(model)

  # Extract random-effects designs and covariance matrices
  for (group_index in seq_along(group_names)) {
    group_name <- group_names[[group_index]]
    terms <- random_terms[[group_name]]
    nterms <- length(terms)
    nlevels <- length(group_levels[[group_name]])
    if (!nterms || !nlevels) {
      repair_error(
        "Grouping factor {.val {group_name}} has no random-effect",
        "terms or levels."
      )
    }

    if (anyDuplicated(terms)) {
      repair_error("Random effect names must be unique within each grouping factor for likelihood-only prediction extraction.")
    }
    blocks <- which(names(block_terms) == group_name)
    # Gp contains zero-based offsets for blocks, not distinct grouping factors.
    for (block in blocks) {
      if (group_ptr[block + 1L] - group_ptr[block] !=
          length(block_terms[[block]]) * nlevels) {
        repair_error("A random-effects block has incompatible dimensions.")
      }
    }
    group_columns <- unlist(lapply(seq_len(nlevels), function(level) {
      unlist(lapply(blocks, function(block) {
        width <- length(block_terms[[block]])
        group_ptr[block] + (level - 1L) * width + seq_len(width)
      }), use.names = FALSE)
    }), use.names = FALSE)
    group_design <- random_design_full[
      ,
      group_columns,
      drop = FALSE
    ]

    # lme4 orders columns by grouping level and random-effect term.
    design_names <- paste(
      rep(group_levels[[group_name]], each = nterms),
      rep(terms, times = nlevels),
      sep = "::"
    )
    colnames(group_design) <- design_names
    random_design[[group_name]] <- group_design

    # Independent blocks have zero cross-block covariance in the fitted model.
    group_covariance <- matrix(0, nterms, nterms)
    term_offset <- 0L
    for (block in blocks) {
      width <- length(block_terms[[block]])
      indices <- term_offset + seq_len(width)
      covariance <- as.matrix(variance_components[[block]])
      if (!identical(dim(covariance), c(width, width))) {
        repair_error("A random-effects covariance block has incompatible dimensions.")
      }
      group_covariance[indices, indices] <- covariance
      term_offset <- term_offset + width
    }
    expanded_covariance <- kronecker(
      diag(nlevels),
      group_covariance
    )
    dimnames(expanded_covariance) <- list(
      design_names,
      design_names
    )
    random_covariance[[group_name]] <-
      expanded_covariance
  }

  # Residual covariance operator
  #
  # For a Gaussian lme4 model:
  #   R = diag(sigma^2 / weights)
  # Therefore:
  #   R^-1 A = A * weights / sigma^2
  #
  # Contributions from non-target random effects are added during
  # REPAIR prediction extraction.
  sigma2 <- stats::sigma(model)^2
  if (!is.finite(sigma2) || sigma2 <= 0) {
    repair_error(
      "The fitted model must have a finite, positive residual variance."
    )
  }
  residual_covariance <- list(
    type = "independent",
    solve = function(group = NULL,
                     level = NULL,
                     rows,
                     value) {
      if (missing(rows)) {
        repair_error(
          "Rows must be supplied when solving with the residual",
          "covariance operator."
        )
      }
      value_matrix <- as.matrix(value)
      if (nrow(value_matrix) != length(rows)) {
        repair_error(
          "The value supplied to the residual covariance operator",
          "has incompatible dimensions."
        )
      }
      value * observation_weights[rows] / sigma2
    },
    matrix = function(group = NULL,
                      level = NULL,
                      rows) {
      if (missing(rows)) {
        repair_error(
          "Rows must be supplied when requesting a residual",
          "covariance matrix."
        )
      }
      diag(
        sigma2 / observation_weights[rows],
        nrow = length(rows),
        ncol = length(rows)
      )
    }
  )

  class_mlm_elements(
    backend = "lme4",
    model = model,
    ranef = ranef_object,
    fixed_design = fixed_design,
    fixed_coefs = fixed_coefs,
    response = response,
    offset = offset,
    observation_weights = observation_weights,
    random_design = random_design,
    random_terms = random_terms,
    grouping = grouping,
    group_levels = group_levels,
    group_rows = group_rows,
    group_ptr = group_ptr,
    random_covariance = random_covariance,
    residual_covariance = residual_covariance,
    diagnostics = list(
      nobs = nobs,
      nfixed = ncol(fixed_design),
      groups = group_names,
      residual_variance = sigma2,
      random_effects = stats::setNames(
        lapply(
          group_names,
          function(group_name) {
            list(
              terms = random_terms[[group_name]],
              levels = group_levels[[group_name]],
              nterms = length(random_terms[[group_name]]),
              nlevels = length(group_levels[[group_name]])
            )
          }
        ),
        group_names
      )
    )
  )
}

# A linear lme object stores source data separately from its effective rows.
# getData()/getResponse() may reinsert exclusions or re-evaluate a subset; neither
# defines a safe common row order for prediction extraction.
repair_nlme_structure <- function(model) {
  repair_check_pkg("nlme")
  if (inherits(model, "nlme")) repair_error("Nonlinear `nlme` fits are not supported; supply a linear `nlme::lme()` fit.")
  if (is.null(model$groups) || ncol(model$groups) != 1L ||
      length(model$modelStruct$reStruct) != 1L) {
    repair_error("nlme prediction extraction currently requires exactly one grouping factor.")
  }
  correlation <- model$modelStruct$corStruct
  variance <- model$modelStruct$varStruct
  # nlme converts AR(1) with nonconsecutive integer times to corARMA(p=1,q=0).
  ar1 <- inherits(correlation, "corAR1") ||
    (inherits(correlation, "corARMA") && isTRUE(attr(correlation, "p") == 1) &&
      isTRUE(attr(correlation, "q") == 0))
  if (!is.null(correlation) && !ar1 && !inherits(correlation, "corCAR1")) {
    repair_error("Supported nlme correlations are independent, corAR1, and corCAR1.")
  }
  if (!is.null(variance) && !inherits(variance, "varIdent") && !inherits(variance, "varPower")) {
    repair_error("Supported nlme variance structures are constant, varIdent, and varPower.")
  }
  invisible(NULL)
}

S7::method(repair_get_mlm_elements, class_lme) <- function(model) {
  repair_nlme_structure(model)
  source_data <- model$data
  if (!is.data.frame(source_data)) {
    repair_error("nlme extraction requires stored data. Refit with an explicit `data` frame and `keep.data = TRUE`.")
  }
  ids <- rownames(model$groups)
  if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) ||
      anyDuplicated(rownames(source_data)) || anyNA(match(ids, rownames(source_data)))) {
    repair_error("Cannot align the nlme fitted observation IDs with its stored data.")
  }
  effective_data <- source_data[match(ids, rownames(source_data)), , drop = FALSE]
  # nlme drops unused levels before fitting; restore the fitted contrasts rather
  # than the caller's current options(contrasts=...).
  for (name in names(effective_data)) {
    if (is.factor(effective_data[[name]])) effective_data[[name]] <- droplevels(effective_data[[name]])
  }
  fixed_frame <- stats::model.frame(stats::delete.response(model$terms),
    data = effective_data, na.action = stats::na.fail)
  fitted_contrasts <- model$contrasts %||% list()
  fixed_design <- stats::model.matrix(stats::delete.response(model$terms),
    data = fixed_frame,
    contrasts.arg = fitted_contrasts[intersect(names(fitted_contrasts), names(fixed_frame))])
  fixed_coefs <- nlme::fixef(model)
  random_vars <- unique(unlist(lapply(stats::formula(model$modelStruct$reStruct, asList = TRUE), all.vars)))
  random_design <- stats::model.matrix(model$modelStruct$reStruct,
    data = effective_data, contrast = fitted_contrasts[intersect(names(fitted_contrasts), random_vars)])
  ranef <- nlme::ranef(model)
  terms <- colnames(ranef)
  group <- names(model$groups)[[1L]]
  grouping <- model$groups[[1L]]
  levels <- rownames(ranef)
  if (!identical(colnames(fixed_design), names(fixed_coefs)) ||
      !identical(colnames(random_design), terms) || anyDuplicated(terms) ||
      nrow(fixed_design) != length(ids) || nrow(random_design) != length(ids) ||
      !identical(rownames(fixed_design), ids) || !identical(rownames(random_design), ids) ||
      any(!is.finite(fixed_design)) || any(!is.finite(random_design))) {
    repair_error("Could not reconstruct nlme design matrices with the fitted coefficient names and observation order.")
  }
  if (!identical(rownames(model$fitted), ids) || !identical(rownames(model$residuals), ids)) {
    repair_error("nlme fitted values, residuals, and grouping rows are not aligned.")
  }
  response <- as.numeric(model$fitted[, 1L] + model$residuals[, 1L])
  reconstructed_fixed <- drop(fixed_design %*% fixed_coefs)
  reconstructed_conditional <- reconstructed_fixed + rowSums(random_design *
    as.matrix(ranef[match(as.character(grouping), levels), , drop = FALSE]))
  close <- function(x, y) isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-7, check.attributes = FALSE))
  if (!close(reconstructed_fixed, model$fitted[, 1L]) ||
      !close(reconstructed_conditional, model$fitted[, ncol(model$fitted)])) {
    repair_error("Reconstructed nlme designs do not reproduce fitted values. Stored data or formula dependencies may have changed; refit using explicit data columns.")
  }
  if (any(!is.finite(response))) repair_error("The fitted nlme response contains nonfinite values.")
  group_rows <- repair_group_rows(grouping, levels)
  correlation <- model$modelStruct$corStruct
  # Correlation and variance structures are fitted in group-sorted order. With
  # one group and no finer correlation grouping, within-group order is unchanged.
  if (!is.null(correlation)) {
    correlation_groups <- nlme::getGroups(correlation)
    if (!identical(as.character(correlation_groups), as.character(grouping[order(grouping)]))) {
      repair_error("The nlme correlation groups must match the random-effects grouping factor; finer or shared correlation groups are not supported.")
    }
    correlation_blocks <- nlme::corMatrix(correlation)
    if (!is.list(correlation_blocks) || !setequal(names(correlation_blocks), levels)) {
      repair_error("Could not align nlme correlation blocks by grouping ID.")
    }
  }
  # These fitted SDs are stored by nlme in effective (original) row order. They
  # also preserve varPower(~ fitted(.)) without recomputing its covariate.
  residual_sd <- attr(model$residuals, "std")
  if (!is.numeric(residual_sd) || length(residual_sd) != length(ids) ||
      any(!is.finite(residual_sd)) || any(residual_sd <= 0)) {
    repair_error("The nlme fit must contain finite positive residual SDs for every effective observation.")
  }
  blocks <- stats::setNames(lapply(levels, function(level) {
    rows <- group_rows[[level]]
    corr <- if (is.null(correlation)) diag(length(rows)) else correlation_blocks[[level]]
    if (!identical(dim(corr), rep(length(rows), 2L)) || any(!is.finite(corr))) {
      repair_error("An nlme correlation block has incompatible dimensions or nonfinite values.")
    }
    covariance <- as.matrix(corr) * outer(residual_sd[rows], residual_sd[rows])
    dimnames(covariance) <- list(ids[rows], ids[rows])
    covariance
  }), levels)
  g <- as.matrix(nlme::getVarCov(model, type = "random.effects"))
  if (!identical(dim(g), rep(length(terms), 2L)) || any(!is.finite(g))) {
    repair_error("The nlme random-effect covariance does not match the fitted terms.")
  }
  operator <- list(type = "nlme_conditional", group = group, blocks = blocks,
    matrix = function(group = NULL, level, rows = NULL) {
      block <- blocks[[level]]
      if (is.null(block)) repair_error("Unknown nlme residual block: {.val {level}}.")
      if (!is.null(rows)) {
        positions <- match(rows, group_rows[[level]])
        if (anyNA(positions)) repair_error("Rows do not belong to the requested nlme residual block.")
        block <- block[positions, positions, drop = FALSE]
      }
      block
    })
  class_mlm_elements(
    backend = "nlme", model = model,
    ranef = stats::setNames(list(ranef), group),
    fixed_design = fixed_design, fixed_coefs = fixed_coefs, response = response,
    offset = numeric(), observation_weights = numeric(),
    random_design = stats::setNames(list(random_design), group),
    random_terms = stats::setNames(list(terms), group),
    grouping = stats::setNames(list(grouping), group),
    group_levels = stats::setNames(list(levels), group),
    group_rows = stats::setNames(list(group_rows), group), group_ptr = NULL,
    random_covariance = stats::setNames(list(kronecker(diag(length(levels)), g)), group),
    residual_covariance = operator,
    diagnostics = list(nobs = length(ids), nfixed = ncol(fixed_design), groups = group,
      effective_row_ids = ids, residual_group = group,
      correlation = if (is.null(correlation)) "independent" else class(correlation)[[1L]],
      variance = if (is.null(model$modelStruct$varStruct)) "constant" else class(model$modelStruct$varStruct)[[1L]],
      conditional_on_stage1 = TRUE)
  )
}

S7::method(repair_get_mlm_elements, class_bayes_plugin) <- function(model) model$elements
