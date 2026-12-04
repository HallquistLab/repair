#' Fit a REPAIR structural regression from MLMs
#'
#' Random-Effect Prediction Adjustment for Inference in Regression (REPAIR)
#' accounts for sampling error when estimated random effects are used as
#' predictors, the outcome, or both in a second-stage regression.
#'
#' Select random effects with [re()], match them to unit-level data by
#' ID, and fit the modified method-of-moments (M-MOM) regression. MLMs can be
#' fitted beforehand or supplied as explicit [repair_mlm()] specifications for
#' fitting during this call.
#' @inheritParams repair_data
#' @param regularization Moment regularization: `"minimum"` (default), `"none"`,
#'   `"step_up"`, or `"custom"`. `"none"` still subtracts measurement error; it disables only
#'   stabilization. The same setting is used for preliminary and final moments.
#' @param alpha Custom regularization constant, at least the number of structural
#'   predictor columns plus two. Required for `regularization = "custom"`.
#' @param backend M-MOM computation backend: `"auto"`, `"r"`, or `"rcpp"`.
#' @param step_up_control Named list of search settings for `regularization = "step_up"`.
#'   See [fit_mmom()] for defaults, guards, and fallback behavior. The same search
#'   settings are used in both stages; the selected alphas can differ.
#' @details The supported structural grammar is additive with an intercept.
#'   Effects may come from multiple Gaussian lmer or linear lme models, each with
#'   one target grouping factor. Gaussian lmer models may have nuisance groups
#'   entirely contained within targets; shared nuisance levels are rejected.
#'   Full within-unit prediction-error covariance is retained.
#'   Experimental Bayesian measurement fits require an explicit
#'   [repair_bayes_plugin()] snapshot; see its restrictions and inference limits.
#'   Multiple models require an explicit `cross_model_error` policy; separate
#'   fits do not establish independent prediction errors. See [repair_data()].
#'   Observed variables are treated as measured without error. Predictions are random
#'   deviations, not fixed-plus-random individual coefficients. For nlme fits,
#'   supported residual structures and stored-data requirements are described
#'   in [repair_ranef_gls()]. Use [repair_refit()] to verify and replay one
#'   MLM with explicit reference/replacement data.
#'
#'   Standard errors condition on fitted MLM quantities and use
#'   the modified final predictor moment (the manuscript M-MOM calculation).
#'   They assume the model-based normal-error covariance; MLM
#'   parameter uncertainty is not propagated. Intervals and tests use normal
#'   reference distributions. Numerical fitting failures return a result with
#'   `@struc_fit@converged = FALSE` and issue a warning.
#' @return An S7 `class_repair_mod` with `@mlm_fit`, `@struc_fit`, and
#'   inspectable `@analysis_data`. Use `summary()`, `coef()`, `vcov()`,
#'   `confint()`, and `nobs()` for standard output.
#' @examples
#' growth <- lme4::lmer(Reaction ~ Days + (Days | Subject), lme4::sleepstudy)
#' people <- data.frame(Subject = levels(lme4::sleepstudy$Subject),
#'                      observed = seq_len(18))
#' repair_effects(list(growth = growth))
#' fit <- repair(re("Days", model = "growth") ~ observed,
#'               models = list(growth = growth), data = people, id = "Subject")
#' summary(fit)
#' confint(fit)
#' @export
repair <- function(formula, models, data, id, na_action = c("fail", "omit"),
                   regularization = c("minimum", "none", "step_up", "custom"),
                   alpha = NULL, backend = c("auto", "r", "rcpp"),
                   cross_model_error = NULL, step_up_control = list()) {
  regularization <- match.arg(regularization)
  if (regularization == "custom" && is.null(alpha)) repair_error("Supply `alpha` for custom regularization.")
  if (regularization != "custom" && !is.null(alpha)) repair_error("`alpha` is used only with custom regularization.")
  if (regularization != "step_up" && length(step_up_control)) repair_error("`step_up_control` is used only with step-up regularization.")
  models <- normalize_repair_models(models)
  analysis_data <- repair_data(formula, models, data, id, na_action,
                              cross_model_error = cross_model_error)
  struc_fit <- run_struc(analysis_data, regularization, alpha, backend, step_up_control)
  if (!isTRUE(struc_fit@converged)) repair_warn("Structural fit failed: {struc_fit@message}")
  class_repair_mod(mlm_fit = models[analysis_data@diagnostics$model],
    struc_fit = struc_fit, analysis_data = analysis_data, call = match.call())
}


run_struc <- function(struc_data, regularization, alpha, backend, step_up_control = list()) {
  control <- list(correction = regularization, alpha = alpha)
  if (regularization == "step_up") control$step_up <- step_up_control
  fit_mmom(list(outcome = struc_data@outcome, predictors = struc_data@predictors,
    err_x = struc_data@err_x, err_y = struc_data@err_y, err_xy = struc_data@err_xy),
    preliminary_moment_control = control, final_moment_control = control, backend = backend)
}
