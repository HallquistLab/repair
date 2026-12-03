# R File Review Checklist

Review and edit files based on:
 - standard terminology
 - formatting (e.g., 80 characters across, readable, etc.)
 - documentation clean-up (less AI/jargon)
 - consolidation of files if necessary
 - make sure everything is in S7

| R file | Checked |
| --- | --- | --- | --- |
| `00classes.R` | [ ] |
| `RcppExports.R` | [ ] |
| `bayes-plugin.R` | [ ] |
| `bootstrap.R` | [ ] |
| `cross-covariance.R` | [ ] |
| `cross_model_error.R` | [ ] |
| `data.R` | [ ] |
| `diagnostics.R` | [ ] |
| `extractors.R` | [ ] |
| `formulas.R` | [ ] |
| `lmer-refitter.R` | [ ] |
| `matrix_utils.R` | [ ] |
| `mlm-spec.R` | [x] |
| `mmom.R` | [ ] |
| `mmom_utils.R` | [ ] |
| `pkg_utils.R` | [ ] |
| `ranef.R` | [ ] |
| `refit.R` | [ ] |
| `reliability.R` | [ ] |
| `repair-package.R` | [ ] |
| `repair.R` | [ ] |
| `repair_utils.R` | [ ] |
| `run_mlm.R` | [x] |
| `run_struc.R` | [ ] |
| `scoring_bayes.R` | [ ] |
| `scoring_nlme.R` | [ ] |
| `sensitivity.R` | [ ] |
| `step_up.R` | [ ] |
| `summary.R` | [ ] |
| `zzz.R` | [ ] |


# Test File Review Checklist

Remove checks on summary or other printing from individual files since this is
shaky.
