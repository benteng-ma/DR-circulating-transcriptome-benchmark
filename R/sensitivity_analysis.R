coverage_eligibility <- function(coverage) {
  ifelse(coverage >= 0.80, "primary",
    ifelse(coverage >= 0.70, "primary_flagged",
      ifelse(coverage >= 0.60, "sensitivity_only", "no_formal_evaluation")))
}
