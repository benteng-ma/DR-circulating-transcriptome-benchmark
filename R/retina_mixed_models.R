fit_retina_pathway_model <- function(data, score_column, covariates = c("age", "sex", "rin", "post_mortem_interval")) {
  if (!requireNamespace("lme4", quietly = TRUE)) stop("Package 'lme4' is required.")
  required <- c(score_column, "dr_stage", "retinal_region", "donor_id")
  if (!all(required %in% names(data))) stop("Retina model columns are missing.")
  available <- covariates[covariates %in% names(data)]
  available <- available[vapply(available, function(x) mean(is.na(data[[x]]) | data[[x]] == "") <= 0.30, logical(1))]
  rhs <- paste(c("dr_stage", "retinal_region", available, "(1 | donor_id)"), collapse = " + ")
  lme4::lmer(stats::as.formula(paste(score_column, "~", rhs)), data = data, REML = FALSE)
}
