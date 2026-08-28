#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "signature_scoring.R"))
root <- project_root()

required <- c("lme4", "lmerTest")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

spec <- read_yaml_file(file.path(root, "config", "retina_signature_analysis.yaml"))
if (isTRUE(spec$diagnostic_performance_allowed)) stop("Retinal diagnostic performance must remain disabled.")
object <- readRDS(file.path(
  root, "data", "processed", "GSE160306_count_gene_expression.rds"
))
expression <- object$expression_primary
metadata <- object$sample_metadata
signatures <- utils::read.csv(
  file.path(root, "literature", "signatures.csv"), stringsAsFactors = FALSE
)
if (!identical(colnames(expression), metadata$sample_id)) {
  stop("Retinal expression and metadata order do not align.")
}

metadata$dr_stage <- factor(metadata$dr_stage, levels = unlist(spec$stage_levels))
metadata$retinal_region <- factor(
  metadata$retinal_region, levels = c(spec$region_reference, "Periphery")
)
metadata$sex <- factor(tolower(metadata$sex))
metadata$age_z <- as.numeric(scale(as.numeric(metadata$age)))
metadata$rin_z <- as.numeric(scale(as.numeric(metadata$rin)))
metadata$pmi_z <- as.numeric(scale(as.numeric(metadata$post_mortem_interval)))
ordinal_lookup <- unlist(spec$stage_ordinal_codes)
metadata$stage_ordinal <- as.numeric(ordinal_lookup[as.character(metadata$dr_stage)])
if (anyNA(metadata[c(
  "dr_stage", "retinal_region", "sex", "age_z", "rin_z", "pmi_z",
  "stage_ordinal", "donor_id"
)])) stop("Retinal model metadata are incomplete after locked conversion.")

score_rows <- list()
stage_rows <- list()
ordinal_rows <- list()
region_rows <- list()
interaction_rows <- list()
qc_rows <- list()
s <- 0L
st <- 0L
o <- 0L
r <- 0L
it <- 0L
q <- 0L

model_qc <- function(model, signature_id, model_type) {
  messages <- model@optinfo$conv$lme4$messages
  data.frame(
    signature_id = signature_id,
    model_type = model_type,
    n_samples = stats::nobs(model),
    n_donors = length(unique(model@frame$donor_id)),
    singular = lme4::isSingular(model, tol = 1e-4),
    convergence_message = if (is.null(messages)) "" else paste(messages, collapse = "; "),
    donor_intercept_variance = as.numeric(lme4::VarCorr(model)$donor_id[1, 1]),
    residual_variance = stats::sigma(model)^2,
    stringsAsFactors = FALSE
  )
}

fit_model <- function(formula, data) {
  suppressWarnings(lmerTest::lmer(
    formula, data = data, REML = FALSE,
    control = lme4::lmerControl(
      optimizer = "bobyqa", optCtrl = list(maxfun = 200000)
    )
  ))
}

for (signature_id in unique(signatures$signature_id)) {
  signature <- signatures[signatures$signature_id == signature_id, , drop = FALSE]
  if (any(!signature$gene_symbol %in% rownames(expression))) {
    stop("Retinal object unexpectedly lacks a signature gene: ", signature_id)
  }
  raw_score <- if (all(!is.na(signature$coefficient))) {
    published_linear_score(expression, signature$gene_symbol, signature$coefficient)
  } else {
    directional_rank_score(
      expression,
      signature$gene_symbol[signature$direction == "up_in_DR"],
      signature$gene_symbol[signature$direction == "down_in_DR"]
    )
  }
  analysis <- metadata
  analysis$score_raw <- as.numeric(raw_score[analysis$sample_id])
  analysis$score_z <- as.numeric(scale(analysis$score_raw))
  if (anyNA(analysis$score_z)) stop("Retinal score standardization failed.")
  s <- s + 1L
  score_rows[[s]] <- data.frame(
    dataset_id = "GSE160306",
    signature_id = signature_id,
    sample_id = analysis$sample_id,
    donor_id = analysis$donor_id,
    dr_stage = as.character(analysis$dr_stage),
    retinal_region = as.character(analysis$retinal_region),
    score_raw = analysis$score_raw,
    score_z = analysis$score_z,
    score_orientation = "higher_is_more_DR",
    stringsAsFactors = FALSE
  )

  additive <- fit_model(
    score_z ~ dr_stage + retinal_region + age_z + sex + rin_z + pmi_z +
      (1 | donor_id), analysis
  )
  ordinal <- fit_model(
    score_z ~ stage_ordinal + retinal_region + age_z + sex + rin_z + pmi_z +
      (1 | donor_id), analysis
  )
  interaction <- fit_model(
    score_z ~ dr_stage * retinal_region + age_z + sex + rin_z + pmi_z +
      (1 | donor_id), analysis
  )
  fitted_models <- list(additive = additive, ordinal = ordinal, interaction = interaction)
  for (model_type in names(fitted_models)) {
    q <- q + 1L
    qc_rows[[q]] <- model_qc(
      fitted_models[[model_type]], signature_id, model_type
    )
  }

  additive_coef <- as.data.frame(summary(additive)$coefficients)
  additive_coef$term <- rownames(additive_coef)
  for (stage in unlist(spec$stage_levels)[-1]) {
    term <- paste0("dr_stage", stage)
    row <- additive_coef[additive_coef$term == term, , drop = FALSE]
    if (nrow(row) != 1L) stop("Missing retinal stage coefficient: ", term)
    st <- st + 1L
    stage_rows[[st]] <- data.frame(
      signature_id = signature_id,
      contrast = paste0(stage, "_vs_CONTROL"),
      estimate_z = row$Estimate,
      std_error = row$`Std. Error`,
      ci_low = row$Estimate - stats::qt(0.975, row$df) * row$`Std. Error`,
      ci_high = row$Estimate + stats::qt(0.975, row$df) * row$`Std. Error`,
      df = row$df,
      t_value = row$`t value`,
      p_value = row$`Pr(>|t|)`,
      direction = ifelse(row$Estimate > 0, "concordant", "discordant"),
      stringsAsFactors = FALSE
    )
  }
  region_term <- additive_coef[additive_coef$term == "retinal_regionPeriphery", , drop = FALSE]
  r <- r + 1L
  region_rows[[r]] <- data.frame(
    signature_id = signature_id,
    contrast = "Periphery_vs_Macula",
    estimate_z = region_term$Estimate,
    std_error = region_term$`Std. Error`,
    ci_low = region_term$Estimate - stats::qt(0.975, region_term$df) * region_term$`Std. Error`,
    ci_high = region_term$Estimate + stats::qt(0.975, region_term$df) * region_term$`Std. Error`,
    df = region_term$df,
    t_value = region_term$`t value`,
    p_value = region_term$`Pr(>|t|)`,
    stringsAsFactors = FALSE
  )

  ordinal_coef <- as.data.frame(summary(ordinal)$coefficients)
  ordinal_coef$term <- rownames(ordinal_coef)
  trend <- ordinal_coef[ordinal_coef$term == "stage_ordinal", , drop = FALSE]
  o <- o + 1L
  ordinal_rows[[o]] <- data.frame(
    signature_id = signature_id,
    estimate_z_per_stage = trend$Estimate,
    std_error = trend$`Std. Error`,
    ci_low = trend$Estimate - stats::qt(0.975, trend$df) * trend$`Std. Error`,
    ci_high = trend$Estimate + stats::qt(0.975, trend$df) * trend$`Std. Error`,
    df = trend$df,
    t_value = trend$`t value`,
    p_value = trend$`Pr(>|t|)`,
    direction = ifelse(trend$Estimate > 0, "concordant", "discordant"),
    stringsAsFactors = FALSE
  )

  interaction_coef <- as.data.frame(summary(interaction)$coefficients)
  interaction_coef$term <- rownames(interaction_coef)
  for (stage in unlist(spec$stage_levels)[-1]) {
    term <- paste0("dr_stage", stage, ":retinal_regionPeriphery")
    row <- interaction_coef[interaction_coef$term == term, , drop = FALSE]
    if (nrow(row) != 1L) stop("Missing retinal interaction coefficient: ", term)
    it <- it + 1L
    interaction_rows[[it]] <- data.frame(
      signature_id = signature_id,
      interaction = paste0(stage, "_x_Periphery"),
      estimate_z = row$Estimate,
      std_error = row$`Std. Error`,
      ci_low = row$Estimate - stats::qt(0.975, row$df) * row$`Std. Error`,
      ci_high = row$Estimate + stats::qt(0.975, row$df) * row$`Std. Error`,
      df = row$df,
      t_value = row$`t value`,
      p_value = row$`Pr(>|t|)`,
      stringsAsFactors = FALSE
    )
  }
}

scores <- do.call(rbind, score_rows)
stage_result <- do.call(rbind, stage_rows)
ordinal_result <- do.call(rbind, ordinal_rows)
region_result <- do.call(rbind, region_rows)
interaction_result <- do.call(rbind, interaction_rows)
model_qc_result <- do.call(rbind, qc_rows)
stage_result$q_value <- stats::p.adjust(stage_result$p_value, method = "BH")
ordinal_result$q_value <- stats::p.adjust(ordinal_result$p_value, method = "BH")
region_result$q_value <- stats::p.adjust(region_result$p_value, method = "BH")
interaction_result$q_value <- stats::p.adjust(interaction_result$p_value, method = "BH")

output_dir <- file.path(root, "results", "retina")
ensure_dir(output_dir)
write_csv_atomic(scores, file.path(output_dir, "retinal_signature_scores.csv"))
write_csv_atomic(stage_result, file.path(output_dir, "retinal_stage_contrasts.csv"))
write_csv_atomic(ordinal_result, file.path(output_dir, "retinal_ordinal_trends.csv"))
write_csv_atomic(region_result, file.path(output_dir, "retinal_region_effects.csv"))
write_csv_atomic(
  interaction_result,
  file.path(output_dir, "retinal_stage_region_interactions.csv")
)
write_csv_atomic(model_qc_result, file.path(output_dir, "retinal_model_qc.csv"))

cat(sprintf(
  "Retinal concordance complete: %d signatures, %d stage contrasts, %d FDR-significant stage rows.\n",
  length(unique(scores$signature_id)), nrow(stage_result),
  sum(stage_result$q_value < 0.05)
))
