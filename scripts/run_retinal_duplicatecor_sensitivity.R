#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()

required <- c("limma", "statmod")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

spec <- read_yaml_file(file.path(root, "config", "retina_signature_analysis.yaml"))
metadata <- utils::read.csv(
  file.path(root, "metadata", "sample_metadata.csv"), stringsAsFactors = FALSE
)
metadata <- metadata[metadata$dataset_id == spec$dataset_id, , drop = FALSE]
scores <- utils::read.csv(
  file.path(root, "results", "retina", "retinal_signature_scores.csv"),
  stringsAsFactors = FALSE
)
signature_ids <- unique(scores$signature_id)
score_matrix <- do.call(rbind, lapply(signature_ids, function(signature_id) {
  block <- scores[scores$signature_id == signature_id, , drop = FALSE]
  block$score_z[match(metadata$sample_id, block$sample_id)]
}))
rownames(score_matrix) <- signature_ids
colnames(score_matrix) <- metadata$sample_id
if (anyNA(score_matrix) || !all(is.finite(score_matrix))) stop("Retinal score matrix is incomplete.")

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

fit_blocked <- function(design, model_type) {
  correlation <- limma::duplicateCorrelation(
    score_matrix, design = design, block = metadata$donor_id
  )
  fit <- limma::lmFit(
    score_matrix, design = design, block = metadata$donor_id,
    correlation = correlation$consensus.correlation
  )
  fit <- limma::eBayes(fit, robust = TRUE)
  list(
    fit = fit,
    qc = data.frame(
      model_type = model_type,
      n_signatures = nrow(score_matrix),
      n_samples = ncol(score_matrix),
      n_donors = length(unique(metadata$donor_id)),
      consensus_correlation = correlation$consensus.correlation,
      stringsAsFactors = FALSE
    )
  )
}

extract_terms <- function(fitted, terms, labels, value_name) {
  fit <- fitted$fit
  rows <- lapply(seq_along(terms), function(j) {
    term <- terms[[j]]
    if (!term %in% colnames(fit$coefficients)) stop("Missing limma term: ", term)
    data.frame(
      signature_id = rownames(fit$coefficients),
      label = labels[[j]],
      estimate_z = fit$coefficients[, term],
      std_error = fit$stdev.unscaled[, term] * sqrt(fit$s2.post),
      df_total = fit$df.total,
      t_value = fit$t[, term],
      p_value = fit$p.value[, term],
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, rows)
  names(result)[names(result) == "label"] <- value_name
  critical <- stats::qt(0.975, result$df_total)
  result$ci_low <- result$estimate_z - critical * result$std_error
  result$ci_high <- result$estimate_z + critical * result$std_error
  result$q_value <- stats::p.adjust(result$p_value, method = "BH")
  result$direction <- ifelse(result$estimate_z > 0, "concordant", "discordant")
  result
}

additive_design <- stats::model.matrix(
  ~ dr_stage + retinal_region + age_z + sex + rin_z + pmi_z, data = metadata
)
ordinal_design <- stats::model.matrix(
  ~ stage_ordinal + retinal_region + age_z + sex + rin_z + pmi_z, data = metadata
)
interaction_design <- stats::model.matrix(
  ~ dr_stage * retinal_region + age_z + sex + rin_z + pmi_z, data = metadata
)

additive <- fit_blocked(additive_design, "additive")
ordinal <- fit_blocked(ordinal_design, "ordinal")
interaction <- fit_blocked(interaction_design, "interaction")
stages <- unlist(spec$stage_levels)[-1]
stage_result <- extract_terms(
  additive, paste0("dr_stage", stages), paste0(stages, "_vs_CONTROL"), "contrast"
)
region_result <- extract_terms(
  additive, "retinal_regionPeriphery", "Periphery_vs_Macula", "contrast"
)
ordinal_result <- extract_terms(
  ordinal, "stage_ordinal", "ordinal_stage_0_to_4", "trend"
)
interaction_terms <- paste0("dr_stage", stages, ":retinal_regionPeriphery")
interaction_result <- extract_terms(
  interaction, interaction_terms, paste0(stages, "_x_Periphery"), "interaction"
)

primary_stage <- utils::read.csv(
  file.path(root, "results", "retina", "retinal_stage_contrasts.csv"),
  stringsAsFactors = FALSE
)
comparison <- merge(
  primary_stage[, c("signature_id", "contrast", "estimate_z", "q_value")],
  stage_result[, c("signature_id", "contrast", "estimate_z", "q_value")],
  by = c("signature_id", "contrast"), suffixes = c("_mixed", "_duplicatecor")
)
comparison$direction_stable <- sign(comparison$estimate_z_mixed) ==
  sign(comparison$estimate_z_duplicatecor)
comparison$fdr_supported_both <- comparison$q_value_mixed < 0.05 &
  comparison$q_value_duplicatecor < 0.05 & comparison$direction_stable

output_dir <- file.path(root, "results", "retina")
write_csv_atomic(
  stage_result,
  file.path(output_dir, "retinal_duplicatecor_stage_contrasts.csv")
)
write_csv_atomic(
  ordinal_result,
  file.path(output_dir, "retinal_duplicatecor_ordinal_trends.csv")
)
write_csv_atomic(
  region_result,
  file.path(output_dir, "retinal_duplicatecor_region_effects.csv")
)
write_csv_atomic(
  interaction_result,
  file.path(output_dir, "retinal_duplicatecor_stage_region_interactions.csv")
)
write_csv_atomic(
  do.call(rbind, list(additive$qc, ordinal$qc, interaction$qc)),
  file.path(output_dir, "retinal_duplicatecor_qc.csv")
)
write_csv_atomic(
  comparison,
  file.path(output_dir, "retinal_model_sensitivity_summary.csv")
)

cat(sprintf(
  "Retinal duplicateCorrelation sensitivity complete: %d/%d stage rows retain direction; %d pass FDR in both models.\n",
  sum(comparison$direction_stable), nrow(comparison),
  sum(comparison$fdr_supported_both)
))
