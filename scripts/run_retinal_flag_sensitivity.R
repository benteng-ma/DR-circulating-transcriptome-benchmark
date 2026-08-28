#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()

required <- c("limma", "statmod")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

spec <- read_yaml_file(file.path(root, "config", "retina_signature_analysis.yaml"))
object <- readRDS(file.path(
  root, "data", "processed", "GSE160306_count_gene_expression.rds"
))
metadata <- object$sample_metadata
scores <- utils::read.csv(
  file.path(root, "results", "retina", "retinal_signature_scores.csv"),
  stringsAsFactors = FALSE
)
flags <- object$sample_qc$technical_flag_any[
  match(metadata$sample_id, object$sample_qc$sample_id)
]
if (anyNA(flags)) stop("Technical QC flags do not align with retinal metadata.")
metadata <- metadata[!flags, , drop = FALSE]

signature_ids <- unique(scores$signature_id)
score_matrix <- do.call(rbind, lapply(signature_ids, function(signature_id) {
  block <- scores[scores$signature_id == signature_id, , drop = FALSE]
  block$score_z[match(metadata$sample_id, block$sample_id)]
}))
rownames(score_matrix) <- signature_ids
colnames(score_matrix) <- metadata$sample_id
if (anyNA(score_matrix) || !all(is.finite(score_matrix))) {
  stop("Flag-exclusion retinal score matrix is incomplete.")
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
      excluded_flagged_samples = sum(flags),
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
additive <- fit_blocked(additive_design, "additive")
ordinal <- fit_blocked(ordinal_design, "ordinal")

stages <- unlist(spec$stage_levels)[-1]
stage_result <- extract_terms(
  additive, paste0("dr_stage", stages), paste0(stages, "_vs_CONTROL"), "contrast"
)
stage_counts <- as.data.frame(table(metadata$dr_stage), stringsAsFactors = FALSE)
names(stage_counts) <- c("stage", "sample_n")
stage_counts$donor_n <- vapply(stage_counts$stage, function(stage) {
  length(unique(metadata$donor_id[metadata$dr_stage == stage]))
}, integer(1))
stage_result$stage <- sub("_vs_CONTROL$", "", stage_result$contrast)
stage_result <- merge(stage_result, stage_counts, by = "stage", all.x = TRUE)
stage_result <- stage_result[, c(
  "signature_id", "contrast", "stage", "sample_n", "donor_n", "estimate_z",
  "std_error", "ci_low", "ci_high", "df_total", "t_value", "p_value",
  "q_value", "direction"
)]
region_result <- extract_terms(
  additive, "retinal_regionPeriphery", "Periphery_vs_Macula", "contrast"
)
ordinal_result <- extract_terms(
  ordinal, "stage_ordinal", "ordinal_stage_0_to_4", "trend"
)

all_stage <- utils::read.csv(
  file.path(root, "results", "retina", "retinal_duplicatecor_stage_contrasts.csv"),
  stringsAsFactors = FALSE
)
stage_comparison <- merge(
  all_stage[, c("signature_id", "contrast", "estimate_z", "q_value")],
  stage_result[, c(
    "signature_id", "contrast", "sample_n", "donor_n", "estimate_z", "q_value"
  )],
  by = c("signature_id", "contrast"), suffixes = c("_all", "_flag_exclusion")
)
stage_comparison$direction_stable <- sign(stage_comparison$estimate_z_all) ==
  sign(stage_comparison$estimate_z_flag_exclusion)
stage_comparison$fdr_supported_both <- stage_comparison$q_value_all < 0.05 &
  stage_comparison$q_value_flag_exclusion < 0.05 &
  stage_comparison$direction_stable
stage_comparison$fragility_note <- ifelse(
  grepl("^PDR_DME", stage_comparison$contrast),
  "highly fragile: only two PDR_DME macular samples remain", ""
)

all_ordinal <- utils::read.csv(
  file.path(root, "results", "retina", "retinal_duplicatecor_ordinal_trends.csv"),
  stringsAsFactors = FALSE
)
ordinal_comparison <- merge(
  all_ordinal[, c("signature_id", "trend", "estimate_z", "q_value")],
  ordinal_result[, c("signature_id", "trend", "estimate_z", "q_value")],
  by = c("signature_id", "trend"), suffixes = c("_all", "_flag_exclusion")
)
ordinal_comparison$direction_stable <- sign(ordinal_comparison$estimate_z_all) ==
  sign(ordinal_comparison$estimate_z_flag_exclusion)
ordinal_comparison$fdr_supported_both <- ordinal_comparison$q_value_all < 0.05 &
  ordinal_comparison$q_value_flag_exclusion < 0.05 &
  ordinal_comparison$direction_stable

stage_region_counts <- as.data.frame(
  table(metadata$dr_stage, metadata$retinal_region), stringsAsFactors = FALSE
)
names(stage_region_counts) <- c("stage", "retinal_region", "sample_n")
limitation <- data.frame(
  analysis = "stage_by_region_interaction",
  estimable = FALSE,
  reason = paste0(
    "Frozen-flag exclusion leaves ",
    stage_region_counts$sample_n[
      stage_region_counts$stage == "PDR_DME" &
        stage_region_counts$retinal_region == "Periphery"
    ],
    " PDR_DME-periphery samples; no simplified post-hoc interaction was fitted."
  ),
  stringsAsFactors = FALSE
)

output_dir <- file.path(root, "results", "retina")
write_csv_atomic(
  stage_result,
  file.path(output_dir, "retinal_flag_exclusion_stage_contrasts.csv")
)
write_csv_atomic(
  ordinal_result,
  file.path(output_dir, "retinal_flag_exclusion_ordinal_trends.csv")
)
write_csv_atomic(
  region_result,
  file.path(output_dir, "retinal_flag_exclusion_region_effects.csv")
)
write_csv_atomic(
  do.call(rbind, list(additive$qc, ordinal$qc)),
  file.path(output_dir, "retinal_flag_exclusion_qc.csv")
)
write_csv_atomic(
  stage_comparison,
  file.path(output_dir, "retinal_flag_exclusion_stage_comparison.csv")
)
write_csv_atomic(
  ordinal_comparison,
  file.path(output_dir, "retinal_flag_exclusion_ordinal_comparison.csv")
)
write_csv_atomic(
  stage_region_counts,
  file.path(output_dir, "retinal_flag_exclusion_stage_region_counts.csv")
)
write_csv_atomic(
  limitation,
  file.path(output_dir, "retinal_flag_exclusion_limitations.csv")
)

cat(sprintf(
  paste0(
    "Retinal frozen-flag sensitivity complete: %d samples/%d donors; ",
    "%d/%d stage rows retain direction and %d pass FDR in both subsets.\n"
  ),
  ncol(score_matrix), length(unique(metadata$donor_id)),
  sum(stage_comparison$direction_stable), nrow(stage_comparison),
  sum(stage_comparison$fdr_supported_both)
))
