#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "manuscript_tables.R"))

read_csv <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

root <- project_root()
table_dir <- file.path(root, "results", "tables")
invisible(ensure_dir(table_dir))

signature_classes <- read_csv(file.path("results", "signatures", "specificity_classification.csv"))
signature_names <- stats::setNames(signature_classes$signature_name, signature_classes$signature_id)
cohorts <- read_csv(file.path("metadata", "cohort_manifest.csv"))
benchmark <- read_csv(file.path("results", "signatures", "benchmark_performance.csv"))
random_controls <- read_csv(file.path("results", "signatures", "random_gene_set_summary.csv"))

manifest_rows <- list()
add_table <- function(x, table_id, title, file_name, intended_location, source_files) {
  written <- write_manuscript_table(x, file_name, table_dir)
  manifest_rows[[length(manifest_rows) + 1L]] <<- data.frame(
    table_id = table_id,
    title = title,
    file_name = written$file_name,
    row_count = written$row_count,
    column_count = written$column_count,
    sha256 = written$sha256,
    intended_location = intended_location,
    source_files = paste(source_files, collapse = ";"),
    stringsAsFactors = FALSE
  )
  invisible(x)
}

# Main Table 1: cohort overview ------------------------------------------------
rna_qc <- read_csv(file.path("results", "qc", "rnaseq_sample_qc.csv"))
array_qc <- read_csv(file.path("results", "qc", "gse189005_rma_sample_qc.csv"))
array_qc$dataset_id <- "GSE189005"
flag_rows <- rbind(
  rna_qc[c("dataset_id", "sample_id", "technical_flag_any")],
  array_qc[c("dataset_id", "sample_id", "technical_flag_any")]
)
flag_summary <- do.call(rbind, lapply(split(flag_rows, flag_rows$dataset_id), function(z) {
  data.frame(
    dataset_id = z$dataset_id[1],
    technical_flags = sprintf("%d/%d (%.1f%%)", sum(z$technical_flag_any), nrow(z), 100 * mean(z$technical_flag_any)),
    stringsAsFactors = FALSE
  )
}))
table1 <- merge(cohorts, flag_summary, by = "dataset_id", all.x = TRUE, sort = FALSE)
table1 <- table1[match(cohorts$dataset_id, table1$dataset_id), ]
table1 <- data.frame(
  Dataset = table1$dataset_id,
  Biospecimen = table1$sample_type,
  Assay = table1$assay,
  `Locked role` = table1$locked_role,
  `Samples, n` = table1$observed_n,
  `Donors, n` = table1$observed_donors,
  `Harmonized groups` = table1$observed_groups,
  `Frozen technical flags` = table1$technical_flags,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
add_table(
  table1, "Table 1", "Cohorts, roles, and frozen technical-quality flags",
  "Table1_cohort_overview.csv", "Main manuscript",
  c("metadata/cohort_manifest.csv", "results/qc/rnaseq_sample_qc.csv", "results/qc/gse189005_rma_sample_qc.csv")
)

# Main Table 2: signature-level evidence summary ------------------------------
published_genes <- read_csv(file.path("literature", "signatures.csv"))
gene_counts <- aggregate(gene_symbol ~ signature_id, published_genes, function(x) length(unique(x)))
names(gene_counts)[2] <- "gene_n"
primary <- benchmark[benchmark$evaluation_tier == "primary", ]
primary_random <- merge(
  primary,
  random_controls[c("dataset_id", "signature_id", "empirical_upper_tail_p")],
  by = c("dataset_id", "signature_id"), all.x = TRUE, sort = FALSE
)
signature_summary <- do.call(rbind, lapply(signature_classes$signature_id, function(id) {
  z <- primary_random[primary_random$signature_id == id, ]
  data.frame(
    signature_id = id,
    primary_cohorts = paste(unique(z$dataset_id), collapse = "; "),
    primary_evaluations = nrow(z),
    concordant_evaluations = sum(z$observed_direction == "concordant_higher_in_DR"),
    primary_auroc_range = if (nrow(z)) sprintf("%.3f to %.3f", min(z$auroc), max(z$auroc)) else NA_character_,
    best_random_p = if (nrow(z)) min(z$empirical_upper_tail_p) else NA_real_,
    stringsAsFactors = FALSE
  )
}))
table2 <- merge(signature_classes, gene_counts, by = "signature_id", sort = FALSE)
table2 <- merge(table2, signature_summary, by = "signature_id", sort = FALSE)
table2 <- table2[match(signature_classes$signature_id, table2$signature_id), ]
table2 <- data.frame(
  Signature = table2$signature_name,
  `Genes, n` = table2$gene_n,
  `Independent primary cohorts` = table2$primary_cohorts,
  `Concordant / primary evaluations` = sprintf("%d/%d", table2$concordant_evaluations, table2$primary_evaluations),
  `Primary AUROC range` = table2$primary_auroc_range,
  `Best matched-random empirical P` = formatC(table2$best_random_p, format = "f", digits = 3),
  `Final evidence category` = table2$specificity_category,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
add_table(
  table2, "Table 2", "Published-signature transportability and final evidence category",
  "Table2_signature_evidence_summary.csv", "Main manuscript",
  c("literature/signatures.csv", "results/signatures/benchmark_performance.csv", "results/signatures/random_gene_set_summary.csv", "results/signatures/specificity_classification.csv")
)

# Main Table 3: pathway benchmark and sensitivity variants -------------------
algorithm_perf <- read_csv(file.path("results", "pathway", "nested_algorithm_performance.csv"))
algorithm_labels <- c(
  simple_unpenalized_pathway_score = "Simple pathway score",
  ridge_logistic = "Ridge logistic",
  elastic_net_logistic = "Elastic-net logistic"
)
internal_rows <- data.frame(
  Setting = "Discovery repeated nested CV",
  Dataset = "GSE221521",
  Model = unname(algorithm_labels[algorithm_perf$algorithm]),
  `DR, n` = 69,
  `Comparator, n` = 74,
  `AUROC (95% CI)` = format_estimate_ci(
    algorithm_perf$aggregate_oof_auroc,
    algorithm_perf$aggregate_oof_auroc_ci_low,
    algorithm_perf$aggregate_oof_auroc_ci_high
  ),
  Interpretation = ifelse(algorithm_perf$selected, "Selected algorithm", "Candidate algorithm"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
external <- read_csv(file.path("results", "pathway", "external_performance.csv"))
external <- external[external$contrast == "DR_vs_DM_NO_DR", ]
external_rows <- data.frame(
  Setting = "Locked external evaluation",
  Dataset = external$dataset_id,
  Model = "Primary locked ridge",
  `DR, n` = external$positive_n,
  `Comparator, n` = external$negative_n,
  `AUROC (95% CI)` = format_estimate_ci(external$auroc, external$auroc_ci_low, external$auroc_ci_high),
  Interpretation = ifelse(external$dataset_id == "GSE189005", "Primary external cohort", "Small-sample stress test"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
variant_external <- read_csv(file.path("results", "sensitivity", "pathway_variant_external_performance.csv"))
variant_rows <- data.frame(
  Setting = "External sensitivity analysis",
  Dataset = variant_external$dataset_id,
  Model = ifelse(variant_external$variant == "hallmark_only_all_samples", "Hallmark-only ridge", "Frozen-flag-exclusion ridge"),
  `DR, n` = variant_external$positive_n,
  `Comparator, n` = variant_external$negative_n,
  `AUROC (95% CI)` = format_estimate_ci(variant_external$auroc, variant_external$auroc_ci_low, variant_external$auroc_ci_high),
  Interpretation = "Sensitivity only; cannot replace primary model",
  check.names = FALSE,
  stringsAsFactors = FALSE
)
table3 <- rbind(internal_rows, external_rows, variant_rows)
add_table(
  table3, "Table 3", "Pathway-model internal performance, external evaluation, and model variants",
  "Table3_pathway_benchmark.csv", "Main manuscript or condensed supplement",
  c("results/pathway/nested_algorithm_performance.csv", "results/pathway/external_performance.csv", "results/sensitivity/pathway_variant_external_performance.csv")
)

# Supplementary tables --------------------------------------------------------
s1 <- published_genes
add_table(s1, "Table S1", "Verified published signature definitions", "TableS1_signature_definitions.csv", "Supplement", c("literature/signatures.csv"))

s2 <- read_csv(file.path("literature", "signature_dataset_lineage.csv"))
s2$signature_name <- unname(signature_names[s2$signature_id])
add_table(s2, "Table S2", "Signature-by-dataset lineage audit", "TableS2_signature_lineage.csv", "Supplement", c("literature/signature_dataset_lineage.csv"))

s3 <- primary_random
s3$signature_name <- unname(signature_names[s3$signature_id])
add_table(s3, "Table S3", "All primary published-signature evaluations", "TableS3_primary_signature_performance.csv", "Supplement", c("results/signatures/benchmark_performance.csv", "results/signatures/random_gene_set_summary.csv"))

s4 <- benchmark[benchmark$evaluation_tier == "secondary", ]
s4$signature_name <- unname(signature_names[s4$signature_id])
add_table(s4, "Table S4", "All prespecified secondary signature evaluations", "TableS4_secondary_signature_performance.csv", "Supplement", c("results/signatures/benchmark_performance.csv"))

add_table(random_controls, "Table S5", "Expression-matched random-gene-set controls", "TableS5_random_gene_controls.csv", "Supplement", c("results/signatures/random_gene_set_summary.csv"))

s6 <- read_csv(file.path("results", "signatures", "benchmark_sensitivity.csv"))
s6$signature_name <- unname(signature_names[s6$signature_id])
add_table(s6, "Table S6", "Published-signature technical sensitivities", "TableS6_signature_sensitivity.csv", "Supplement", c("results/signatures/benchmark_sensitivity.csv"))

add_table(signature_classes, "Table S7", "Operational specificity classification", "TableS7_specificity_classification.csv", "Supplement", c("results/signatures/specificity_classification.csv"))

ret_mixed <- read_csv(file.path("results", "retina", "retinal_ordinal_trends.csv"))
ret_mixed <- data.frame(
  model = "Mixed model: all samples", signature_id = ret_mixed$signature_id,
  estimate_z_per_stage = ret_mixed$estimate_z_per_stage, ci_low = ret_mixed$ci_low,
  ci_high = ret_mixed$ci_high, p_value = ret_mixed$p_value, q_value = ret_mixed$q_value,
  stringsAsFactors = FALSE
)
ret_dup <- read_csv(file.path("results", "retina", "retinal_duplicatecor_ordinal_trends.csv"))
ret_dup <- data.frame(
  model = "Duplicate correlation: all samples", signature_id = ret_dup$signature_id,
  estimate_z_per_stage = ret_dup$estimate_z, ci_low = ret_dup$ci_low,
  ci_high = ret_dup$ci_high, p_value = ret_dup$p_value, q_value = ret_dup$q_value,
  stringsAsFactors = FALSE
)
ret_flag <- read_csv(file.path("results", "retina", "retinal_flag_exclusion_ordinal_trends.csv"))
ret_flag <- data.frame(
  model = "Duplicate correlation: flags excluded", signature_id = ret_flag$signature_id,
  estimate_z_per_stage = ret_flag$estimate_z, ci_low = ret_flag$ci_low,
  ci_high = ret_flag$ci_high, p_value = ret_flag$p_value, q_value = ret_flag$q_value,
  stringsAsFactors = FALSE
)
s8 <- rbind(ret_mixed, ret_dup, ret_flag)
s8$signature_name <- unname(signature_names[s8$signature_id])
add_table(s8, "Table S8", "Donor-aware retinal ordinal-trend models", "TableS8_retinal_ordinal_models.csv", "Supplement", c("results/retina/retinal_ordinal_trends.csv", "results/retina/retinal_duplicatecor_ordinal_trends.csv", "results/retina/retinal_flag_exclusion_ordinal_trends.csv"))

s9 <- read_csv(file.path("results", "retina", "retinal_model_sensitivity_summary.csv"))
s9$signature_name <- unname(signature_names[s9$signature_id])
add_table(s9, "Table S9", "Retinal categorical-stage model sensitivity", "TableS9_retinal_stage_sensitivity.csv", "Supplement", c("results/retina/retinal_model_sensitivity_summary.csv"))

s10 <- read_csv(file.path("results", "retina", "retinal_region_effects.csv"))
s10$signature_name <- unname(signature_names[s10$signature_id])
add_table(s10, "Table S10", "Adjusted retinal-region effects", "TableS10_retinal_region_effects.csv", "Supplement", c("results/retina/retinal_region_effects.csv"))

add_table(read_csv(file.path("results", "pathway", "pathway_coverage.csv")), "Table S11", "Outcome-blind pathway coverage audit", "TableS11_pathway_coverage.csv", "Supplement", c("results/pathway/pathway_coverage.csv"))
add_table(algorithm_perf, "Table S12", "Repeated nested-CV algorithm comparison", "TableS12_nested_algorithm_performance.csv", "Supplement", c("results/pathway/nested_algorithm_performance.csv"))
add_table(read_csv(file.path("results", "pathway", "external_performance.csv")), "Table S13", "Locked pathway-model external performance", "TableS13_pathway_external_performance.csv", "Supplement", c("results/pathway/external_performance.csv"))
add_table(read_csv(file.path("results", "pathway", "external_fixed_cutoff_confusion.csv")), "Table S14", "Locked-cutoff external confusion matrices", "TableS14_locked_cutoff_confusion.csv", "Supplement", c("results/pathway/external_fixed_cutoff_confusion.csv"))
add_table(read_csv(file.path("results", "pathway", "consensus_gates.csv")), "Table S15", "Final pathway-model consensus gates", "TableS15_pathway_consensus_gates.csv", "Supplement", c("results/pathway/consensus_gates.csv"))
add_table(read_csv(file.path("results", "sensitivity", "pathway_variant_summary.csv")), "Table S16", "Complete pathway-model sensitivity variants", "TableS16_pathway_variant_summary.csv", "Supplement", c("results/sensitivity/pathway_variant_summary.csv"))
add_table(read_csv(file.path("results", "sensitivity", "pathway_label_permutation_summary.csv")), "Table S17", "Nested pathway label-permutation audit", "TableS17_pathway_label_permutation.csv", "Supplement", c("results/sensitivity/pathway_label_permutation_summary.csv"))
add_table(read_csv(file.path("results", "sensitivity", "gse189005_duration_strata.csv")), "Table S18", "GSE189005 diabetes-duration sensitivity", "TableS18_duration_strata.csv", "Supplement", c("results/sensitivity/gse189005_duration_strata.csv"))

manifest <- do.call(rbind, manifest_rows)
write_csv_atomic(manifest, file.path(table_dir, "manuscript_table_manifest.csv"))

# Registry of exact numeric claims used for manuscript consistency checks -----
gse221 <- primary[primary$dataset_id == "GSE221521", ]
gse189 <- primary[primary$dataset_id == "GSE189005", ]
green_flag <- ret_flag[ret_flag$signature_id == "SIG_P421_GREEN4", ]
path_summary <- read_csv(file.path("results", "pathway", "final_model_summary.csv"))
gates <- read_csv(file.path("results", "pathway", "consensus_gates.csv"))
perm <- read_csv(file.path("results", "sensitivity", "pathway_label_permutation_summary.csv"))
variants <- read_csv(file.path("results", "sensitivity", "pathway_variant_summary.csv"))

claims <- data.frame(
  claim_id = c(
    "total_samples", "published_signatures", "primary_evaluations", "primary_concordant",
    "primary_reversed", "random_supported", "gse221_auroc", "gse221_ci_low", "gse221_ci_high",
    "gse189_auroc_min", "gse189_auroc_max", "green_flag_estimate", "green_flag_ci_low",
    "green_flag_ci_high", "green_flag_q", "ridge_oof_auroc", "gse189_pathway_auroc",
    "gse185_pathway_auroc", "active_pathways", "consensus_gates_passed", "permutation_p",
    "hallmark_variant_gse189", "flag_variant_gse189"
  ),
  manuscript_section = c(
    rep("Cohorts and lineage", 2), rep("Signature transportability", 9),
    rep("Retinal concordance", 4), rep("Pathway benchmark", 8)
  ),
  source_table = c(
    "metadata/cohort_manifest.csv", "results/signatures/specificity_classification.csv",
    rep("results/signatures/benchmark_performance.csv", 3),
    "results/signatures/random_gene_set_summary.csv",
    rep("results/signatures/benchmark_performance.csv", 5),
    rep("results/retina/retinal_flag_exclusion_ordinal_trends.csv", 4),
    "results/pathway/nested_algorithm_performance.csv", "results/pathway/external_performance.csv",
    "results/pathway/external_performance.csv", "results/pathway/final_model_summary.csv",
    "results/pathway/consensus_gates.csv", "results/sensitivity/pathway_label_permutation_summary.csv",
    "results/sensitivity/pathway_variant_external_performance.csv", "results/sensitivity/pathway_variant_external_performance.csv"
  ),
  value_raw = c(
    sum(cohorts$observed_n), nrow(signature_classes), nrow(primary),
    sum(primary$observed_direction == "concordant_higher_in_DR"),
    sum(primary$observed_direction == "reversed_lower_in_DR"),
    sum(random_controls$empirical_upper_tail_p < 0.05),
    gse221$auroc, gse221$auroc_ci_low, gse221$auroc_ci_high,
    min(gse189$auroc), max(gse189$auroc), green_flag$estimate_z_per_stage,
    green_flag$ci_low, green_flag$ci_high, green_flag$q_value,
    algorithm_perf$aggregate_oof_auroc[algorithm_perf$selected],
    external$auroc[external$dataset_id == "GSE189005"],
    external$auroc[external$dataset_id == "GSE185011"],
    path_summary$active_pathway_n, sum(gates$pass), perm$empirical_p_upper,
    variant_external$auroc[variant_external$variant == "hallmark_only_all_samples" & variant_external$dataset_id == "GSE189005"],
    variant_external$auroc[variant_external$variant == "all_resources_exclude_frozen_flags" & variant_external$dataset_id == "GSE189005"]
  ),
  stringsAsFactors = FALSE
)
claims$value_formatted <- ifelse(
  claims$claim_id %in% c("total_samples", "published_signatures", "primary_evaluations", "primary_concordant", "primary_reversed", "random_supported", "active_pathways", "consensus_gates_passed"),
  formatC(claims$value_raw, format = "f", digits = 0),
  ifelse(claims$claim_id %in% c("green_flag_q", "permutation_p"), formatC(claims$value_raw, format = "f", digits = 5), formatC(claims$value_raw, format = "f", digits = 3))
)
write_csv_atomic(claims, file.path(table_dir, "manuscript_numeric_claims.csv"))

cat(sprintf("Created %d manuscript tables (%d main; %d supplementary) and %d numeric claims.\n",
            nrow(manifest), sum(manifest$intended_location != "Supplement"),
            sum(manifest$intended_location == "Supplement"), nrow(claims)))
