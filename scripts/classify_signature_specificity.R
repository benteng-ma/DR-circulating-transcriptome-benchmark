#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()

rules <- read_yaml_file(file.path(root, "config", "specificity_rules.yaml"))
performance <- utils::read.csv(
  file.path(root, "results", "signatures", "benchmark_performance.csv"),
  stringsAsFactors = FALSE
)
random_controls <- utils::read.csv(
  file.path(root, "results", "signatures", "random_gene_set_summary.csv"),
  stringsAsFactors = FALSE
)
signatures <- utils::read.csv(
  file.path(root, "literature", "signatures.csv"), stringsAsFactors = FALSE
)

rows <- lapply(unique(signatures$signature_id), function(signature_id) {
  primary <- performance[
    performance$signature_id == signature_id &
      performance$evaluation_tier == "primary", , drop = FALSE
  ]
  secondary <- performance[
    performance$signature_id == signature_id &
      performance$evaluation_tier == "secondary", , drop = FALSE
  ]
  random <- random_controls[random_controls$signature_id == signature_id, , drop = FALSE]
  primary_supported <- primary$auroc_ci_low > 0.5
  health <- secondary[secondary$contrast_id == "DR_vs_HC", , drop = FALSE]
  complications <- secondary[
    secondary$contrast_id %in% c("DR_vs_DN", "DR_vs_DPN"), , drop = FALSE
  ]
  direction_sides <- sign(primary$auroc - 0.5)
  direction_instability <- nrow(primary) >= 2L &&
    any(direction_sides > 0) && any(direction_sides < 0) &&
    any(primary$auroc_ci_low > 0.5 | primary$auroc_ci_high < 0.5)
  health_supported <- any(health$auroc_ci_low > 0.5)
  complication_supported_dn <- any(
    complications$contrast_id == "DR_vs_DN" & complications$auroc_ci_low > 0.5
  )
  complication_supported_dpn <- any(
    complications$contrast_id == "DR_vs_DPN" & complications$auroc_ci_low > 0.5
  )
  observed_shared_complication <- any(complications$auroc <= 0.5)
  random_supported <- any(random$empirical_upper_tail_p < 0.05)
  valid_cutoff <- isTRUE(rules$valid_training_locked_cutoff_available)

  category <- if (direction_instability) {
    "unstable/non-transportable"
  } else if (health_supported && !any(primary_supported)) {
    "general diabetes signal"
  } else if (any(primary_supported) && random_supported && valid_cutoff &&
             complication_supported_dn && complication_supported_dpn) {
    "DR-specific candidate"
  } else if (any(primary_supported) && observed_shared_complication) {
    "shared microvascular-complication signal"
  } else {
    "insufficient evidence"
  }

  reason <- switch(
    category,
    "unstable/non-transportable" =
      "Eligible primary cohorts cross AUROC 0.5 and at least one interval excludes 0.5.",
    "general diabetes signal" =
      "Supported DR-vs-HC separation without supported DR-vs-DM_NO_DR separation.",
    "DR-specific candidate" =
      "All frozen discrimination, random-control, complication, and cutoff gates pass.",
    "shared microvascular-complication signal" =
      "Primary separation is supported but at least one observed complication contrast is <=0.5.",
    "insufficient evidence" =
      "Evidence is null, imprecise, single-small-cohort, or lacks the full specificity gates."
  )

  data.frame(
    signature_id = signature_id,
    signature_name = signatures$signature_name[match(signature_id, signatures$signature_id)],
    eligible_primary_cohorts = nrow(primary),
    primary_auroc_min = if (nrow(primary)) min(primary$auroc) else NA_real_,
    primary_auroc_max = if (nrow(primary)) max(primary$auroc) else NA_real_,
    primary_supported_any = any(primary_supported),
    health_control_supported = health_supported,
    dn_separation_supported = complication_supported_dn,
    dpn_separation_supported = complication_supported_dpn,
    matched_random_supported = random_supported,
    valid_locked_cutoff = valid_cutoff,
    direction_instability = direction_instability,
    specificity_category = category,
    classification_reason = reason,
    timing = "operationalized_after_numeric_results",
    stringsAsFactors = FALSE
  )
})

result <- do.call(rbind, rows)
result <- result[order(result$signature_id), ]
write_csv_atomic(
  result,
  file.path(root, "results", "signatures", "specificity_classification.csv")
)
cat("Specificity classifications:\n")
print(table(result$specificity_category))
