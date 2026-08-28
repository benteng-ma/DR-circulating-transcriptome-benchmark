#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "benchmark_metrics.R"))
source(file.path("R", "nested_cv_model.R"))
root <- project_root()

required <- c("glmnet")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

spec <- read_yaml_file(file.path(root, "config", "phase7_sensitivity.yaml"))
model_spec <- read_yaml_file(file.path(root, "config", "pathway_model.yaml"))
pathway_scores <- utils::read.csv(
  file.path(root, "results", "pathway", "pathway_scores.csv"),
  stringsAsFactors = FALSE
)
pathway_catalog <- utils::read.csv(
  file.path(root, "results", "pathway", "pathway_catalog.csv"),
  stringsAsFactors = FALSE
)
pathway_coverage <- utils::read.csv(
  file.path(root, "results", "pathway", "pathway_coverage.csv"),
  stringsAsFactors = FALSE
)

score_matrix <- function(dataset_id) {
  block <- pathway_scores[pathway_scores$dataset_id == dataset_id, , drop = FALSE]
  matrix <- stats::xtabs(score ~ sample_id + pathway_id, data = block)
  as.matrix(matrix)
}

objects <- list(
  GSE221521 = readRDS(file.path(
    root, "data", "processed", "GSE221521_count_gene_expression.rds"
  )),
  GSE189005 = readRDS(file.path(
    root, "data", "processed", "GSE189005_rma_gene_expression.rds"
  )),
  GSE185011 = readRDS(file.path(
    root, "data", "processed", "GSE185011_fpkm_gene_expression.rds"
  ))
)
score_matrices <- lapply(names(objects), score_matrix)
names(score_matrices) <- names(objects)

discovery_metadata_all <- objects$GSE221521$sample_metadata
discovery_metadata_all <- discovery_metadata_all[
  discovery_metadata_all$group_harmonized %in% c("DR", "DM_NO_DR"), ,
  drop = FALSE
]
discovery_flags <- objects$GSE221521$sample_qc$technical_flag_any[
  match(discovery_metadata_all$sample_id, objects$GSE221521$sample_qc$sample_id)
]
if (anyNA(discovery_flags)) stop("Discovery flags do not align.")

lambda_grid <- exp(seq(
  log(model_spec$nested_cv$lambda_grid_max),
  log(model_spec$nested_cv$lambda_grid_min),
  length.out = model_spec$nested_cv$lambda_grid_points
))

run_pathway_variant <- function(variant_name, pathway_ids, sample_keep) {
  metadata <- discovery_metadata_all[sample_keep, , drop = FALSE]
  x_all <- score_matrices$GSE221521[
    metadata$sample_id, pathway_ids, drop = FALSE
  ]
  y_all <- as.integer(metadata$group_harmonized == "DR")
  outer <- make_stratified_folds(
    metadata$sample_id, metadata$group_harmonized,
    v = model_spec$nested_cv$outer_folds,
    repeats = model_spec$nested_cv$outer_repeats,
    seed = model_spec$nested_cv$seed
  )
  prediction_rows <- list()
  repeat_rows <- list()
  p_index <- 0L
  for (repeat_id in seq_len(model_spec$nested_cv$outer_repeats)) {
    for (fold_id in seq_len(model_spec$nested_cv$outer_folds)) {
      assignment <- outer[
        outer$repeat_id == repeat_id & outer$fold_id == fold_id, , drop = FALSE
      ]
      assessment <- metadata$sample_id %in% assignment$id[assignment$assessment]
      training <- !assessment
      prepared <- prepare_pathway_features(
        x_all[training, , drop = FALSE], x_all[assessment, , drop = FALSE],
        model_spec$feature_processing$correlation_threshold
      )
      inner_seed <- as.integer(
        model_spec$nested_cv$seed + repeat_id * 100L + fold_id
      )
      tuning_list <- list(
        simple_unpenalized_pathway_score = tune_simple_pathway(
          x_all[training, , drop = FALSE], y_all[training],
          metadata$sample_id[training],
          unlist(model_spec$nested_cv$simple_top_k_grid),
          model_spec$nested_cv$inner_folds, inner_seed,
          model_spec$feature_processing$correlation_threshold
        ),
        ridge_logistic = tune_glmnet_pathway(
          x_all[training, , drop = FALSE], y_all[training],
          metadata$sample_id[training], 0, lambda_grid,
          model_spec$nested_cv$inner_folds, inner_seed,
          model_spec$feature_processing$correlation_threshold
        ),
        elastic_net_logistic = tune_glmnet_pathway(
          x_all[training, , drop = FALSE], y_all[training],
          metadata$sample_id[training],
          unlist(model_spec$nested_cv$elastic_alpha_grid), lambda_grid,
          model_spec$nested_cv$inner_folds, inner_seed,
          model_spec$feature_processing$correlation_threshold
        )
      )
      for (algorithm in names(tuning_list)) {
        fit <- fit_locked_pathway_algorithm(
          algorithm, prepared, y_all[training], tuning_list[[algorithm]]
        )
        p_index <- p_index + 1L
        prediction_rows[[p_index]] <- data.frame(
          variant = variant_name, algorithm = algorithm,
          repeat_id = repeat_id, fold_id = fold_id,
          sample_id = metadata$sample_id[assessment],
          truth = metadata$group_harmonized[assessment],
          probability = fit$probability, stringsAsFactors = FALSE
        )
      }
    }
  }
  predictions <- do.call(rbind, prediction_rows)
  r_index <- 0L
  for (algorithm in unique(predictions$algorithm)) {
    for (repeat_id in seq_len(model_spec$nested_cv$outer_repeats)) {
      block <- predictions[
        predictions$algorithm == algorithm & predictions$repeat_id == repeat_id,
        , drop = FALSE
      ]
      r_index <- r_index + 1L
      repeat_rows[[r_index]] <- data.frame(
        variant = variant_name, algorithm = algorithm, repeat_id = repeat_id,
        auroc = binary_auc(block$truth, block$probability, "DR"),
        stringsAsFactors = FALSE
      )
    }
  }
  repeat_performance <- do.call(rbind, repeat_rows)
  selected <- choose_pathway_algorithm(
    repeat_performance, tolerance = spec$algorithm_tolerance
  )$selected
  selected_prediction <- predictions[predictions$algorithm == selected, ]
  selected_prediction <- aggregate(
    probability ~ sample_id + truth, selected_prediction, mean
  )
  discovery_ci <- bootstrap_metric_ci(
    selected_prediction$truth, selected_prediction$probability, "DR",
    binary_auc, 2000, as.integer(model_spec$nested_cv$seed + nrow(metadata))
  )

  final_prepared <- prepare_pathway_features(
    x_all, x_all, model_spec$feature_processing$correlation_threshold
  )
  final_seed <- as.integer(model_spec$nested_cv$seed + 900000L)
  if (selected == "simple_unpenalized_pathway_score") {
    tuning <- tune_simple_pathway(
      x_all, y_all, metadata$sample_id,
      unlist(model_spec$nested_cv$simple_top_k_grid),
      model_spec$nested_cv$inner_folds, final_seed,
      model_spec$feature_processing$correlation_threshold
    )
  } else {
    alphas <- if (selected == "ridge_logistic") 0 else
      unlist(model_spec$nested_cv$elastic_alpha_grid)
    tuning <- tune_glmnet_pathway(
      x_all, y_all, metadata$sample_id, alphas, lambda_grid,
      model_spec$nested_cv$inner_folds, final_seed,
      model_spec$feature_processing$correlation_threshold
    )
  }
  final_fit <- fit_locked_pathway_algorithm(selected, final_prepared, y_all, tuning)
  locked <- list(
    prepared = final_prepared[c("retained", "center", "scale")],
    model = final_fit$fit, tuning = tuning
  )

  external_rows <- list()
  for (dataset_id in c("GSE189005", "GSE185011")) {
    external_metadata <- objects[[dataset_id]]$sample_metadata
    keep <- external_metadata$group_harmonized %in% c("DR", "DM_NO_DR")
    external_metadata <- external_metadata[keep, , drop = FALSE]
    external_x <- score_matrices[[dataset_id]][
      external_metadata$sample_id, pathway_ids, drop = FALSE
    ]
    probability <- predict_locked_pathway_algorithm(
      selected, locked, external_x, "response"
    )
    ci <- bootstrap_metric_ci(
      external_metadata$group_harmonized, probability, "DR", binary_auc,
      2000, as.integer(model_spec$nested_cv$seed + match(dataset_id, names(objects)) + 700000L)
    )
    external_rows[[dataset_id]] <- data.frame(
      variant = variant_name, dataset_id = dataset_id,
      algorithm = selected,
      positive_n = sum(external_metadata$group_harmonized == "DR"),
      negative_n = sum(external_metadata$group_harmonized == "DM_NO_DR"),
      auroc = binary_auc(external_metadata$group_harmonized, probability, "DR"),
      auroc_ci_low = ci[[1]], auroc_ci_high = ci[[2]],
      stringsAsFactors = FALSE
    )
  }
  list(
    summary = data.frame(
      variant = variant_name, discovery_n = nrow(metadata),
      dr_n = sum(y_all == 1), dm_no_dr_n = sum(y_all == 0),
      input_pathway_n = length(pathway_ids),
      selected_algorithm = selected,
      retained_pathway_n = length(final_prepared$retained),
      active_pathway_n = length(final_fit$active),
      aggregate_oof_auroc = binary_auc(
        selected_prediction$truth, selected_prediction$probability, "DR"
      ),
      aggregate_oof_ci_low = discovery_ci[[1]],
      aggregate_oof_ci_high = discovery_ci[[2]],
      interpretation = "sensitivity_only_not_primary_replacement",
      stringsAsFactors = FALSE
    ),
    repeats = repeat_performance,
    external = do.call(rbind, external_rows)
  )
}

eligible_pathways <- sort(unique(pathway_coverage$pathway_id[pathway_coverage$eligible]))
hallmark_pathways <- sort(intersect(
  eligible_pathways,
  unique(pathway_catalog$pathway_id[pathway_catalog$source == "HALLMARK"])
))
variant_results <- list(
  hallmark_only_all_samples = run_pathway_variant(
    "hallmark_only_all_samples", hallmark_pathways,
    rep(TRUE, nrow(discovery_metadata_all))
  ),
  all_resources_exclude_frozen_flags = run_pathway_variant(
    "all_resources_exclude_frozen_flags", eligible_pathways, !discovery_flags
  )
)
variant_summary <- do.call(rbind, lapply(variant_results, `[[`, "summary"))
variant_repeats <- do.call(rbind, lapply(variant_results, `[[`, "repeats"))
variant_external <- do.call(rbind, lapply(variant_results, `[[`, "external"))

# Limited ridge-only label-permutation audit using one fully nested 5-fold run.
primary_repeat <- utils::read.csv(
  file.path(root, "results", "pathway", "nested_repeat_performance.csv"),
  stringsAsFactors = FALSE
)
observed_auc <- primary_repeat$auroc[
  primary_repeat$algorithm == spec$label_permutation$algorithm &
    primary_repeat$repeat_id == 1
][[1]]
permutation_x <- score_matrices$GSE221521[
  discovery_metadata_all$sample_id, eligible_pathways, drop = FALSE
]
permutation_truth <- discovery_metadata_all$group_harmonized
permutation_rows <- vector("list", spec$label_permutation$permutations)
for (permutation_id in seq_len(spec$label_permutation$permutations)) {
  set.seed(as.integer(model_spec$nested_cv$seed + 2000000L + permutation_id))
  permuted_truth <- sample(permutation_truth, replace = FALSE)
  permuted_y <- as.integer(permuted_truth == "DR")
  outer <- make_stratified_folds(
    discovery_metadata_all$sample_id, permuted_truth,
    v = spec$label_permutation$outer_folds, repeats = 1,
    seed = as.integer(model_spec$nested_cv$seed + 3000000L + permutation_id)
  )
  probability <- rep(NA_real_, nrow(permutation_x))
  for (fold_id in seq_len(spec$label_permutation$outer_folds)) {
    assignment <- outer[outer$fold_id == fold_id, , drop = FALSE]
    assessment <- discovery_metadata_all$sample_id %in%
      assignment$id[assignment$assessment]
    training <- !assessment
    prepared <- prepare_pathway_features(
      permutation_x[training, , drop = FALSE],
      permutation_x[assessment, , drop = FALSE],
      model_spec$feature_processing$correlation_threshold
    )
    tuning <- tune_glmnet_pathway(
      permutation_x[training, , drop = FALSE], permuted_y[training],
      discovery_metadata_all$sample_id[training], 0, lambda_grid,
      spec$label_permutation$inner_folds,
      as.integer(model_spec$nested_cv$seed + permutation_id * 100L + fold_id),
      model_spec$feature_processing$correlation_threshold
    )
    fit <- fit_locked_pathway_algorithm(
      "ridge_logistic", prepared, permuted_y[training], tuning
    )
    probability[assessment] <- fit$probability
  }
  permutation_rows[[permutation_id]] <- data.frame(
    permutation_id = permutation_id,
    null_auroc = binary_auc(permuted_truth, probability, "DR"),
    stringsAsFactors = FALSE
  )
}
permutation_results <- do.call(rbind, permutation_rows)
permutation_summary <- data.frame(
  algorithm = "ridge_logistic", outer_repeats = 1,
  observed_first_repeat_auroc = observed_auc,
  permutations = nrow(permutation_results),
  null_mean = mean(permutation_results$null_auroc),
  null_sd = stats::sd(permutation_results$null_auroc),
  null_q95 = stats::quantile(permutation_results$null_auroc, .95, names = FALSE),
  empirical_p_upper = (
    1 + sum(permutation_results$null_auroc >= observed_auc)
  ) / (1 + nrow(permutation_results)),
  interpretation = "limited_ridge_only_single_repeat_nested_permutation_audit",
  stringsAsFactors = FALSE
)

# GSE189005 duration-stratified sensitivity for all primary-eligible signatures.
signature_scores <- utils::read.csv(
  file.path(root, "results", "signatures", "signature_scores.csv"),
  stringsAsFactors = FALSE
)
benchmark <- utils::read.csv(
  file.path(root, "results", "signatures", "benchmark_performance.csv"),
  stringsAsFactors = FALSE
)
duration_metadata <- objects$GSE189005$sample_metadata
duration_metadata <- duration_metadata[
  duration_metadata$group_harmonized %in% c("DR", "DM_NO_DR"), , drop = FALSE
]
duration_signatures <- unique(benchmark$signature_id[
  benchmark$dataset_id == "GSE189005" & benchmark$evaluation_tier == "primary" &
    benchmark$contrast_id == "DR_vs_DM_NO_DR"
])
duration_rows <- list()
d_index <- 0L
for (signature_id in duration_signatures) {
  scores <- signature_scores[
    signature_scores$dataset_id == "GSE189005" &
      signature_scores$signature_id == signature_id, , drop = FALSE
  ]
  for (duration in unlist(spec$duration_sensitivity$strata)) {
    metadata <- duration_metadata[
      duration_metadata$diabetes_duration == duration, , drop = FALSE
    ]
    values <- scores$score[match(metadata$sample_id, scores$sample_id)]
    ci <- bootstrap_metric_ci(
      metadata$group_harmonized, values, "DR", binary_auc,
      spec$duration_sensitivity$bootstrap_replicates,
      as.integer(model_spec$nested_cv$seed + d_index + 4000000L)
    )
    d_index <- d_index + 1L
    duration_rows[[d_index]] <- data.frame(
      signature_id = signature_id, diabetes_duration = duration,
      dr_n = sum(metadata$group_harmonized == "DR"),
      dm_no_dr_n = sum(metadata$group_harmonized == "DM_NO_DR"),
      auroc = binary_auc(metadata$group_harmonized, values, "DR"),
      auroc_ci_low = ci[[1]], auroc_ci_high = ci[[2]],
      interpretation = "small_stratified_sensitivity_only",
      stringsAsFactors = FALSE
    )
  }
}
duration_results <- do.call(rbind, duration_rows)

# Outcome-blind coverage-threshold audit; models are not rerun for this count table.
coverage_wide <- reshape(
  pathway_coverage[, c("pathway_id", "source", "dataset_id", "coverage_fraction")],
  idvar = c("pathway_id", "source"), timevar = "dataset_id", direction = "wide"
)
coverage_rows <- list()
cv_index <- 0L
for (threshold in unlist(spec$coverage_audit_thresholds)) {
  eligible <- apply(
    coverage_wide[, grep("^coverage_fraction", names(coverage_wide)), drop = FALSE],
    1, function(x) all(x >= threshold)
  )
  for (source in c("ALL", "HALLMARK", "PROGENY")) {
    source_keep <- if (source == "ALL") rep(TRUE, nrow(coverage_wide)) else
      coverage_wide$source == source
    cv_index <- cv_index + 1L
    coverage_rows[[cv_index]] <- data.frame(
      threshold = threshold, source = source,
      eligible_pathway_n = sum(eligible & source_keep),
      model_rerun = FALSE,
      interpretation = "outcome_blind_eligibility_count_only",
      stringsAsFactors = FALSE
    )
  }
}
coverage_audit <- do.call(rbind, coverage_rows)

output_dir <- file.path(root, "results", "sensitivity")
write_csv_atomic(variant_summary, file.path(output_dir, "pathway_variant_summary.csv"))
write_csv_atomic(variant_repeats, file.path(output_dir, "pathway_variant_repeat_performance.csv"))
write_csv_atomic(variant_external, file.path(output_dir, "pathway_variant_external_performance.csv"))
write_csv_atomic(permutation_results, file.path(output_dir, "pathway_label_permutations.csv"))
write_csv_atomic(permutation_summary, file.path(output_dir, "pathway_label_permutation_summary.csv"))
write_csv_atomic(duration_results, file.path(output_dir, "gse189005_duration_strata.csv"))
write_csv_atomic(coverage_audit, file.path(output_dir, "pathway_coverage_threshold_audit.csv"))

cat(sprintf(
  paste0(
    "Phase 7 sensitivities complete: %d pathway variants; ",
    "%d label permutations (empirical P %.4f); %d duration rows.\n"
  ),
  nrow(variant_summary), nrow(permutation_results),
  permutation_summary$empirical_p_upper, nrow(duration_results)
))
