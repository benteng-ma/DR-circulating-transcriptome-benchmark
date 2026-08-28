#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "benchmark_metrics.R"))
source(file.path("R", "pathway_scoring.R"))
source(file.path("R", "nested_cv_model.R"))
root <- project_root()

required <- c("glmnet", "lme4", "lmerTest", "limma", "statmod")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

spec <- read_yaml_file(file.path(root, "config", "pathway_model.yaml"))
catalog <- utils::read.csv(
  file.path(root, "results", "pathway", "pathway_catalog.csv"),
  stringsAsFactors = FALSE
)
coverage <- utils::read.csv(
  file.path(root, "results", "pathway", "pathway_coverage.csv"),
  stringsAsFactors = FALSE
)
eligible_ids <- sort(unique(coverage$pathway_id[coverage$eligible]))
catalog <- catalog[catalog$pathway_id %in% eligible_ids, , drop = FALSE]
if (!length(eligible_ids)) stop("No pathway passed the frozen eligibility gate.")

object_names <- c(
  GSE221521 = "GSE221521_count_gene_expression.rds",
  GSE189005 = "GSE189005_rma_gene_expression.rds",
  GSE185011 = "GSE185011_fpkm_gene_expression.rds",
  GSE160306 = "GSE160306_count_gene_expression.rds"
)
objects <- lapply(object_names, function(filename) {
  readRDS(file.path(root, "data", "processed", filename))
})

score_matrices <- lapply(names(objects), function(dataset_id) {
  score_pathway_catalog(objects[[dataset_id]]$expression_primary, catalog)
})
names(score_matrices) <- names(objects)
if (any(vapply(score_matrices, function(x) anyNA(x) || !all(is.finite(x)), logical(1)))) {
  stop("A pathway score matrix contains missing or non-finite values.")
}

score_rows <- list()
for (dataset_id in names(score_matrices)) {
  matrix <- score_matrices[[dataset_id]]
  score_rows[[dataset_id]] <- data.frame(
    dataset_id = dataset_id,
    sample_id = rep(colnames(matrix), each = nrow(matrix)),
    pathway_id = rep(rownames(matrix), times = ncol(matrix)),
    score = as.vector(matrix), stringsAsFactors = FALSE
  )
}
all_scores <- do.call(rbind, score_rows)

discovery_metadata <- objects$GSE221521$sample_metadata
keep <- discovery_metadata$group_harmonized %in% c("DR", "DM_NO_DR")
discovery_metadata <- discovery_metadata[keep, , drop = FALSE]
discovery_x <- t(score_matrices$GSE221521[, discovery_metadata$sample_id, drop = FALSE])
discovery_y <- as.integer(discovery_metadata$group_harmonized == "DR")
names(discovery_y) <- discovery_metadata$sample_id

outer_table <- make_stratified_folds(
  discovery_metadata$sample_id, discovery_metadata$group_harmonized,
  v = spec$nested_cv$outer_folds, repeats = spec$nested_cv$outer_repeats,
  seed = spec$nested_cv$seed
)
stopifnot(assert_no_fold_leakage(outer_table))
lambda_grid <- exp(seq(
  log(spec$nested_cv$lambda_grid_max), log(spec$nested_cv$lambda_grid_min),
  length.out = spec$nested_cv$lambda_grid_points
))

prediction_rows <- list()
tuning_rows <- list()
coefficient_rows <- list()
p_index <- 0L
t_index <- 0L
c_index <- 0L

for (repeat_id in seq_len(spec$nested_cv$outer_repeats)) {
  for (fold_id in seq_len(spec$nested_cv$outer_folds)) {
    block <- outer_table[
      outer_table$repeat_id == repeat_id & outer_table$fold_id == fold_id, ,
      drop = FALSE
    ]
    assessment_ids <- block$id[block$assessment]
    assessment <- discovery_metadata$sample_id %in% assessment_ids
    training <- !assessment
    prepared <- prepare_pathway_features(
      discovery_x[training, , drop = FALSE],
      discovery_x[assessment, , drop = FALSE],
      spec$feature_processing$correlation_threshold
    )
    inner_seed <- as.integer(spec$nested_cv$seed + repeat_id * 100L + fold_id)
    ridge_tuning <- tune_glmnet_pathway(
      discovery_x[training, , drop = FALSE], discovery_y[training],
      discovery_metadata$sample_id[training], alpha_grid = 0,
      lambda_grid = lambda_grid, inner_folds = spec$nested_cv$inner_folds,
      seed = inner_seed,
      correlation_threshold = spec$feature_processing$correlation_threshold
    )
    elastic_tuning <- tune_glmnet_pathway(
      discovery_x[training, , drop = FALSE], discovery_y[training],
      discovery_metadata$sample_id[training],
      alpha_grid = unlist(spec$nested_cv$elastic_alpha_grid),
      lambda_grid = lambda_grid, inner_folds = spec$nested_cv$inner_folds,
      seed = inner_seed,
      correlation_threshold = spec$feature_processing$correlation_threshold
    )
    simple_tuning <- tune_simple_pathway(
      discovery_x[training, , drop = FALSE], discovery_y[training],
      discovery_metadata$sample_id[training],
      top_k_grid = unlist(spec$nested_cv$simple_top_k_grid),
      inner_folds = spec$nested_cv$inner_folds, seed = inner_seed,
      correlation_threshold = spec$feature_processing$correlation_threshold
    )
    tuning_list <- list(
      simple_unpenalized_pathway_score = simple_tuning,
      ridge_logistic = ridge_tuning,
      elastic_net_logistic = elastic_tuning
    )
    for (algorithm in names(tuning_list)) {
      tuning <- tuning_list[[algorithm]]
      fitted <- fit_locked_pathway_algorithm(
        algorithm, prepared, discovery_y[training], tuning
      )
      p_index <- p_index + 1L
      prediction_rows[[p_index]] <- data.frame(
        algorithm = algorithm, repeat_id = repeat_id, fold_id = fold_id,
        sample_id = discovery_metadata$sample_id[assessment],
        truth = discovery_metadata$group_harmonized[assessment],
        probability = fitted$probability, stringsAsFactors = FALSE
      )
      t_index <- t_index + 1L
      tuning_rows[[t_index]] <- data.frame(
        algorithm = algorithm, repeat_id = repeat_id, fold_id = fold_id,
        alpha = if ("alpha" %in% names(tuning)) tuning$alpha else NA_real_,
        lambda = if ("lambda" %in% names(tuning)) tuning$lambda else NA_real_,
        top_k = if ("top_k" %in% names(tuning)) tuning$top_k else NA_real_,
        inner_auroc = tuning$inner_auroc,
        retained_feature_n = length(prepared$retained),
        active_feature_n = length(fitted$active), stringsAsFactors = FALSE
      )
      for (pathway_id in names(fitted$coefficient)) {
        c_index <- c_index + 1L
        coefficient_rows[[c_index]] <- data.frame(
          algorithm = algorithm, repeat_id = repeat_id, fold_id = fold_id,
          pathway_id = pathway_id,
          coefficient_standardized = fitted$coefficient[[pathway_id]],
          active = pathway_id %in% fitted$active, stringsAsFactors = FALSE
        )
      }
    }
  }
}

outer_predictions <- do.call(rbind, prediction_rows)
outer_tuning <- do.call(rbind, tuning_rows)
outer_coefficients <- do.call(rbind, coefficient_rows)
repeat_rows <- list()
k <- 0L
for (algorithm in unique(outer_predictions$algorithm)) {
  for (repeat_id in seq_len(spec$nested_cv$outer_repeats)) {
    block <- outer_predictions[
      outer_predictions$algorithm == algorithm &
        outer_predictions$repeat_id == repeat_id, , drop = FALSE
    ]
    k <- k + 1L
    repeat_rows[[k]] <- data.frame(
      algorithm = algorithm, repeat_id = repeat_id,
      auroc = binary_auc(block$truth, block$probability, "DR"),
      auprc = binary_auprc(block$truth, block$probability, "DR"),
      stringsAsFactors = FALSE
    )
  }
}
repeat_performance <- do.call(rbind, repeat_rows)
selection <- choose_pathway_algorithm(repeat_performance, tolerance = 0.01)
selected_algorithm <- selection$selected

aggregate_rows <- list()
for (algorithm in unique(outer_predictions$algorithm)) {
  block <- outer_predictions[outer_predictions$algorithm == algorithm, , drop = FALSE]
  aggregate_prediction <- aggregate(probability ~ sample_id + truth, block, mean)
  ci <- bootstrap_metric_ci(
    aggregate_prediction$truth, aggregate_prediction$probability, "DR",
    binary_auc, replicates = 2000,
    seed = as.integer(spec$nested_cv$seed + match(algorithm, unique(outer_predictions$algorithm)))
  )
  aggregate_rows[[algorithm]] <- data.frame(
    algorithm = algorithm,
    mean_repeat_auroc = mean(repeat_performance$auroc[repeat_performance$algorithm == algorithm]),
    sd_repeat_auroc = stats::sd(repeat_performance$auroc[repeat_performance$algorithm == algorithm]),
    aggregate_oof_auroc = binary_auc(
      aggregate_prediction$truth, aggregate_prediction$probability, "DR"
    ),
    aggregate_oof_auroc_ci_low = ci[[1]],
    aggregate_oof_auroc_ci_high = ci[[2]],
    aggregate_oof_auprc = binary_auprc(
      aggregate_prediction$truth, aggregate_prediction$probability, "DR"
    ),
    selected = algorithm == selected_algorithm, stringsAsFactors = FALSE
  )
}
algorithm_performance <- do.call(rbind, aggregate_rows)
selected_oof <- outer_predictions[outer_predictions$algorithm == selected_algorithm, ]
selected_oof <- aggregate(probability ~ sample_id + truth, selected_oof, mean)
cutoff <- locked_youden_cutoff(selected_oof$truth, selected_oof$probability, "DR")

final_prepared <- prepare_pathway_features(
  discovery_x, discovery_x, spec$feature_processing$correlation_threshold
)
final_seed <- as.integer(spec$nested_cv$seed + 900000L)
if (selected_algorithm == "simple_unpenalized_pathway_score") {
  final_tuning <- tune_simple_pathway(
    discovery_x, discovery_y, discovery_metadata$sample_id,
    unlist(spec$nested_cv$simple_top_k_grid), spec$nested_cv$inner_folds,
    final_seed, spec$feature_processing$correlation_threshold
  )
} else {
  final_alphas <- if (selected_algorithm == "ridge_logistic") 0 else
    unlist(spec$nested_cv$elastic_alpha_grid)
  final_tuning <- tune_glmnet_pathway(
    discovery_x, discovery_y, discovery_metadata$sample_id, final_alphas,
    lambda_grid, spec$nested_cv$inner_folds, final_seed,
    spec$feature_processing$correlation_threshold
  )
}
final_fit <- fit_locked_pathway_algorithm(
  selected_algorithm, final_prepared, discovery_y, final_tuning
)
locked <- list(
  algorithm = selected_algorithm,
  prepared = final_prepared[c("retained", "center", "scale")],
  tuning = final_tuning,
  model = final_fit$fit,
  active = final_fit$active,
  coefficient = final_fit$coefficient,
  intercept = final_fit$intercept,
  cutoff = cutoff$threshold[[1]],
  eligible_pathways = eligible_ids,
  config_hash = sha256_file(file.path(root, "config", "pathway_model.yaml"))
)

final_coefficients <- data.frame(
  pathway_id = names(final_fit$coefficient),
  coefficient_standardized = as.numeric(final_fit$coefficient),
  active = names(final_fit$coefficient) %in% final_fit$active,
  stringsAsFactors = FALSE
)
final_scaling <- data.frame(
  pathway_id = final_prepared$retained,
  discovery_center = final_prepared$center[final_prepared$retained],
  discovery_scale = final_prepared$scale[final_prepared$retained],
  stringsAsFactors = FALSE
)

external_prediction_rows <- list()
external_performance_rows <- list()
external_confusion_rows <- list()
ep <- 0L
em <- 0L
ec <- 0L
contrast_definitions <- list(
  GSE189005 = list(
    DR_vs_DM_NO_DR = c("DR", "DM_NO_DR"), DR_vs_DN = c("DR", "DN"),
    DR_vs_HC = c("DR", "HC"),
    DR_vs_ALL_NON_DR_DIABETIC = c("DR", "DM_NO_DR", "DN")
  ),
  GSE185011 = list(
    DR_vs_DM_NO_DR = c("DR", "DM_NO_DR"), DR_vs_DN = c("DR", "DN"),
    DR_vs_DPN = c("DR", "DPN"), DR_vs_HC = c("DR", "HC"),
    DR_vs_ALL_NON_DR_DIABETIC = c("DR", "DM_NO_DR", "DN", "DPN")
  )
)
for (dataset_id in names(contrast_definitions)) {
  metadata <- objects[[dataset_id]]$sample_metadata
  x <- t(score_matrices[[dataset_id]][, metadata$sample_id, drop = FALSE])
  probability <- predict_locked_pathway_algorithm(selected_algorithm, locked, x, "response")
  link <- predict_locked_pathway_algorithm(selected_algorithm, locked, x, "link")
  ep <- ep + 1L
  external_prediction_rows[[ep]] <- data.frame(
    dataset_id = dataset_id, sample_id = metadata$sample_id,
    group_harmonized = metadata$group_harmonized,
    probability = probability, linear_predictor = link,
    predicted_dr = probability >= locked$cutoff, stringsAsFactors = FALSE
  )
  for (contrast in names(contrast_definitions[[dataset_id]])) {
    groups <- contrast_definitions[[dataset_id]][[contrast]]
    keep <- metadata$group_harmonized %in% groups
    truth <- ifelse(metadata$group_harmonized[keep] == "DR", "DR", "OTHER")
    values <- probability[keep]
    ci <- bootstrap_metric_ci(
      truth, values, "DR", binary_auc, replicates = 2000,
      seed = as.integer(spec$nested_cv$seed + em + 500000L)
    )
    em <- em + 1L
    external_performance_rows[[em]] <- data.frame(
      dataset_id = dataset_id, contrast = contrast,
      positive_n = sum(truth == "DR"), negative_n = sum(truth != "DR"),
      auroc = binary_auc(truth, values, "DR"), auroc_ci_low = ci[[1]],
      auroc_ci_high = ci[[2]], auprc = binary_auprc(truth, values, "DR"),
      stringsAsFactors = FALSE
    )
    predicted <- values >= locked$cutoff
    actual <- truth == "DR"
    ec <- ec + 1L
    external_confusion_rows[[ec]] <- data.frame(
      dataset_id = dataset_id, contrast = contrast, cutoff = locked$cutoff,
      true_positive = sum(predicted & actual), false_negative = sum(!predicted & actual),
      true_negative = sum(!predicted & !actual), false_positive = sum(predicted & !actual),
      sensitivity = sum(predicted & actual) / sum(actual),
      specificity = sum(!predicted & !actual) / sum(!actual),
      false_positive_rate = sum(predicted & !actual) / sum(!actual),
      stringsAsFactors = FALSE
    )
  }
}
external_predictions <- do.call(rbind, external_prediction_rows)
external_performance <- do.call(rbind, external_performance_rows)
external_confusion <- do.call(rbind, external_confusion_rows)

selected_outer <- outer_coefficients[outer_coefficients$algorithm == selected_algorithm, ]
split_key <- interaction(selected_outer$repeat_id, selected_outer$fold_id, drop = TRUE)
active_sets <- lapply(split(selected_outer, split_key), function(block) {
  block$pathway_id[block$active]
})
median_jaccard <- median_pairwise_jaccard(active_sets)
sign_stability <- lapply(final_fit$active, function(pathway_id) {
  block <- selected_outer[
    selected_outer$pathway_id == pathway_id & selected_outer$active, , drop = FALSE
  ]
  final_sign <- sign(final_fit$coefficient[[pathway_id]])
  data.frame(
    pathway_id = pathway_id,
    selected_outer_models = nrow(block),
    selection_frequency = nrow(block) / (spec$nested_cv$outer_folds * spec$nested_cv$outer_repeats),
    sign_stability = if (nrow(block)) mean(sign(block$coefficient_standardized) == final_sign) else 0,
    stringsAsFactors = FALSE
  )
})
sign_stability <- if (length(sign_stability)) do.call(rbind, sign_stability) else
  data.frame(pathway_id = character(), selected_outer_models = integer(),
             selection_frequency = numeric(), sign_stability = numeric())

retina_metadata <- objects$GSE160306$sample_metadata
retina_x <- t(score_matrices$GSE160306[, retina_metadata$sample_id, drop = FALSE])
retina_link <- predict_locked_pathway_algorithm(selected_algorithm, locked, retina_x, "link")
retina_score_z <- as.numeric(scale(retina_link))
retina_metadata$dr_stage <- factor(
  retina_metadata$dr_stage,
  levels = c("CONTROL", "DIABETES_NO_DR", "NPDR", "NPDR_DME", "PDR_DME")
)
retina_metadata$retinal_region <- factor(
  retina_metadata$retinal_region, levels = c("Macula", "Periphery")
)
retina_metadata$sex <- factor(tolower(retina_metadata$sex))
retina_metadata$stage_ordinal <- as.numeric(retina_metadata$dr_stage) - 1
retina_metadata$age_z <- as.numeric(scale(as.numeric(retina_metadata$age)))
retina_metadata$rin_z <- as.numeric(scale(as.numeric(retina_metadata$rin)))
retina_metadata$pmi_z <- as.numeric(scale(as.numeric(retina_metadata$post_mortem_interval)))
retina_metadata$score_z <- retina_score_z
retina_mixed <- suppressWarnings(lmerTest::lmer(
  score_z ~ stage_ordinal + retinal_region + age_z + sex + rin_z + pmi_z +
    (1 | donor_id), data = retina_metadata, REML = FALSE,
  control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
))
mixed_row <- as.data.frame(summary(retina_mixed)$coefficients)["stage_ordinal", ]
retina_result <- data.frame(
  model = "mixed_all_samples", n_samples = 79,
  n_donors = length(unique(retina_metadata$donor_id)),
  estimate_z_per_stage = mixed_row$Estimate,
  std_error = mixed_row$`Std. Error`,
  ci_low = mixed_row$Estimate - stats::qt(.975, mixed_row$df) * mixed_row$`Std. Error`,
  ci_high = mixed_row$Estimate + stats::qt(.975, mixed_row$df) * mixed_row$`Std. Error`,
  p_value = mixed_row$`Pr(>|t|)`, q_value = mixed_row$`Pr(>|t|)`,
  singular = lme4::isSingular(retina_mixed, tol = 1e-4),
  consensus_correlation = NA_real_, stringsAsFactors = FALSE
)
retina_flags <- objects$GSE160306$sample_qc$technical_flag_any[
  match(retina_metadata$sample_id, objects$GSE160306$sample_qc$sample_id)
]
fit_retina_blocked <- function(keep, label) {
  metadata <- retina_metadata[keep, , drop = FALSE]
  design <- stats::model.matrix(
    ~ stage_ordinal + retinal_region + age_z + sex + rin_z + pmi_z,
    data = metadata
  )
  background <- score_matrices$GSE160306[, metadata$sample_id, drop = FALSE]
  correlation <- limma::duplicateCorrelation(
    background, design = design, block = metadata$donor_id
  )
  outcome <- matrix(
    metadata$score_z, nrow = 1,
    dimnames = list("locked_pathway_model", metadata$sample_id)
  )
  fit <- limma::lmFit(
    outcome, design = design, block = metadata$donor_id,
    correlation = correlation$consensus.correlation
  )
  fit <- limma::eBayes(fit, robust = TRUE)
  term <- match("stage_ordinal", colnames(fit$coefficients))
  estimate <- fit$coefficients[1, term]
  se <- fit$stdev.unscaled[1, term] * sqrt(fit$s2.post[[1]])
  df <- fit$df.total[[1]]
  data.frame(
    model = label, n_samples = sum(keep),
    n_donors = length(unique(metadata$donor_id)),
    estimate_z_per_stage = estimate, std_error = se,
    ci_low = estimate - stats::qt(.975, df) * se,
    ci_high = estimate + stats::qt(.975, df) * se,
    p_value = fit$p.value[1, term], q_value = fit$p.value[1, term],
    singular = FALSE, consensus_correlation = correlation$consensus.correlation,
    stringsAsFactors = FALSE
  )
}
retina_result <- rbind(
  retina_result,
  fit_retina_blocked(rep(TRUE, nrow(retina_metadata)), "duplicatecor_all_samples"),
  fit_retina_blocked(!retina_flags, "duplicatecor_flag_exclusion")
)
retina_scores <- data.frame(
  sample_id = retina_metadata$sample_id, donor_id = retina_metadata$donor_id,
  dr_stage = as.character(retina_metadata$dr_stage),
  retinal_region = as.character(retina_metadata$retinal_region),
  linear_predictor = retina_link, score_z = retina_score_z,
  technical_flag_any = retina_flags, stringsAsFactors = FALSE
)

get_external <- function(table, dataset, contrast, field) {
  table[table$dataset_id == dataset & table$contrast == contrast, field][[1]]
}
discovery_selected <- algorithm_performance[
  algorithm_performance$algorithm == selected_algorithm, , drop = FALSE
]
dm_fpr_189 <- get_external(external_confusion, "GSE189005", "DR_vs_DM_NO_DR", "false_positive_rate")
dm_fpr_185 <- get_external(external_confusion, "GSE185011", "DR_vs_DM_NO_DR", "false_positive_rate")
external_cutoff_usable <-
  get_external(external_confusion, "GSE189005", "DR_vs_DM_NO_DR", "true_positive") > 0 &
  get_external(external_confusion, "GSE185011", "DR_vs_DM_NO_DR", "true_positive") > 0
complication_pass <- external_cutoff_usable &
  get_external(external_confusion, "GSE189005", "DR_vs_DN", "false_positive_rate") <=
    dm_fpr_189 + spec$consensus_gates$complication_fpr_margin_over_same_cohort_dm &
  get_external(external_confusion, "GSE185011", "DR_vs_DN", "false_positive_rate") <=
    dm_fpr_185 + spec$consensus_gates$complication_fpr_margin_over_same_cohort_dm &
  get_external(external_confusion, "GSE185011", "DR_vs_DPN", "false_positive_rate") <=
    dm_fpr_185 + spec$consensus_gates$complication_fpr_margin_over_same_cohort_dm
retina_all <- retina_result[retina_result$model == "duplicatecor_all_samples", ]
retina_flag <- retina_result[retina_result$model == "duplicatecor_flag_exclusion", ]
gate_rows <- data.frame(
  gate = c(
    "discovery_oof_interval", "gse189005_external_interval",
    "gse185011_external_direction", "active_pathway_count",
    "outer_active_set_jaccard", "selected_pathway_sign_stability",
    "external_fixed_cutoff_non_degenerate", "complication_fixed_cutoff",
    "retinal_all_samples",
    "retinal_flag_exclusion"
  ),
  pass = c(
    discovery_selected$aggregate_oof_auroc_ci_low > spec$consensus_gates$discovery_oof_auroc_ci_low_above,
    get_external(external_performance, "GSE189005", "DR_vs_DM_NO_DR", "auroc_ci_low") >
      spec$consensus_gates$gse189005_external_auroc_ci_low_above,
    get_external(external_performance, "GSE185011", "DR_vs_DM_NO_DR", "auroc") >
      spec$consensus_gates$gse185011_external_auroc_above,
    length(final_fit$active) <= spec$consensus_gates$max_active_pathways,
    median_jaccard >= spec$consensus_gates$median_outer_active_set_jaccard_min,
    nrow(sign_stability) > 0 && all(sign_stability$sign_stability >=
      spec$consensus_gates$selected_pathway_sign_stability_min),
    external_cutoff_usable,
    complication_pass,
    retina_all$estimate_z_per_stage > 0 & retina_all$q_value < spec$consensus_gates$retinal_ordinal_q_below,
    retina_flag$estimate_z_per_stage > 0 & retina_flag$q_value < spec$consensus_gates$retinal_ordinal_q_below
  ),
  stringsAsFactors = FALSE
)
gate_rows$value <- c(
  discovery_selected$aggregate_oof_auroc_ci_low,
  get_external(external_performance, "GSE189005", "DR_vs_DM_NO_DR", "auroc_ci_low"),
  get_external(external_performance, "GSE185011", "DR_vs_DM_NO_DR", "auroc"),
  length(final_fit$active), median_jaccard,
  if (nrow(sign_stability)) min(sign_stability$sign_stability) else 0,
  as.numeric(external_cutoff_usable), as.numeric(complication_pass),
  retina_all$q_value, retina_flag$q_value
)
model_label <- if (all(gate_rows$pass)) spec$success_label else spec$failure_label
model_summary <- data.frame(
  selected_algorithm = selected_algorithm,
  active_pathway_n = length(final_fit$active),
  retained_pathway_n = length(final_prepared$retained),
  locked_cutoff = locked$cutoff,
  discovery_n = nrow(discovery_x),
  discovery_dr_n = sum(discovery_y == 1),
  discovery_dm_no_dr_n = sum(discovery_y == 0),
  median_outer_active_set_jaccard = median_jaccard,
  final_label = model_label,
  config_sha256 = locked$config_hash,
  source_script = "scripts/run_pathway_model.R",
  git_commit = git_commit(),
  random_seed = spec$nested_cv$seed,
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  stringsAsFactors = FALSE
)
run_manifest <- data.frame(
  input = c(
    unname(object_names), "results/pathway/pathway_catalog.csv",
    "config/pathway_model.yaml"
  ),
  sha256 = c(
    vapply(unname(object_names), function(filename) {
      sha256_file(file.path(root, "data", "processed", filename))
    }, character(1)),
    sha256_file(file.path(root, "results", "pathway", "pathway_catalog.csv")),
    sha256_file(file.path(root, "config", "pathway_model.yaml"))
  ),
  stringsAsFactors = FALSE
)

output_dir <- file.path(root, "results", "pathway")
write_csv_atomic(all_scores, file.path(output_dir, "pathway_scores.csv"))
write_csv_atomic(outer_table, file.path(output_dir, "nested_outer_folds.csv"))
write_csv_atomic(outer_predictions, file.path(output_dir, "nested_oof_predictions.csv"))
write_csv_atomic(outer_tuning, file.path(output_dir, "nested_tuning.csv"))
write_csv_atomic(outer_coefficients, file.path(output_dir, "nested_outer_coefficients.csv"))
write_csv_atomic(repeat_performance, file.path(output_dir, "nested_repeat_performance.csv"))
write_csv_atomic(algorithm_performance, file.path(output_dir, "nested_algorithm_performance.csv"))
write_csv_atomic(selected_oof, file.path(output_dir, "selected_model_oof_predictions.csv"))
write_csv_atomic(cutoff, file.path(output_dir, "locked_cutoff.csv"))
write_csv_atomic(final_coefficients, file.path(output_dir, "final_model_coefficients.csv"))
write_csv_atomic(final_scaling, file.path(output_dir, "final_model_scaling.csv"))
write_csv_atomic(sign_stability, file.path(output_dir, "final_model_stability.csv"))
write_csv_atomic(external_predictions, file.path(output_dir, "external_predictions.csv"))
write_csv_atomic(external_performance, file.path(output_dir, "external_performance.csv"))
write_csv_atomic(external_confusion, file.path(output_dir, "external_fixed_cutoff_confusion.csv"))
write_csv_atomic(retina_scores, file.path(output_dir, "retinal_locked_model_scores.csv"))
write_csv_atomic(retina_result, file.path(output_dir, "retinal_locked_model_ordinal.csv"))
write_csv_atomic(gate_rows, file.path(output_dir, "consensus_gates.csv"))
write_csv_atomic(model_summary, file.path(output_dir, "final_model_summary.csv"))
write_csv_atomic(run_manifest, file.path(output_dir, "pathway_run_manifest.csv"))
save_rds_atomic(locked, file.path(output_dir, "locked_pathway_model.rds"))

cat(sprintf(
  paste0(
    "Pathway benchmark complete: %s selected; OOF AUROC %.3f; ",
    "GSE189005 AUROC %.3f; final label '%s'.\n"
  ),
  selected_algorithm, discovery_selected$aggregate_oof_auroc,
  get_external(external_performance, "GSE189005", "DR_vs_DM_NO_DR", "auroc"),
  model_label
))
