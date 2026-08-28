#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "signature_scoring.R"))
source(file.path("R", "benchmark_metrics.R"))
root <- project_root()

object_names <- c(
  GSE221521 = "GSE221521_count_gene_expression.rds",
  GSE189005 = "GSE189005_rma_gene_expression.rds",
  GSE185011 = "GSE185011_fpkm_gene_expression.rds",
  GSE160306 = "GSE160306_count_gene_expression.rds"
)
signatures <- utils::read.csv(
  file.path(root, "literature", "signatures.csv"), stringsAsFactors = FALSE
)
grid_path <- file.path(root, "results", "qc", "phase4_evaluation_grid.csv")
grid <- utils::read.csv(grid_path, stringsAsFactors = FALSE)
config <- read_yaml_file(file.path(root, "config", "analysis.yaml"))

score_rows <- list()
group_rows <- list()
k <- 0L
g <- 0L
for (dataset_id in names(object_names)) {
  object_path <- file.path(root, "data", "processed", object_names[[dataset_id]])
  if (!file.exists(object_path)) stop("Missing processed expression object: ", object_path)
  object <- readRDS(object_path)
  expression <- object$expression_primary
  metadata <- object$sample_metadata
  if (!identical(colnames(expression), metadata$sample_id)) {
    stop(dataset_id, " expression and metadata order changed after preprocessing.")
  }
  coverage <- utils::read.csv(
    file.path(root, "results", "qc", paste0("signature_coverage_", tolower(dataset_id), ".csv")),
    stringsAsFactors = FALSE
  )

  for (signature_id in unique(signatures$signature_id)) {
    signature <- signatures[signatures$signature_id == signature_id, , drop = FALSE]
    coverage_row <- coverage[coverage$signature_id == signature_id, , drop = FALSE]
    if (nrow(coverage_row) != 1L) stop("Missing signature coverage row: ", signature_id)
    if (coverage_row$coverage < config$coverage_thresholds$sensitivity_only) next

    complete_formula <- all(!is.na(signature$coefficient))
    score <- if (complete_formula) {
      published_linear_score(
        expression, signature$gene_symbol, signature$coefficient
      )
    } else {
      directional_rank_score(
        expression,
        signature$gene_symbol[signature$direction == "up_in_DR"],
        signature$gene_symbol[signature$direction == "down_in_DR"]
      )
    }
    method <- if (complete_formula) "published_linear_formula" else "directional_rank_score"
    k <- k + 1L
    score_rows[[k]] <- data.frame(
      dataset_id = dataset_id,
      signature_id = signature_id,
      sample_id = metadata$sample_id,
      donor_id = metadata$donor_id,
      group_harmonized = metadata$group_harmonized,
      score = as.numeric(score[metadata$sample_id]),
      score_method = method,
      score_orientation = "higher_is_more_DR",
      coverage = coverage_row$coverage,
      stringsAsFactors = FALSE
    )
    for (group in unique(metadata$group_harmonized)) {
      values <- score[metadata$group_harmonized == group]
      g <- g + 1L
      group_rows[[g]] <- data.frame(
        dataset_id = dataset_id,
        signature_id = signature_id,
        group_harmonized = group,
        n = length(values),
        median = stats::median(values),
        q25 = as.numeric(stats::quantile(values, 0.25, names = FALSE)),
        q75 = as.numeric(stats::quantile(values, 0.75, names = FALSE)),
        score_method = method,
        stringsAsFactors = FALSE
      )
    }
  }
  rm(object, expression); invisible(gc())
}
scores <- do.call(rbind, score_rows)
group_summary <- do.call(rbind, group_rows)

released <- grid[grid$release_performance, , drop = FALSE]
released <- released[order(
  released$dataset_id, released$signature_id, released$contrast_id
), ]
performance_rows <- vector("list", nrow(released))
for (i in seq_len(nrow(released))) {
  specification <- released[i, ]
  block <- scores[
    scores$dataset_id == specification$dataset_id &
      scores$signature_id == specification$signature_id, , drop = FALSE
  ]
  negative_groups <- strsplit(
    specification$negative_groups_available, ";", fixed = TRUE
  )[[1]]
  analysis <- block[
    block$group_harmonized == specification$positive_group |
      block$group_harmonized %in% negative_groups, , drop = FALSE
  ]
  if (sum(analysis$group_harmonized == specification$positive_group) !=
      specification$positive_n ||
      sum(analysis$group_harmonized %in% negative_groups) !=
      specification$negative_n) {
    stop("Frozen sample counts changed for row ", i)
  }
  seed <- as.integer(config$random_seed + i)
  auc <- binary_auc(analysis$group_harmonized, analysis$score, "DR")
  auprc <- binary_auprc(analysis$group_harmonized, analysis$score, "DR")
  auc_ci <- bootstrap_metric_ci(
    analysis$group_harmonized, analysis$score, "DR", binary_auc,
    replicates = config$bootstrap_replicates, seed = seed
  )
  auprc_ci <- bootstrap_metric_ci(
    analysis$group_harmonized, analysis$score, "DR", binary_auprc,
    replicates = config$bootstrap_replicates, seed = seed
  )
  performance_rows[[i]] <- data.frame(
    dataset_id = specification$dataset_id,
    signature_id = specification$signature_id,
    paper_id = specification$paper_id,
    contrast_id = specification$contrast_id,
    evaluation_tier = specification$evaluation_tier,
    positive_n = specification$positive_n,
    negative_n = specification$negative_n,
    negative_groups = specification$negative_groups_available,
    score_method = specification$score_method,
    coverage = specification$coverage,
    auroc = auc,
    auroc_ci_low = auc_ci[[1]],
    auroc_ci_high = auc_ci[[2]],
    auprc = auprc,
    auprc_ci_low = auprc_ci[[1]],
    auprc_ci_high = auprc_ci[[2]],
    auprc_case_fraction = specification$positive_n /
      (specification$positive_n + specification$negative_n),
    cliffs_delta = cliffs_delta_binary(
      analysis$group_harmonized, analysis$score, "DR"
    ),
    cliffs_delta_ci_low = 2 * auc_ci[[1]] - 1,
    cliffs_delta_ci_high = 2 * auc_ci[[2]] - 1,
    observed_direction = if (auc > 0.5) {
      "concordant_higher_in_DR"
    } else if (auc < 0.5) {
      "reversed_lower_in_DR"
    } else {
      "no_rank_separation"
    },
    bootstrap_replicates = config$bootstrap_replicates,
    bootstrap_seed = seed,
    stringsAsFactors = FALSE
  )
}
performance <- do.call(rbind, performance_rows)

output_dir <- file.path(root, "results", "signatures")
ensure_dir(output_dir)
score_path <- file.path(output_dir, "signature_scores.csv")
summary_path <- file.path(output_dir, "score_group_summary.csv")
performance_path <- file.path(output_dir, "benchmark_performance.csv")
write_csv_atomic(scores, score_path)
write_csv_atomic(group_summary, summary_path)
write_csv_atomic(performance, performance_path)

generated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
manifest <- data.frame(
  artifact = c("sample_scores", "group_summary", "benchmark_performance"),
  local_file = normalizePath(
    c(score_path, summary_path, performance_path), winslash = "/", mustWork = TRUE
  ),
  bytes = file.info(c(score_path, summary_path, performance_path))$size,
  sha256 = vapply(c(score_path, summary_path, performance_path), sha256_file, character(1)),
  row_count = c(nrow(scores), nrow(group_summary), nrow(performance)),
  source_grid_sha256 = sha256_file(grid_path),
  generated_at = generated_at,
  git_commit = git_commit(),
  verified = TRUE,
  stringsAsFactors = FALSE
)
write_csv_atomic(manifest, file.path(output_dir, "benchmark_run_manifest.csv"))

cat(sprintf(
  "Signature benchmark complete: %d scores and %d pre-released performance rows (%d primary).\n",
  nrow(scores), nrow(performance), sum(performance$evaluation_tier == "primary")
))
