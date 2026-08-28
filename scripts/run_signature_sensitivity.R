#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "signature_scoring.R"))
source(file.path("R", "benchmark_metrics.R"))
root <- project_root()

object_names <- c(
  GSE221521 = "GSE221521_count_gene_expression.rds",
  GSE189005 = "GSE189005_rma_gene_expression.rds",
  GSE185011 = "GSE185011_fpkm_gene_expression.rds"
)
signatures <- utils::read.csv(
  file.path(root, "literature", "signatures.csv"), stringsAsFactors = FALSE
)
performance <- utils::read.csv(
  file.path(root, "results", "signatures", "benchmark_performance.csv"),
  stringsAsFactors = FALSE
)
primary <- performance[performance$evaluation_tier == "primary", , drop = FALSE]
primary <- primary[order(primary$dataset_id, primary$signature_id), ]
config <- read_yaml_file(file.path(root, "config", "analysis.yaml"))

score_signature <- function(expression, signature) {
  if (all(!is.na(signature$coefficient))) {
    published_linear_score(expression, signature$gene_symbol, signature$coefficient)
  } else {
    directional_rank_score(
      expression,
      signature$gene_symbol[signature$direction == "up_in_DR"],
      signature$gene_symbol[signature$direction == "down_in_DR"]
    )
  }
}

rows <- list()
k <- 0L
for (i in seq_len(nrow(primary))) {
  specification <- primary[i, ]
  object <- readRDS(file.path(
    root, "data", "processed", object_names[[specification$dataset_id]]
  ))
  metadata <- object$sample_metadata
  signature <- signatures[
    signatures$signature_id == specification$signature_id, , drop = FALSE
  ]
  signature <- signature[
    signature$gene_symbol %in% rownames(object$expression_primary), , drop = FALSE
  ]
  analysis_keep <- metadata$group_harmonized %in% c("DR", "DM_NO_DR")
  technical_flags <- object$sample_qc$technical_flag_any[
    match(metadata$sample_id, object$sample_qc$sample_id)
  ]
  if (anyNA(technical_flags)) stop("Technical QC flags do not align with metadata.")

  sensitivity_specs <- list(
    highest_iqr_duplicate_collapse = list(
      expression = object$expression_sensitivity_highest_iqr,
      keep = analysis_keep
    ),
    exclude_frozen_technical_flags = list(
      expression = object$expression_primary,
      keep = analysis_keep & !technical_flags
    )
  )
  for (sensitivity_name in names(sensitivity_specs)) {
    sensitivity <- sensitivity_specs[[sensitivity_name]]
    score <- score_signature(sensitivity$expression, signature)
    truth <- metadata$group_harmonized[sensitivity$keep]
    values <- score[metadata$sample_id[sensitivity$keep]]
    positive_n <- sum(truth == "DR")
    negative_n <- sum(truth == "DM_NO_DR")
    evaluable <- positive_n >= 2L && negative_n >= 2L
    auc <- if (evaluable) binary_auc(truth, values, "DR") else NA_real_
    ci <- if (evaluable) {
      bootstrap_metric_ci(
        truth, values, "DR", binary_auc,
        replicates = config$bootstrap_replicates,
        seed = as.integer(config$random_seed + 200000L + k + 1L)
      )
    } else {
      c(NA_real_, NA_real_)
    }
    k <- k + 1L
    rows[[k]] <- data.frame(
      dataset_id = specification$dataset_id,
      signature_id = specification$signature_id,
      sensitivity_analysis = sensitivity_name,
      positive_n = positive_n,
      negative_n = negative_n,
      evaluable = evaluable,
      primary_auroc = specification$auroc,
      sensitivity_auroc = auc,
      auroc_ci_low = ci[[1]],
      auroc_ci_high = ci[[2]],
      auroc_change = auc - specification$auroc,
      direction_stable = if (evaluable) {
        sign(auc - 0.5) == sign(specification$auroc - 0.5)
      } else {
        NA
      },
      bootstrap_replicates = if (evaluable) config$bootstrap_replicates else 0L,
      stringsAsFactors = FALSE
    )
  }
}

result <- do.call(rbind, rows)
write_csv_atomic(
  result,
  file.path(root, "results", "signatures", "benchmark_sensitivity.csv")
)
cat(sprintf(
  "Signature sensitivity complete: %d rows, %d evaluable, %d direction-stable.\n",
  nrow(result), sum(result$evaluable), sum(result$direction_stable, na.rm = TRUE)
))
