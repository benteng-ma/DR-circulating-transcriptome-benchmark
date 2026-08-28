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
objects <- lapply(object_names, function(name) {
  readRDS(file.path(root, "data", "processed", name))
})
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
replicates <- as.integer(config$random_gene_sets)
if (replicates < 500L) stop("The frozen random-set minimum is 500.")

shared_universe <- Reduce(
  intersect, lapply(objects, function(object) rownames(object$expression_primary))
)
published_genes <- unique(signatures$gene_symbol)
sampling_universe <- sort(setdiff(shared_universe, published_genes))
if (length(sampling_universe) < 1000L) stop("Shared sampling universe is unexpectedly small.")

assign_expression_bin <- function(values, reference) {
  breaks <- stats::quantile(
    reference, probs = seq(0, 1, 0.1), na.rm = TRUE, names = FALSE,
    type = 8
  )
  breaks <- unique(breaks)
  if (length(breaks) < 3L) stop("Expression distribution cannot support decile matching.")
  pmin(10L, pmax(1L, findInterval(values, breaks, all.inside = TRUE)))
}

null_rows <- list()
member_rows <- list()
summary_rows <- vector("list", nrow(primary))
rank_cache <- list()
universe_mean_cache <- list()
universe_bin_cache <- list()
n <- 0L
m <- 0L

for (i in seq_len(nrow(primary))) {
  specification <- primary[i, ]
  object <- objects[[specification$dataset_id]]
  expression <- object$expression_primary
  metadata <- object$sample_metadata
  signature <- signatures[
    signatures$signature_id == specification$signature_id, , drop = FALSE
  ]
  measured <- signature$gene_symbol %in% rownames(expression)
  signature <- signature[measured, , drop = FALSE]
  if (!nrow(signature)) stop("No measured genes for ", specification$signature_id)

  if (is.null(universe_mean_cache[[specification$dataset_id]])) {
    universe_mean_cache[[specification$dataset_id]] <- rowMeans(
      expression[sampling_universe, , drop = FALSE]
    )
    universe_bin_cache[[specification$dataset_id]] <- assign_expression_bin(
      universe_mean_cache[[specification$dataset_id]],
      universe_mean_cache[[specification$dataset_id]]
    )
    names(universe_bin_cache[[specification$dataset_id]]) <- sampling_universe
  }
  universe_mean <- universe_mean_cache[[specification$dataset_id]]
  universe_bin <- universe_bin_cache[[specification$dataset_id]]
  target_mean <- rowMeans(expression[signature$gene_symbol, , drop = FALSE])
  target_bin <- assign_expression_bin(target_mean, universe_mean)
  scaled_ranks <- if (all(!is.na(signature$coefficient))) {
    NULL
  } else {
    if (is.null(rank_cache[[specification$dataset_id]])) {
      rank_cache[[specification$dataset_id]] <- within_sample_scaled_ranks(expression)
    }
    rank_cache[[specification$dataset_id]]
  }
  analysis_keep <- metadata$group_harmonized %in% c("DR", "DM_NO_DR")
  truth <- metadata$group_harmonized[analysis_keep]
  set.seed(as.integer(config$random_seed + 100000L + i))
  random_auc <- numeric(replicates)

  for (r in seq_len(replicates)) {
    selected <- character(nrow(signature))
    for (slot in seq_len(nrow(signature))) {
      candidates <- names(universe_bin)[
        universe_bin == target_bin[[slot]] & !names(universe_bin) %in% selected
      ]
      if (!length(candidates)) stop("No unused expression-matched candidate gene.")
      selected[[slot]] <- sample(candidates, 1L)
      m <- m + 1L
      member_rows[[m]] <- data.frame(
        dataset_id = specification$dataset_id,
        signature_id = specification$signature_id,
        replicate = r,
        slot = slot,
        source_gene = signature$gene_symbol[[slot]],
        random_gene = selected[[slot]],
        expression_decile = target_bin[[slot]],
        direction = signature$direction[[slot]],
        coefficient = signature$coefficient[[slot]],
        stringsAsFactors = FALSE
      )
    }
    random_score <- if (all(!is.na(signature$coefficient))) {
      as.numeric(crossprod(
        signature$coefficient, expression[selected, , drop = FALSE]
      ))
    } else {
      up <- selected[signature$direction == "up_in_DR"]
      down <- selected[signature$direction == "down_in_DR"]
      up_score <- if (length(up)) colMeans(scaled_ranks[up, , drop = FALSE]) else 0
      down_score <- if (length(down)) colMeans(scaled_ranks[down, , drop = FALSE]) else 0
      up_score - down_score
    }
    random_auc[[r]] <- binary_auc(truth, random_score[analysis_keep], "DR")
    n <- n + 1L
    null_rows[[n]] <- data.frame(
      dataset_id = specification$dataset_id,
      signature_id = specification$signature_id,
      replicate = r,
      random_auroc = random_auc[[r]],
      stringsAsFactors = FALSE
    )
  }
  summary_rows[[i]] <- data.frame(
    dataset_id = specification$dataset_id,
    signature_id = specification$signature_id,
    observed_auroc = specification$auroc,
    random_sets = replicates,
    shared_universe_size = length(sampling_universe),
    measured_signature_genes = nrow(signature),
    random_auroc_median = stats::median(random_auc),
    random_auroc_q025 = as.numeric(stats::quantile(random_auc, 0.025, names = FALSE)),
    random_auroc_q975 = as.numeric(stats::quantile(random_auc, 0.975, names = FALSE)),
    empirical_upper_tail_p = (1 + sum(random_auc >= specification$auroc)) /
      (replicates + 1),
    observed_percentile = mean(random_auc <= specification$auroc),
    random_seed = as.integer(config$random_seed + 100000L + i),
    stringsAsFactors = FALSE
  )
}

output_dir <- file.path(root, "results", "signatures")
universe_path <- file.path(root, "results", "qc", "random_gene_shared_universe.csv")
null_path <- file.path(output_dir, "random_gene_set_null.csv")
member_path <- file.path(output_dir, "random_gene_set_membership.csv")
summary_path <- file.path(output_dir, "random_gene_set_summary.csv")
write_csv_atomic(data.frame(gene_symbol = sampling_universe), universe_path)
write_csv_atomic(do.call(rbind, null_rows), null_path)
write_csv_atomic(do.call(rbind, member_rows), member_path)
write_csv_atomic(do.call(rbind, summary_rows), summary_path)

cat(sprintf(
  "Random-set controls complete: %d primary evaluations x %d sets; shared universe %d genes.\n",
  nrow(primary), replicates, length(sampling_universe)
))
