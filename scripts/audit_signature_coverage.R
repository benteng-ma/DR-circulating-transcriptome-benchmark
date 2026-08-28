#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()

args <- commandArgs(trailingOnly = TRUE)
dataset_id <- if (length(args)) args[[1]] else "GSE189005"
object_names <- c(
  GSE189005 = "GSE189005_rma_gene_expression.rds",
  GSE221521 = "GSE221521_count_gene_expression.rds",
  GSE185011 = "GSE185011_fpkm_gene_expression.rds",
  GSE160306 = "GSE160306_count_gene_expression.rds"
)
if (!dataset_id %in% names(object_names)) stop("Unsupported dataset: ", dataset_id)
object_path <- file.path(root, "data", "processed", unname(object_names[[dataset_id]]))
if (!file.exists(object_path)) stop("Processed expression object is missing: ", object_path)

object <- readRDS(object_path)
expression <- object$expression_primary
signatures <- utils::read.csv(file.path(root, "literature", "signatures.csv"),
                              stringsAsFactors = FALSE)
lineage <- utils::read.csv(file.path(root, "literature", "signature_dataset_lineage.csv"),
                           stringsAsFactors = FALSE)
config <- read_yaml_file(file.path(root, "config", "analysis.yaml"))

rows <- lapply(split(signatures, signatures$signature_id), function(block) {
  genes <- unique(block$gene_symbol)
  measured <- genes[genes %in% rownames(expression)]
  coverage <- length(measured) / length(genes)
  coverage_class <- if (coverage >= config$coverage_thresholds$primary) {
    "primary"
  } else if (coverage >= config$coverage_thresholds$primary_flagged) {
    "primary_flagged"
  } else if (coverage >= config$coverage_thresholds$sensitivity_only) {
    "sensitivity_only"
  } else {
    "no_formal_performance"
  }
  lineage_row <- lineage[
    lineage$signature_id == block$signature_id[[1]] &
      lineage$dataset_id == dataset_id, , drop = FALSE
  ]
  if (nrow(lineage_row) != 1L) stop("Expected one lineage row for ", block$signature_id[[1]])
  data.frame(
    dataset_id = dataset_id,
    signature_id = block$signature_id[[1]],
    paper_id = block$paper_id[[1]],
    total_genes = length(genes),
    measured_genes = length(measured),
    coverage = coverage,
    missing_genes = paste(setdiff(genes, measured), collapse = ";"),
    coverage_class = coverage_class,
    lineage_class = lineage_row$lineage_class,
    lineage_eligible = lineage_row$eligible_for_primary_evaluation,
    evaluable_primary = coverage_class %in% c("primary", "primary_flagged") &&
      isTRUE(lineage_row$eligible_for_primary_evaluation),
    stringsAsFactors = FALSE
  )
})
result <- do.call(rbind, rows)
result <- result[order(result$signature_id), ]
output <- file.path(root, "results", "qc", paste0("signature_coverage_", tolower(dataset_id), ".csv"))
write_csv_atomic(result, output)
cat(sprintf(
  "%s coverage audit: %d/%d signatures meet the primary coverage and lineage gates.\n",
  dataset_id, sum(result$evaluable_primary), nrow(result)
))
