#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "map_genes.R"))
root <- project_root()

required <- c("msigdbr", "progeny", "HGNChelper")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

spec <- read_yaml_file(file.path(root, "config", "pathway_model.yaml"))

hallmark_raw <- msigdbr::msigdbr(
  species = "Homo sapiens", collection = spec$pathway_resources$hallmark$collection
)
hallmark <- unique(data.frame(
  pathway_id = paste0("HALLMARK__", hallmark_raw$gs_name),
  pathway_name = hallmark_raw$gs_name,
  source = "HALLMARK",
  source_gene = hallmark_raw$gene_symbol,
  gene_symbol = hallmark_raw$gene_symbol,
  direction = "positive",
  source_weight = 1,
  source_p_value = NA_real_,
  resource_version = unique(hallmark_raw$db_version)[[1]],
  stringsAsFactors = FALSE
))

data("model_human_full", package = "progeny", envir = environment())
progeny_raw <- get("model_human_full", envir = environment())
mapping <- audit_hgnc_symbols(progeny_raw$gene, progeny_raw$gene)
progeny_raw$gene_symbol <- mapping$gene_symbol
progeny_raw <- progeny_raw[
  !is.na(progeny_raw$gene_symbol) & nzchar(progeny_raw$gene_symbol), , drop = FALSE
]
progeny_raw <- progeny_raw[order(
  progeny_raw$pathway, progeny_raw$p.value, -abs(progeny_raw$weight),
  progeny_raw$gene_symbol
), , drop = FALSE]
progeny_blocks <- lapply(split(progeny_raw, progeny_raw$pathway), function(block) {
  block <- block[!duplicated(block$gene_symbol), , drop = FALSE]
  utils::head(block, spec$pathway_resources$progeny$top_genes_per_pathway)
})
progeny_top <- do.call(rbind, progeny_blocks)
progeny_catalog <- data.frame(
  pathway_id = paste0("PROGENY__", progeny_top$pathway),
  pathway_name = progeny_top$pathway,
  source = "PROGENY",
  source_gene = progeny_top$gene,
  gene_symbol = progeny_top$gene_symbol,
  direction = ifelse(progeny_top$weight >= 0, "positive", "negative"),
  source_weight = progeny_top$weight,
  source_p_value = progeny_top$p.value,
  resource_version = as.character(utils::packageVersion("progeny")),
  stringsAsFactors = FALSE
)
catalog <- rbind(hallmark, progeny_catalog)
catalog <- catalog[order(catalog$pathway_id, catalog$gene_symbol), , drop = FALSE]
if (anyDuplicated(catalog[c("pathway_id", "gene_symbol")])) {
  stop("Pathway catalog contains duplicate pathway-gene rows.")
}

object_names <- c(
  GSE221521 = "GSE221521_count_gene_expression.rds",
  GSE189005 = "GSE189005_rma_gene_expression.rds",
  GSE185011 = "GSE185011_fpkm_gene_expression.rds"
)
coverage_rows <- list()
k <- 0L
for (dataset_id in names(object_names)) {
  object <- readRDS(file.path(root, "data", "processed", object_names[[dataset_id]]))
  measured <- rownames(object$expression_primary)
  for (pathway_id in unique(catalog$pathway_id)) {
    genes <- catalog$gene_symbol[catalog$pathway_id == pathway_id]
    k <- k + 1L
    coverage_rows[[k]] <- data.frame(
      dataset_id = dataset_id,
      pathway_id = pathway_id,
      source = catalog$source[catalog$pathway_id == pathway_id][[1]],
      source_gene_n = length(unique(genes)),
      measured_gene_n = length(intersect(unique(genes), measured)),
      coverage_fraction = length(intersect(unique(genes), measured)) /
        length(unique(genes)),
      stringsAsFactors = FALSE
    )
  }
}
coverage <- do.call(rbind, coverage_rows)
coverage_wide <- reshape(
  coverage[, c("dataset_id", "pathway_id", "coverage_fraction")],
  idvar = "pathway_id", timevar = "dataset_id", direction = "wide"
)
names(coverage_wide) <- sub("^coverage_fraction\\.", "coverage_", names(coverage_wide))
size <- aggregate(gene_symbol ~ pathway_id, catalog, function(x) length(unique(x)))
names(size)[[2]] <- "catalog_gene_n"
eligibility <- merge(size, coverage_wide, by = "pathway_id", all.x = TRUE)
eligibility$eligible <- eligibility$catalog_gene_n >= spec$gene_set_filter$min_genes &
  eligibility$catalog_gene_n <= spec$gene_set_filter$max_genes &
  eligibility$coverage_GSE221521 >= spec$gene_set_filter$discovery_coverage_min &
  eligibility$coverage_GSE189005 >= spec$gene_set_filter$each_external_coverage_min &
  eligibility$coverage_GSE185011 >= spec$gene_set_filter$each_external_coverage_min
eligibility$exclusion_reason <- ifelse(
  eligibility$eligible, "",
  "fails frozen gene-count and/or discovery/external coverage threshold"
)
coverage <- merge(
  coverage, eligibility[, c("pathway_id", "eligible", "exclusion_reason")],
  by = "pathway_id", all.x = TRUE
)

manifest <- data.frame(
  resource = c("MSigDB Hallmark", "PROGENy human full model"),
  package = c("msigdbr", "progeny"),
  package_version = c(
    as.character(utils::packageVersion("msigdbr")),
    as.character(utils::packageVersion("progeny"))
  ),
  database_or_model_version = c(
    unique(hallmark_raw$db_version)[[1]], "model_human_full"
  ),
  pathway_n = c(
    length(unique(hallmark$pathway_id)),
    length(unique(progeny_catalog$pathway_id))
  ),
  gene_rows = c(nrow(hallmark), nrow(progeny_catalog)),
  access_date = "2026-08-28",
  stringsAsFactors = FALSE
)

output_dir <- file.path(root, "results", "pathway")
write_csv_atomic(catalog, file.path(output_dir, "pathway_catalog.csv"))
write_csv_atomic(coverage, file.path(output_dir, "pathway_coverage.csv"))
write_csv_atomic(manifest, file.path(output_dir, "pathway_resource_manifest.csv"))

cat(sprintf(
  "Pathway catalog complete: %d pathways/%d rows; %d pass frozen coverage gates.\n",
  length(unique(catalog$pathway_id)), nrow(catalog), sum(eligibility$eligible)
))
