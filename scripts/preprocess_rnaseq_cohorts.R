#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "audit_expression.R"))
source(file.path("R", "map_genes.R"))
source(file.path("R", "preprocess_microarray.R"))
source(file.path("R", "preprocess_rnaseq.R"))
root <- project_root()

required <- c("data.table", "edgeR", "AnnotationDbi", "org.Hs.eg.db", "HGNChelper")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

metadata_all <- utils::read.csv(
  file.path(root, "metadata", "sample_metadata.csv"), stringsAsFactors = FALSE
)

align_samples <- function(expression, expression_ids, dataset_id) {
  metadata <- metadata_all[metadata_all$dataset_id == dataset_id, , drop = FALSE]
  metadata_ids <- metadata_expression_ids(metadata_all, dataset_id)
  if (anyDuplicated(expression_ids) || anyDuplicated(metadata_ids) ||
      !setequal(expression_ids, metadata_ids)) {
    stop(dataset_id, " expression columns do not align one-to-one with metadata.")
  }
  expression <- expression[, match(metadata_ids, expression_ids), drop = FALSE]
  colnames(expression) <- metadata$sample_id
  list(expression = expression, metadata = metadata)
}

accepted_mapping <- function(mapping) {
  mapping$mapping_status %in% c("approved", "corrected") &
    !is.na(mapping$gene_symbol) & nzchar(mapping$gene_symbol)
}

collapse_mapped <- function(expression, mapping, passed_filter) {
  valid <- accepted_mapping(mapping) & passed_filter
  if (!any(valid)) stop("No expression features have an accepted HGNC mapping.")
  list(
    primary = collapse_duplicate_symbols(
      expression[valid[passed_filter], , drop = FALSE],
      mapping$gene_symbol[valid], "median"
    ),
    sensitivity = collapse_duplicate_symbols(
      expression[valid[passed_filter], , drop = FALSE],
      mapping$gene_symbol[valid], "highest_iqr"
    )
  )
}

mapping_qc_rows <- function(dataset_id, mapping, passed_filter, namespace,
                            annotation, annotation_version) {
  statuses <- sort(unique(mapping$mapping_status))
  do.call(rbind, lapply(statuses, function(status) {
    ix <- mapping$mapping_status == status
    data.frame(
      dataset_id = dataset_id,
      input_namespace = namespace,
      mapping_status = status,
      input_feature_count = sum(ix),
      passed_expression_filter_count = sum(ix & passed_filter),
      annotation = annotation,
      annotation_version = annotation_version,
      stringsAsFactors = FALSE
    )
  }))
}

save_cohort_object <- function(dataset_id, expression_primary, expression_sensitivity,
                               metadata, sample_qc, mapping, preprocessing,
                               object_name) {
  object_path <- file.path(root, "data", "processed", object_name)
  object <- list(
    dataset_id = dataset_id,
    expression_primary = expression_primary,
    expression_sensitivity_highest_iqr = expression_sensitivity,
    sample_metadata = metadata,
    sample_qc = sample_qc,
    feature_mapping = mapping,
    preprocessing = preprocessing
  )
  save_rds_atomic(object, object_path, compress = "xz")
  data.frame(
    dataset_id = dataset_id,
    artifact = "gene_expression_object",
    local_file = normalizePath(object_path, winslash = "/", mustWork = TRUE),
    bytes = file.info(object_path)$size,
    sha256 = sha256_file(object_path),
    feature_count = nrow(expression_primary),
    sample_count = ncol(expression_primary),
    generated_at = preprocessing$generated_at,
    git_commit = preprocessing$git_commit,
    verified = TRUE,
    stringsAsFactors = FALSE
  )
}

mapping_qc <- list()
sample_qc <- list()
manifest <- list()

message("Preprocessing GSE221521 from the locked raw-count block.")
dataset_id <- "GSE221521"
path <- file.path(root, "data", "raw", dataset_id, "GSE221521_gene_expression.xls.gz")
header <- names(data.table::fread(path, nrows = 0L, check.names = FALSE))
count_names <- grep("_count$", header, value = TRUE)
table <- data.table::fread(
  path, select = c("gene_id", "gene_name", count_names), check.names = FALSE,
  showProgress = FALSE
)
counts <- as.matrix(table[, count_names, with = FALSE])
aligned <- align_samples(counts, sub("_count$", "", count_names), dataset_id)
counts <- aligned$expression
metadata <- aligned$metadata
rownames(counts) <- table$gene_id
mapping <- audit_hgnc_symbols(table$gene_id, table$gene_name)
prep <- preprocess_count_matrix(counts, groups = metadata$group_harmonized)
mapping$passed_expression_filter <- prep$kept
collapsed <- collapse_mapped(prep$log_cpm, mapping, prep$kept)
qc <- rnaseq_sample_qc(
  counts, prep$log_cpm, metadata$sample_id, prep$dge$samples$norm.factors,
  assay_scale = "raw_count_TMM_logCPM"
)
generated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
preprocessing <- list(
  method = "edgeR filterByExpr by HC/DM_NO_DR/DR, TMM, log2 CPM with prior.count=2",
  input_scale = "raw integer counts",
  duplicate_collapse_primary = "median across accepted HGNC mappings",
  duplicate_collapse_sensitivity = "highest IQR without outcome use",
  annotation = "GEO gene_name audited with HGNChelper",
  edgeR_version = as.character(utils::packageVersion("edgeR")),
  hgnchelper_version = as.character(utils::packageVersion("HGNChelper")),
  source_sha256 = sha256_file(path), generated_at = generated_at,
  git_commit = git_commit()
)
sample_qc[[dataset_id]] <- transform(qc, dataset_id = dataset_id)
mapping_qc[[dataset_id]] <- mapping_qc_rows(
  dataset_id, mapping, prep$kept, "GEO gene_name", "HGNChelper",
  as.character(utils::packageVersion("HGNChelper"))
)
manifest[[dataset_id]] <- save_cohort_object(
  dataset_id, collapsed$primary, collapsed$sensitivity, metadata, qc, mapping,
  preprocessing, "GSE221521_count_gene_expression.rds"
)
rm(table, counts, prep, collapsed, mapping); invisible(gc())

message("Preprocessing GSE185011 from the locked FPKM matrix.")
dataset_id <- "GSE185011"
path <- file.path(root, "data", "raw", dataset_id, "GSE185011_AllSample_matrix_FPKM.txt.gz")
table <- data.table::fread(path, check.names = FALSE, showProgress = FALSE)
expression_names <- setdiff(names(table), "Gene")
fpkm <- as.matrix(table[, expression_names, with = FALSE])
aligned <- align_samples(fpkm, expression_names, dataset_id)
fpkm <- aligned$expression
metadata <- aligned$metadata
rownames(fpkm) <- table$Gene
mapping <- audit_hgnc_symbols(table$Gene, table$Gene)
passed <- rep(TRUE, nrow(fpkm))
mapping$passed_expression_filter <- passed
log_expression <- preprocess_fpkm_matrix(fpkm)
collapsed <- collapse_mapped(log_expression, mapping, passed)
qc <- rnaseq_sample_qc(
  fpkm, log_expression, metadata$sample_id, assay_scale = "log2_FPKM_plus_1"
)
generated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
preprocessing <- list(
  method = "log2(FPKM + 1), no between-cohort normalization",
  input_scale = "author FPKM",
  duplicate_collapse_primary = "median across accepted HGNC mappings",
  duplicate_collapse_sensitivity = "highest IQR without outcome use",
  annotation = "GEO Gene column audited with HGNChelper",
  hgnchelper_version = as.character(utils::packageVersion("HGNChelper")),
  source_sha256 = sha256_file(path), generated_at = generated_at,
  git_commit = git_commit()
)
sample_qc[[dataset_id]] <- transform(qc, dataset_id = dataset_id)
mapping_qc[[dataset_id]] <- mapping_qc_rows(
  dataset_id, mapping, passed, "HGNC-like symbol", "HGNChelper",
  as.character(utils::packageVersion("HGNChelper"))
)
manifest[[dataset_id]] <- save_cohort_object(
  dataset_id, collapsed$primary, collapsed$sensitivity, metadata, qc, mapping,
  preprocessing, "GSE185011_fpkm_gene_expression.rds"
)
rm(table, fpkm, log_expression, collapsed, mapping); invisible(gc())

message("Preprocessing GSE160306 while retaining donor and retinal-region metadata.")
dataset_id <- "GSE160306"
path <- file.path(root, "data", "raw", dataset_id, "GSE160306_human_retina_DR_totalRNA_counts.txt.gz")
table <- data.table::fread(path, check.names = FALSE, showProgress = FALSE)
expression_names <- setdiff(names(table), "ensemblID")
counts <- as.matrix(table[, expression_names, with = FALSE])
aligned <- align_samples(counts, expression_names, dataset_id)
counts <- aligned$expression
metadata <- aligned$metadata
rownames(counts) <- table$ensemblID
if (anyNA(metadata$dr_stage) || anyNA(metadata$retinal_region) || anyNA(metadata$donor_id)) {
  stop("GSE160306 donor, stage, or retinal-region metadata is incomplete.")
}
design <- stats::model.matrix(
  ~ 0 + factor(dr_stage) + factor(retinal_region), data = metadata
)
mapping <- annotate_ensembl_symbols(table$ensemblID)
prep <- preprocess_count_matrix(counts, design = design)
mapping$passed_expression_filter <- prep$kept
collapsed <- collapse_mapped(prep$log_cpm, mapping, prep$kept)
qc <- rnaseq_sample_qc(
  counts, prep$log_cpm, metadata$sample_id, prep$dge$samples$norm.factors,
  assay_scale = "raw_count_TMM_logCPM"
)
generated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
preprocessing <- list(
  method = paste(
    "edgeR filterByExpr with outcome-blind stage-plus-region design, TMM,",
    "log2 CPM with prior.count=2; donor IDs retained for later mixed models"
  ),
  input_scale = "raw integer counts",
  duplicate_collapse_primary = "median across accepted HGNC mappings",
  duplicate_collapse_sensitivity = "highest IQR without outcome use",
  annotation = "org.Hs.eg.db ENSEMBL-to-SYMBOL plus HGNChelper audit",
  edgeR_version = as.character(utils::packageVersion("edgeR")),
  annotation_version = as.character(utils::packageVersion("org.Hs.eg.db")),
  hgnchelper_version = as.character(utils::packageVersion("HGNChelper")),
  source_sha256 = sha256_file(path), generated_at = generated_at,
  git_commit = git_commit(), donor_count = length(unique(metadata$donor_id))
)
sample_qc[[dataset_id]] <- transform(qc, dataset_id = dataset_id)
mapping_qc[[dataset_id]] <- mapping_qc_rows(
  dataset_id, mapping, prep$kept, "Ensembl gene ID", "org.Hs.eg.db + HGNChelper",
  paste0(utils::packageVersion("org.Hs.eg.db"), " + ",
         utils::packageVersion("HGNChelper"))
)
manifest[[dataset_id]] <- save_cohort_object(
  dataset_id, collapsed$primary, collapsed$sensitivity, metadata, qc, mapping,
  preprocessing, "GSE160306_count_gene_expression.rds"
)

sample_qc_df <- do.call(rbind, sample_qc)
sample_qc_df <- sample_qc_df[, c("dataset_id", setdiff(names(sample_qc_df), "dataset_id"))]
write_csv_atomic(sample_qc_df, file.path(root, "results", "qc", "rnaseq_sample_qc.csv"))
write_csv_atomic(do.call(rbind, mapping_qc),
                 file.path(root, "results", "qc", "rnaseq_gene_mapping_qc.csv"))
write_csv_atomic(do.call(rbind, manifest),
                 file.path(root, "results", "qc", "rnaseq_preprocessing_manifest.csv"))

cat(sprintf(
  "RNA-seq preprocessing complete: %d cohort objects and %d audited samples.\n",
  length(manifest), nrow(sample_qc_df)
))
