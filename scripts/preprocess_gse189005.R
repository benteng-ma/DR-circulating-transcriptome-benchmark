#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
source(file.path("R", "map_genes.R"))
source(file.path("R", "preprocess_microarray.R"))
root <- project_root()

required <- c(
  "oligo", "Biobase", "AnnotationDbi", "pd.clariom.d.human",
  "clariomdhumantranscriptcluster.db", "HGNChelper"
)
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

archive <- file.path(root, "data", "raw", "GSE189005", "GSE189005_RAW.tar")
extract_dir <- file.path(root, "data", "interim", "GSE189005_CEL")
processed_dir <- file.path(root, "data", "processed")
object_path <- file.path(processed_dir, "GSE189005_rma_gene_expression.rds")
mapping_path <- file.path(processed_dir, "GSE189005_clariom_mapping.rds")
sample_qc_path <- file.path(root, "results", "qc", "gse189005_rma_sample_qc.csv")
mapping_qc_path <- file.path(root, "results", "qc", "gse189005_mapping_qc.csv")
manifest_path <- file.path(root, "results", "qc", "gse189005_preprocessing_manifest.csv")

if (!file.exists(archive)) stop("Raw archive is missing: ", archive)
members <- utils::untar(archive, list = TRUE)
cel_members <- sort(members[grepl("[.]cel[.]gz$", members, ignore.case = TRUE)])
if (length(cel_members) != 45L) stop("Expected 45 CEL.gz members; found ", length(cel_members))
invisible(ensure_dir(extract_dir))
cel_paths <- file.path(extract_dir, cel_members)
if (!all(file.exists(cel_paths))) {
  message("Extracting 45 CEL.gz files from the verified GEO archive.")
  utils::untar(archive, files = cel_members, exdir = extract_dir)
}
if (!all(file.exists(cel_paths))) stop("Not all CEL files were extracted.")

sample_ids <- sub("_.*$", "", basename(cel_paths))
ordering <- order(sample_ids)
sample_ids <- sample_ids[ordering]
cel_paths <- cel_paths[ordering]
metadata <- utils::read.csv(file.path(root, "metadata", "sample_metadata.csv"),
                            stringsAsFactors = FALSE)
metadata <- metadata[metadata$dataset_id == "GSE189005", , drop = FALSE]
if (!setequal(sample_ids, metadata$sample_id) || anyDuplicated(sample_ids)) {
  stop("CEL sample IDs do not align one-to-one with audited metadata.")
}
metadata <- metadata[match(sample_ids, metadata$sample_id), , drop = FALSE]

message("Reading all 45 Clariom D CEL files.")
raw <- oligo::read.celfiles(cel_paths, verbose = TRUE)
Biobase::sampleNames(raw) <- sample_ids
raw_summary <- vapply(seq_len(ncol(raw)), function(i) {
  values <- log2(Biobase::exprs(raw)[, i] + 1)
  c(median = stats::median(values, na.rm = TRUE),
    iqr = stats::IQR(values, na.rm = TRUE))
}, numeric(2))

message("Running outcome-blind core-target RMA.")
eset <- oligo::rma(raw, target = "core")
expression <- Biobase::exprs(eset)
colnames(expression) <- sample_ids
rm(raw, eset)
invisible(gc())

sample_qc <- microarray_sample_qc(
  raw_summary["median", ], raw_summary["iqr", ], expression, sample_ids
)
write_csv_atomic(sample_qc, sample_qc_path)

message("Applying unambiguous transcript-cluster-to-HGNC mapping.")
mapping <- annotate_clariom_transcript_clusters(rownames(expression))
valid <- mapping$mapping_status %in% c("approved", "corrected") &
  !is.na(mapping$gene_symbol) & nzchar(mapping$gene_symbol)
valid_expression <- expression[match(mapping$probe_id[valid], rownames(expression)), , drop = FALSE]
primary <- collapse_duplicate_symbols(valid_expression, mapping$gene_symbol[valid], "median")
sensitivity <- collapse_duplicate_symbols(valid_expression, mapping$gene_symbol[valid], "highest_iqr")

mapping_qc <- as.data.frame(table(mapping$mapping_status), stringsAsFactors = FALSE)
names(mapping_qc) <- c("mapping_status", "transcript_cluster_count")
mapping_qc$annotation_package <- "clariomdhumantranscriptcluster.db"
mapping_qc$annotation_version <- as.character(
  utils::packageVersion("clariomdhumantranscriptcluster.db")
)
write_csv_atomic(mapping_qc, mapping_qc_path)

object <- list(
  dataset_id = "GSE189005",
  expression_primary = primary,
  expression_sensitivity_highest_iqr = sensitivity,
  sample_metadata = metadata,
  sample_qc = sample_qc,
  preprocessing = list(
    method = "oligo RMA target=core",
    duplicate_collapse_primary = "median across unambiguous transcript clusters",
    duplicate_collapse_sensitivity = "highest IQR without outcome use",
    platform_design = "pd.clariom.d.human",
    annotation = "clariomdhumantranscriptcluster.db",
    oligo_version = as.character(utils::packageVersion("oligo")),
    annotation_version = as.character(utils::packageVersion("clariomdhumantranscriptcluster.db")),
    source_archive_sha256 = sha256_file(archive),
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    git_commit = git_commit()
  )
)
save_rds_atomic(object, object_path, compress = "xz")
save_rds_atomic(mapping, mapping_path, compress = "xz")

manifest <- data.frame(
  artifact = c("gene_expression_object", "feature_mapping"),
  local_file = normalizePath(c(object_path, mapping_path), winslash = "/", mustWork = TRUE),
  bytes = file.info(c(object_path, mapping_path))$size,
  sha256 = c(sha256_file(object_path), sha256_file(mapping_path)),
  feature_count = c(nrow(primary), nrow(mapping)),
  sample_count = c(ncol(primary), NA_integer_),
  generated_at = object$preprocessing$generated_at,
  git_commit = object$preprocessing$git_commit,
  verified = TRUE,
  stringsAsFactors = FALSE
)
write_csv_atomic(manifest, manifest_path)

cat(sprintf(
  "GSE189005 preprocessing complete: %d samples, %d primary HGNC symbols, %d technical flags.\n",
  ncol(primary), nrow(primary), sum(sample_qc$technical_flag_any)
))
