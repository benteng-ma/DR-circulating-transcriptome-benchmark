#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()

args <- commandArgs(trailingOnly = TRUE)
archive <- if (length(args) >= 1L) args[[1]] else {
  file.path(root, "data", "raw", "GSE189005", "GSE189005_RAW.tar")
}
extract_dir <- if (length(args) >= 2L) args[[2]] else {
  file.path(root, "data", "interim", "GSE189005_cel_smoke")
}
output <- if (length(args) >= 3L) args[[3]] else {
  file.path(root, "results", "qc", "gse189005_cel_read_smoke.csv")
}

required <- c("oligo", "pd.clariom.d.human")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing required package(s): ", paste(missing, collapse = ", "))
}
if (!file.exists(archive)) stop("Archive not found: ", archive)

members <- utils::untar(archive, list = TRUE)
cel_members <- sort(members[grepl("[.]cel[.]gz$", members, ignore.case = TRUE)])
if (!length(cel_members)) stop("No CEL.gz member was found in: ", archive)

cel_member <- cel_members[[1]]
invisible(ensure_dir(extract_dir))
utils::untar(archive, files = cel_member, exdir = extract_dir)
cel_path <- file.path(extract_dir, cel_member)
if (!file.exists(cel_path)) stop("CEL extraction failed: ", cel_path)

feature_set <- oligo::read.celfiles(cel_path, verbose = FALSE)
feature_class <- class(feature_set)[[1]]
annotation_name <- Biobase::annotation(feature_set)
verified <- identical(feature_class, "HTAFeatureSet") &&
  identical(annotation_name, "pd.clariom.d.human") &&
  ncol(feature_set) == 1L && nrow(feature_set) > 0L

result <- data.frame(
  dataset_id = "GSE189005",
  archive_file = normalizePath(archive, winslash = "/", mustWork = TRUE),
  cel_member = cel_member,
  feature_set_class = feature_class,
  feature_count = nrow(feature_set),
  sample_count = ncol(feature_set),
  annotation_package = annotation_name,
  oligo_version = as.character(utils::packageVersion("oligo")),
  design_package_version = as.character(utils::packageVersion("pd.clariom.d.human")),
  checked_on = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  verified = verified,
  stringsAsFactors = FALSE
)
write_csv_atomic(result, output)

cat(sprintf(
  "Clariom D CEL smoke test: %s; class=%s; features=%s; annotation=%s\n",
  if (verified) "PASS" else "FAIL", feature_class,
  format(nrow(feature_set), big.mark = ","), annotation_name
))
if (!verified) quit(status = 1L)
