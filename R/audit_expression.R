read_gzip_lines <- function(path, n = -1L) {
  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  readLines(con, n = n, warn = FALSE)
}

count_gzip_data_rows <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con), add = TRUE)
  total <- -1L
  repeat {
    block <- readLines(con, n = 1000L, warn = FALSE)
    if (!length(block)) break
    total <- total + length(block)
  }
  as.integer(total)
}

sample_numeric_block <- function(path, sep, column_indices, n_rows = 100L) {
  lines <- read_gzip_lines(path, n = n_rows + 1L)
  if (length(lines) <= 1L) return(numeric())
  values <- lapply(lines[-1], function(line) {
    fields <- strsplit(line, sep, fixed = TRUE)[[1]]
    suppressWarnings(as.numeric(fields[column_indices]))
  })
  unlist(values, use.names = FALSE)
}

metadata_expression_ids <- function(metadata, accession) {
  block <- metadata[metadata$dataset_id == accession, , drop = FALSE]
  if (accession == "GSE221521") {
    return(sub("^.* group ", "", block$sample_title, ignore.case = TRUE))
  }
  if (accession == "GSE185011") {
    match <- regexec("^.*_([^_]+)_rep([0-9]+)$", block$sample_title, ignore.case = TRUE)
    parts <- regmatches(block$sample_title, match)
    return(vapply(parts, function(x) if (length(x) == 3L) paste0(toupper(x[[2]]), x[[3]]) else NA_character_, character(1)))
  }
  if (accession == "GSE160306") return(block$sample_title)
  block$sample_id
}

alignment_record <- function(accession, assay_scale, expression_ids, metadata_ids) {
  data.frame(
    dataset_id = accession,
    assay_scale = assay_scale,
    expression_n = length(expression_ids),
    metadata_n = length(metadata_ids),
    missing_from_expression = paste(setdiff(metadata_ids, expression_ids), collapse = ";"),
    extra_in_expression = paste(setdiff(expression_ids, metadata_ids), collapse = ";"),
    exact_set_match = setequal(expression_ids, metadata_ids),
    stringsAsFactors = FALSE
  )
}

audit_expression_files <- function(metadata) {
  audit <- list()
  alignment <- list()
  k <- 0L
  a <- 0L

  path <- file.path("data", "raw", "GSE221521", "GSE221521_gene_expression.xls.gz")
  header <- strsplit(read_gzip_lines(path, 1L), "\t", fixed = TRUE)[[1]]
  fpkm_cols <- grep("_FPKM$", header)
  count_cols <- grep("_count$", header)
  meta_ids <- metadata_expression_ids(metadata, "GSE221521")
  for (scale in c("FPKM", "raw_count")) {
    cols <- if (scale == "FPKM") fpkm_cols else count_cols
    suffix <- if (scale == "FPKM") "_FPKM$" else "_count$"
    ids <- sub(suffix, "", header[cols])
    values <- sample_numeric_block(path, "\t", cols, 100L)
    k <- k + 1L
    audit[[k]] <- data.frame(dataset_id = "GSE221521", file_name = basename(path),
      assay_scale = scale, n_features = count_gzip_data_rows(path), annotation_columns = 5L,
      sample_columns = length(cols), sampled_nonnegative = all(values >= 0, na.rm = TRUE),
      sampled_fractional_values = any(abs(values - round(values)) > 1e-8, na.rm = TRUE),
      primary_preprocessing_input = scale == "raw_count", notes = if (scale == "raw_count")
        "Integer count block is present in the same public file; use counts for edgeR/TMM." else
        "FPKM block is secondary and not treated as raw counts.", stringsAsFactors = FALSE)
    a <- a + 1L
    alignment[[a]] <- alignment_record("GSE221521", scale, ids, meta_ids)
  }

  path <- file.path("data", "raw", "GSE185011", "GSE185011_AllSample_matrix_FPKM.txt.gz")
  header <- strsplit(read_gzip_lines(path, 1L), "\t", fixed = TRUE)[[1]]
  cols <- seq.int(2L, length(header))
  values <- sample_numeric_block(path, "\t", cols, 100L)
  ids <- header[cols]
  meta_ids <- metadata_expression_ids(metadata, "GSE185011")
  k <- k + 1L
  audit[[k]] <- data.frame(dataset_id = "GSE185011", file_name = basename(path),
    assay_scale = "FPKM", n_features = count_gzip_data_rows(path), annotation_columns = 1L,
    sample_columns = length(cols), sampled_nonnegative = all(values >= 0, na.rm = TRUE),
    sampled_fractional_values = any(abs(values - round(values)) > 1e-8, na.rm = TRUE),
    primary_preprocessing_input = TRUE, notes = "Use log2(FPKM + 1); stress test only, never training.",
    stringsAsFactors = FALSE)
  a <- a + 1L
  alignment[[a]] <- alignment_record("GSE185011", "FPKM", ids, meta_ids)

  path <- file.path("data", "raw", "GSE160306", "GSE160306_human_retina_DR_totalRNA_counts.txt.gz")
  header <- strsplit(read_gzip_lines(path, 1L), ",", fixed = TRUE)[[1]]
  cols <- seq.int(2L, length(header))
  values <- sample_numeric_block(path, ",", cols, 100L)
  ids <- header[cols]
  meta_ids <- metadata_expression_ids(metadata, "GSE160306")
  k <- k + 1L
  audit[[k]] <- data.frame(dataset_id = "GSE160306", file_name = basename(path),
    assay_scale = "raw_count", n_features = count_gzip_data_rows(path), annotation_columns = 1L,
    sample_columns = length(cols), sampled_nonnegative = all(values >= 0, na.rm = TRUE),
    sampled_fractional_values = any(abs(values - round(values)) > 1e-8, na.rm = TRUE),
    primary_preprocessing_input = TRUE, notes = "Use donor-aware TMM/logCPM or voom; preserve region pairing.",
    stringsAsFactors = FALSE)
  a <- a + 1L
  alignment[[a]] <- alignment_record("GSE160306", "raw_count", ids, meta_ids)

  archive <- file.path("data", "raw", "GSE189005", "GSE189005_Analysis_results-RNA.tar.gz")
  k <- k + 1L
  audit[[k]] <- data.frame(dataset_id = "GSE189005", file_name = basename(archive),
    assay_scale = "author_differential_results_only", n_features = NA_integer_, annotation_columns = NA_integer_,
    sample_columns = 0L, sampled_nonnegative = NA, sampled_fractional_values = NA,
    primary_preprocessing_input = FALSE,
    notes = "Archive contains author differential-analysis workbooks and clinical files, not a full sample-level normalized matrix; raw CEL/CHP archive is required for primary RMA.",
    stringsAsFactors = FALSE)

  raw_archive <- file.path("data", "raw", "GSE189005", "GSE189005_RAW.tar")
  if (file.exists(raw_archive)) {
    members <- utils::untar(raw_archive, list = TRUE)
    cel <- members[grepl("\\.CEL\\.gz$", members, ignore.case = TRUE)]
    chp <- members[grepl("\\.chp\\.gz$", members, ignore.case = TRUE)]
    cel_ids <- sub("_.*$", "", basename(cel))
    meta_ids <- metadata$sample_id[metadata$dataset_id == "GSE189005"]
    k <- k + 1L
    audit[[k]] <- data.frame(dataset_id = "GSE189005", file_name = basename(raw_archive),
      assay_scale = "raw_CEL", n_features = NA_integer_, annotation_columns = NA_integer_,
      sample_columns = length(cel), sampled_nonnegative = NA, sampled_fractional_values = NA,
      primary_preprocessing_input = length(cel) == 45L,
      notes = sprintf("Raw archive contains %d CEL.gz and %d CHP.gz members; CEL files are primary RMA input.", length(cel), length(chp)),
      stringsAsFactors = FALSE)
    a <- a + 1L
    alignment[[a]] <- alignment_record("GSE189005", "raw_CEL", cel_ids, meta_ids)
  }

  audit_df <- do.call(rbind, audit)
  alignment_df <- do.call(rbind, alignment)
  write_csv_atomic(audit_df, file.path("results", "qc", "expression_file_audit.csv"))
  write_csv_atomic(alignment_df, file.path("results", "qc", "expression_sample_alignment.csv"))
  list(audit = audit_df, alignment = alignment_df)
}
