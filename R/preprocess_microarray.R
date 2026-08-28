preprocess_clariom_cel <- function(cel_files) {
  if (!length(cel_files) || any(!file.exists(cel_files))) stop("CEL files are missing.")
  if (!requireNamespace("oligo", quietly = TRUE)) stop("Bioconductor package 'oligo' is required.")
  raw <- oligo::read.celfiles(cel_files)
  Biobase::exprs(oligo::rma(raw, target = "core"))
}

robust_mad_flag <- function(x, side = c("two", "upper", "lower"), k = 3) {
  side <- match.arg(side)
  centre <- stats::median(x, na.rm = TRUE)
  spread <- stats::mad(x, center = centre, constant = 1, na.rm = TRUE)
  if (!is.finite(spread) || spread == 0) return(rep(FALSE, length(x)))
  z <- (x - centre) / spread
  if (side == "upper") return(z > k)
  if (side == "lower") return(z < -k)
  abs(z) > k
}

microarray_sample_qc <- function(raw_log2_median, raw_log2_iqr, expression,
                                 sample_ids, top_variable_features = 5000L) {
  expression <- as.matrix(expression)
  if (ncol(expression) != length(sample_ids)) stop("QC sample IDs do not align.")
  cor_matrix <- stats::cor(expression, method = "pearson", use = "pairwise.complete.obs")
  diag(cor_matrix) <- NA_real_
  median_cor <- apply(cor_matrix, 2, stats::median, na.rm = TRUE)
  variability <- apply(expression, 1, stats::mad, na.rm = TRUE)
  keep <- order(variability, decreasing = TRUE)[seq_len(min(top_variable_features, nrow(expression)))]
  pca <- stats::prcomp(t(expression[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
  n_pc <- min(5L, ncol(pca$x))
  scaled_pc <- scale(pca$x[, seq_len(n_pc), drop = FALSE])
  pca_distance <- sqrt(rowSums(scaled_pc^2))

  qc <- data.frame(
    sample_id = sample_ids,
    raw_log2_median = as.numeric(raw_log2_median),
    raw_log2_iqr = as.numeric(raw_log2_iqr),
    rma_median = apply(expression, 2, stats::median, na.rm = TRUE),
    rma_iqr = apply(expression, 2, stats::IQR, na.rm = TRUE),
    median_array_correlation = median_cor,
    pca_5pc_distance = pca_distance,
    stringsAsFactors = FALSE
  )
  qc$flag_raw_median <- robust_mad_flag(qc$raw_log2_median, "two")
  qc$flag_raw_iqr <- robust_mad_flag(qc$raw_log2_iqr, "upper")
  qc$flag_rma_median <- robust_mad_flag(qc$rma_median, "two")
  qc$flag_rma_iqr <- robust_mad_flag(qc$rma_iqr, "upper")
  qc$flag_low_correlation <- robust_mad_flag(qc$median_array_correlation, "lower")
  qc$flag_pca_distance <- robust_mad_flag(qc$pca_5pc_distance, "upper")
  flag_columns <- grep("^flag_", names(qc), value = TRUE)
  qc$technical_flag_any <- rowSums(qc[flag_columns]) > 0L
  qc
}

annotate_clariom_transcript_clusters <- function(feature_ids) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("clariomdhumantranscriptcluster.db", quietly = TRUE) ||
      !requireNamespace("HGNChelper", quietly = TRUE)) {
    stop("Clariom D annotation packages and HGNChelper are required.")
  }
  db <- clariomdhumantranscriptcluster.db::clariomdhumantranscriptcluster.db
  selected <- suppressMessages(AnnotationDbi::select(
    db, keys = unique(as.character(feature_ids)), columns = "SYMBOL",
    keytype = "PROBEID"
  ))
  selected$SYMBOL <- normalize_missing(selected$SYMBOL)
  by_probe <- split(selected$SYMBOL, selected$PROBEID)
  unique_symbols <- lapply(by_probe, function(x) unique(stats::na.omit(x)))
  symbol_count <- vapply(unique_symbols, length, integer(1))
  symbol <- vapply(unique_symbols, function(x) if (length(x) == 1L) x else NA_character_, character(1))

  mapping <- data.frame(
    probe_id = as.character(feature_ids),
    original_symbol = unname(symbol[as.character(feature_ids)]),
    symbol_count = unname(symbol_count[as.character(feature_ids)]),
    stringsAsFactors = FALSE
  )
  mapping$symbol_count[is.na(mapping$symbol_count)] <- 0L
  mapping$mapping_status <- ifelse(
    mapping$symbol_count == 0L, "unmapped",
    ifelse(mapping$symbol_count > 1L, "ambiguous_multiple_symbols", "pending_hgnc")
  )
  mapping$gene_symbol <- mapping$original_symbol

  eligible <- which(mapping$mapping_status == "pending_hgnc")
  if (length(eligible)) {
    checked <- HGNChelper::checkGeneSymbols(
      unique(mapping$original_symbol[eligible]), unmapped.as.na = FALSE
    )
    lookup <- setNames(as.character(checked$Suggested.Symbol), checked$x)
    approved <- setNames(as.logical(checked$Approved), checked$x)
    candidate <- lookup[mapping$original_symbol[eligible]]
    invalid_candidate <- is.na(candidate) | !nzchar(candidate) |
      grepl("[ ,;|/]", candidate)
    candidate[invalid_candidate] <- NA_character_
    is_approved <- approved[mapping$original_symbol[eligible]]
    is_approved[is.na(is_approved)] <- FALSE
    mapping$gene_symbol[eligible] <- ifelse(is_approved, mapping$original_symbol[eligible], candidate)
    mapping$mapping_status[eligible] <- ifelse(
      is_approved, "approved",
      ifelse(is.na(candidate), "unapproved_unresolved", "corrected")
    )
  }
  mapping
}
