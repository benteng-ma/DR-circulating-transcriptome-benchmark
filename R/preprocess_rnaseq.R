preprocess_count_matrix <- function(counts, groups = NULL, design = NULL) {
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("Bioconductor package 'edgeR' is required.")
  counts <- as.matrix(counts)
  storage.mode(counts) <- "numeric"
  if (anyNA(counts) || any(!is.finite(counts))) stop("Count matrix contains missing or non-finite values.")
  if (any(counts < 0)) stop("Count matrix contains negative values.")
  if (any(abs(counts - round(counts)) > .Machine$double.eps^0.5, na.rm = TRUE)) stop("Count matrix is not integer-like.")
  if (!is.null(groups) && length(groups) != ncol(counts)) stop("Count groups do not align with samples.")
  if (!is.null(design) && nrow(design) != ncol(counts)) stop("Count design does not align with samples.")
  dge <- edgeR::DGEList(counts = counts, group = groups)
  keep <- if (is.null(design)) {
    edgeR::filterByExpr(dge, group = groups)
  } else {
    edgeR::filterByExpr(dge, design = design)
  }
  if (!any(keep)) stop("Expression filtering removed every feature.")
  dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
  list(
    dge = dge,
    log_cpm = edgeR::cpm(dge, log = TRUE, prior.count = 2),
    kept = keep,
    original_library_size = colSums(counts),
    detected_feature_count = colSums(counts > 0)
  )
}

preprocess_fpkm_matrix <- function(fpkm) {
  fpkm <- as.matrix(fpkm)
  storage.mode(fpkm) <- "numeric"
  if (anyNA(fpkm) || any(!is.finite(fpkm))) stop("FPKM matrix contains missing or non-finite values.")
  if (any(fpkm < 0, na.rm = TRUE)) stop("FPKM matrix contains negative values.")
  log2(fpkm + 1)
}

rnaseq_sample_qc <- function(raw_expression, normalized_expression, sample_ids,
                             norm_factors = NULL, assay_scale,
                             top_variable_features = 5000L) {
  raw_expression <- as.matrix(raw_expression)
  normalized_expression <- as.matrix(normalized_expression)
  if (ncol(raw_expression) != length(sample_ids) ||
      ncol(normalized_expression) != length(sample_ids)) {
    stop("RNA-seq QC sample IDs do not align.")
  }
  if (is.null(norm_factors)) norm_factors <- rep(NA_real_, length(sample_ids))
  variability <- apply(normalized_expression, 1, stats::mad, na.rm = TRUE)
  keep <- order(variability, decreasing = TRUE)[
    seq_len(min(top_variable_features, nrow(normalized_expression)))
  ]
  technical <- normalized_expression[keep, , drop = FALSE]
  cor_matrix <- stats::cor(technical, method = "pearson", use = "pairwise.complete.obs")
  diag(cor_matrix) <- NA_real_
  median_cor <- apply(cor_matrix, 2, stats::median, na.rm = TRUE)
  pca <- stats::prcomp(t(technical), center = TRUE, scale. = FALSE)
  n_pc <- min(5L, ncol(pca$x))
  pc <- pca$x[, seq_len(n_pc), drop = FALSE]
  pc_sd <- apply(pc, 2, stats::sd)
  pc_sd[!is.finite(pc_sd) | pc_sd == 0] <- 1
  scaled_pc <- sweep(sweep(pc, 2, colMeans(pc), "-"), 2, pc_sd, "/")

  qc <- data.frame(
    sample_id = sample_ids,
    assay_scale = assay_scale,
    raw_total = colSums(raw_expression),
    detected_feature_count = colSums(raw_expression > 0),
    tmm_norm_factor = as.numeric(norm_factors),
    normalized_median = apply(normalized_expression, 2, stats::median),
    normalized_iqr = apply(normalized_expression, 2, stats::IQR),
    median_sample_correlation = median_cor,
    pca_5pc_distance = sqrt(rowSums(scaled_pc^2)),
    stringsAsFactors = FALSE
  )
  qc$flag_raw_total <- robust_mad_flag(qc$raw_total, "two")
  qc$flag_detected_features <- robust_mad_flag(qc$detected_feature_count, "lower")
  qc$flag_tmm_factor <- if (all(is.na(qc$tmm_norm_factor))) {
    rep(FALSE, nrow(qc))
  } else {
    robust_mad_flag(log2(qc$tmm_norm_factor), "two")
  }
  qc$flag_normalized_median <- robust_mad_flag(qc$normalized_median, "two")
  qc$flag_normalized_iqr <- robust_mad_flag(qc$normalized_iqr, "upper")
  qc$flag_low_correlation <- robust_mad_flag(qc$median_sample_correlation, "lower")
  qc$flag_pca_distance <- robust_mad_flag(qc$pca_5pc_distance, "upper")
  flag_columns <- grep("^flag_", names(qc), value = TRUE)
  qc$technical_flag_any <- rowSums(qc[flag_columns]) > 0L
  qc
}
