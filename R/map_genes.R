normalize_ensembl_id <- function(x) sub("\\.[0-9]+$", "", as.character(x))

audit_hgnc_symbols <- function(feature_ids, symbols) {
  if (!requireNamespace("HGNChelper", quietly = TRUE)) {
    stop("Package 'HGNChelper' is required.")
  }
  if (length(feature_ids) != length(symbols)) stop("Feature IDs and symbols do not align.")
  symbols <- normalize_missing(symbols)
  mapping <- data.frame(
    feature_id = as.character(feature_ids),
    original_symbol = symbols,
    symbol_count = as.integer(!is.na(symbols)),
    gene_symbol = symbols,
    mapping_status = ifelse(is.na(symbols), "unmapped", "pending_hgnc"),
    stringsAsFactors = FALSE
  )
  eligible <- which(mapping$mapping_status == "pending_hgnc")
  if (!length(eligible)) return(mapping)

  checked <- HGNChelper::checkGeneSymbols(
    unique(mapping$original_symbol[eligible]), unmapped.as.na = FALSE
  )
  candidate <- setNames(as.character(checked$Suggested.Symbol), checked$x)
  approved <- setNames(as.logical(checked$Approved), checked$x)
  proposed <- candidate[mapping$original_symbol[eligible]]
  invalid <- is.na(proposed) | !nzchar(proposed) | grepl("[ ,;|/]", proposed)
  proposed[invalid] <- NA_character_
  is_approved <- approved[mapping$original_symbol[eligible]]
  is_approved[is.na(is_approved)] <- FALSE
  mapping$gene_symbol[eligible] <- ifelse(
    is_approved, mapping$original_symbol[eligible], proposed
  )
  mapping$mapping_status[eligible] <- ifelse(
    is_approved, "approved",
    ifelse(is.na(proposed), "unapproved_unresolved", "corrected")
  )
  mapping
}

annotate_ensembl_symbols <- function(feature_ids) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("Packages 'AnnotationDbi' and 'org.Hs.eg.db' are required.")
  }
  ensembl <- normalize_ensembl_id(feature_ids)
  db <- org.Hs.eg.db::org.Hs.eg.db
  valid_keys <- intersect(unique(stats::na.omit(ensembl)),
                          AnnotationDbi::keys(db, keytype = "ENSEMBL"))
  selected <- if (length(valid_keys)) {
    suppressMessages(AnnotationDbi::select(
      db, keys = valid_keys, columns = "SYMBOL", keytype = "ENSEMBL"
    ))
  } else {
    data.frame(ENSEMBL = character(), SYMBOL = character())
  }
  selected$SYMBOL <- normalize_missing(selected$SYMBOL)
  by_id <- split(selected$SYMBOL, selected$ENSEMBL)
  unique_symbols <- lapply(by_id, function(x) unique(stats::na.omit(x)))
  symbol_count <- vapply(unique_symbols, length, integer(1))
  symbol <- vapply(
    unique_symbols,
    function(x) if (length(x) == 1L) x else NA_character_,
    character(1)
  )
  mapping <- data.frame(
    feature_id = as.character(feature_ids),
    normalized_ensembl = ensembl,
    original_symbol = unname(symbol[ensembl]),
    symbol_count = unname(symbol_count[ensembl]),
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
    checked <- audit_hgnc_symbols(
      mapping$feature_id[eligible], mapping$original_symbol[eligible]
    )
    mapping$gene_symbol[eligible] <- checked$gene_symbol
    mapping$mapping_status[eligible] <- checked$mapping_status
  }
  mapping
}

collapse_duplicate_symbols <- function(expression, symbols, method = c("median", "highest_iqr")) {
  method <- match.arg(method)
  keep <- !is.na(symbols) & nzchar(symbols)
  expression <- as.matrix(expression[keep, , drop = FALSE])
  symbols <- symbols[keep]
  groups <- split(seq_along(symbols), symbols)
  collapsed <- lapply(groups, function(ix) {
    block <- expression[ix, , drop = FALSE]
    if (nrow(block) == 1L) return(block[1, ])
    if (method == "highest_iqr") return(block[which.max(apply(block, 1, stats::IQR, na.rm = TRUE)), ])
    apply(block, 2, stats::median, na.rm = TRUE)
  })
  out <- do.call(rbind, collapsed)
  rownames(out) <- names(groups)
  out
}
