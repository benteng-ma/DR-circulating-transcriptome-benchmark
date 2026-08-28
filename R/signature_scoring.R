within_sample_scaled_ranks <- function(expression) {
  expression <- as.matrix(expression)
  if (is.null(rownames(expression))) stop("Expression rows must be named by gene symbol.")
  ranks <- apply(expression, 2, rank, ties.method = "average", na.last = "keep")
  if (is.null(dim(ranks))) ranks <- matrix(ranks, ncol = 1, dimnames = list(rownames(expression), colnames(expression)))
  denom <- pmax(1, colSums(!is.na(expression)) - 1)
  sweep(ranks - 1, 2, denom, "/")
}

directional_rank_score <- function(expression, up_genes, down_genes = character()) {
  expression <- as.matrix(expression)
  if (is.null(rownames(expression))) stop("Expression rows must be named by gene symbol.")
  up <- intersect(unique(up_genes), rownames(expression))
  down <- intersect(unique(down_genes), rownames(expression))
  if (!length(up) && !length(down)) stop("No directed signature genes are covered.")
  scaled <- within_sample_scaled_ranks(expression)
  up_score <- if (length(up)) colMeans(scaled[up, , drop = FALSE], na.rm = TRUE) else 0
  down_score <- if (length(down)) colMeans(scaled[down, , drop = FALSE], na.rm = TRUE) else 0
  score <- up_score - down_score
  attr(score, "coverage_up") <- length(up) / length(unique(up_genes))
  attr(score, "coverage_down") <- if (length(down_genes)) length(down) / length(unique(down_genes)) else NA_real_
  score
}

published_linear_score <- function(expression, genes, coefficients) {
  expression <- as.matrix(expression)
  genes <- as.character(genes)
  coefficients <- as.numeric(coefficients)
  if (length(genes) != length(coefficients) || anyNA(coefficients)) {
    stop("A published linear score requires one finite coefficient per gene.")
  }
  if (any(!genes %in% rownames(expression))) {
    stop("Published formula cannot be evaluated because required genes are missing.")
  }
  as.numeric(crossprod(coefficients, expression[genes, , drop = FALSE])) |>
    stats::setNames(colnames(expression))
}

signature_coverage <- function(signature_genes, measured_genes) {
  length(intersect(unique(signature_genes), unique(measured_genes))) / length(unique(signature_genes))
}
