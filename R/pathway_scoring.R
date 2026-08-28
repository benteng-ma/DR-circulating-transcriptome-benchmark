pathway_rank_scores <- function(expression, gene_sets) {
  expression <- as.matrix(expression)
  ranks <- apply(expression, 2, rank, ties.method = "average", na.last = "keep")
  ranks <- sweep(ranks - 1, 2, pmax(1, colSums(!is.na(expression)) - 1), "/")
  scores <- vapply(gene_sets, function(gs) {
    covered <- intersect(gs, rownames(expression))
    if (length(covered) < 2L) return(rep(NA_real_, ncol(expression)))
    colMeans(ranks[covered, , drop = FALSE], na.rm = TRUE)
  }, numeric(ncol(expression)))
  t(scores)
}

normalized_sample_ranks <- function(expression) {
  expression <- as.matrix(expression)
  ranks <- apply(expression, 2, rank, ties.method = "average", na.last = "keep")
  denominators <- pmax(1, colSums(!is.na(expression)) - 1)
  sweep(ranks - 1, 2, denominators, "/")
}

score_pathway_catalog <- function(expression, catalog) {
  required <- c("pathway_id", "gene_symbol", "direction")
  if (!all(required %in% names(catalog))) {
    stop("Pathway catalog is missing required columns.")
  }
  ranks <- normalized_sample_ranks(expression)
  pathway_ids <- sort(unique(catalog$pathway_id))
  score_rows <- lapply(pathway_ids, function(pathway_id) {
    block <- catalog[catalog$pathway_id == pathway_id, , drop = FALSE]
    block <- block[block$gene_symbol %in% rownames(ranks), , drop = FALSE]
    positive <- unique(block$gene_symbol[block$direction == "positive"])
    negative <- unique(block$gene_symbol[block$direction == "negative"])
    positive_score <- if (length(positive)) {
      colMeans(ranks[positive, , drop = FALSE], na.rm = TRUE)
    } else {
      rep(0, ncol(ranks))
    }
    negative_score <- if (length(negative)) {
      colMeans(ranks[negative, , drop = FALSE], na.rm = TRUE)
    } else {
      rep(0, ncol(ranks))
    }
    if (length(positive) && length(negative)) {
      positive_score - negative_score
    } else if (length(positive)) {
      positive_score
    } else if (length(negative)) {
      -negative_score
    } else {
      rep(NA_real_, ncol(ranks))
    }
  })
  scores <- do.call(rbind, score_rows)
  rownames(scores) <- pathway_ids
  colnames(scores) <- colnames(expression)
  scores
}
