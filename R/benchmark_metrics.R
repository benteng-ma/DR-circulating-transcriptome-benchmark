binary_auc <- function(truth, score, positive) {
  keep <- !is.na(truth) & !is.na(score)
  y <- truth[keep] == positive
  s <- score[keep]
  if (!any(y) || all(y)) return(NA_real_)
  (sum(rank(s, ties.method = "average")[y]) - sum(seq_len(sum(y)))) / (sum(y) * sum(!y))
}

binary_auprc <- function(truth, score, positive) {
  keep <- !is.na(truth) & !is.na(score)
  y <- truth[keep] == positive
  s <- score[keep]
  if (!any(y) || all(y)) return(NA_real_)
  thresholds <- sort(unique(s), decreasing = TRUE)
  true_positive <- vapply(thresholds, function(threshold) sum(y & s >= threshold), numeric(1))
  false_positive <- vapply(thresholds, function(threshold) sum(!y & s >= threshold), numeric(1))
  recall <- true_positive / sum(y)
  precision <- true_positive / (true_positive + false_positive)
  sum(diff(c(0, recall)) * precision)
}

cliffs_delta_binary <- function(truth, score, positive) {
  auc <- binary_auc(truth, score, positive)
  if (is.na(auc)) return(NA_real_)
  2 * auc - 1
}

bootstrap_metric_ci <- function(truth, score, positive, metric = binary_auc,
                                replicates = 2000, seed = 20260827) {
  set.seed(seed)
  truth <- as.character(truth)
  strata <- split(seq_along(truth), truth)
  values <- replicate(replicates, {
    idx <- unlist(lapply(strata, function(ix) sample(ix, length(ix), replace = TRUE)), use.names = FALSE)
    metric(truth[idx], score[idx], positive)
  })
  stats::quantile(values, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
}
