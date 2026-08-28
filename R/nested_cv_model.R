make_stratified_folds <- function(ids, outcome, v = 5L, repeats = 1L, seed = 20260827) {
  if (anyDuplicated(ids)) stop("IDs must be unique; donor-level IDs are required when repeated samples exist.")
  set.seed(seed)
  rows <- list()
  k <- 0L
  for (r in seq_len(repeats)) {
    fold <- integer(length(ids))
    for (level in unique(outcome)) {
      ix <- which(outcome == level)
      fold[ix] <- sample(rep(seq_len(v), length.out = length(ix)))
    }
    for (f in seq_len(v)) {
      k <- k + 1L
      rows[[k]] <- data.frame(repeat_id = r, fold_id = f, id = ids,
                              assessment = fold == f, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

assert_no_fold_leakage <- function(fold_table) {
  keys <- unique(fold_table[c("repeat_id", "fold_id")])
  for (i in seq_len(nrow(keys))) {
    block <- fold_table[fold_table$repeat_id == keys$repeat_id[i] & fold_table$fold_id == keys$fold_id[i], ]
    if (anyDuplicated(block$id)) stop("An ID appears more than once in one fold assignment.")
  }
  TRUE
}

fold_id_vector <- function(ids, outcome, v, seed) {
  table <- make_stratified_folds(ids, outcome, v = v, repeats = 1L, seed = seed)
  assessment <- table[table$assessment, c("id", "fold_id")]
  fold <- assessment$fold_id[match(ids, assessment$id)]
  if (anyNA(fold) || anyDuplicated(assessment$id)) stop("Fold assignment is incomplete.")
  fold
}

prune_correlated_features <- function(x, threshold = 0.90) {
  x <- as.matrix(x)
  feature_names <- sort(colnames(x))
  if (!length(feature_names)) return(character())
  retained <- character()
  for (feature in feature_names) {
    if (!length(retained)) {
      retained <- feature
      next
    }
    correlations <- stats::cor(x[, feature], x[, retained, drop = FALSE])
    if (all(abs(correlations) < threshold)) retained <- c(retained, feature)
  }
  retained
}

prepare_pathway_features <- function(train_x, assessment_x = NULL,
                                     correlation_threshold = 0.90) {
  train_x <- as.matrix(train_x)
  if (is.null(assessment_x)) assessment_x <- train_x
  assessment_x <- as.matrix(assessment_x)
  common <- intersect(colnames(train_x), colnames(assessment_x))
  train_x <- train_x[, common, drop = FALSE]
  assessment_x <- assessment_x[, common, drop = FALSE]
  finite <- vapply(seq_len(ncol(train_x)), function(j) {
    all(is.finite(train_x[, j])) && stats::sd(train_x[, j]) > 0
  }, logical(1))
  train_x <- train_x[, finite, drop = FALSE]
  assessment_x <- assessment_x[, colnames(train_x), drop = FALSE]
  retained <- prune_correlated_features(train_x, correlation_threshold)
  if (!length(retained)) stop("No pathway feature remains after training-only filtering.")
  train_x <- train_x[, retained, drop = FALSE]
  assessment_x <- assessment_x[, retained, drop = FALSE]
  center <- colMeans(train_x)
  scale <- apply(train_x, 2, stats::sd)
  train_z <- sweep(sweep(train_x, 2, center, "-"), 2, scale, "/")
  assessment_z <- sweep(sweep(assessment_x, 2, center, "-"), 2, scale, "/")
  list(
    train = train_z, assessment = assessment_z, retained = retained,
    center = center, scale = scale
  )
}

build_inner_blocks <- function(x, y, ids, v, seed, correlation_threshold) {
  fold <- fold_id_vector(ids, y, v = v, seed = seed)
  lapply(seq_len(v), function(f) {
    assessment <- fold == f
    prepared <- prepare_pathway_features(
      x[!assessment, , drop = FALSE], x[assessment, , drop = FALSE],
      correlation_threshold
    )
    list(
      train = prepared$train,
      assessment = prepared$assessment,
      y_train = y[!assessment],
      y_assessment = y[assessment],
      assessment_index = which(assessment),
      retained = prepared$retained
    )
  })
}

select_best_auc <- function(auc, complexity, prefer = c("larger", "smaller")) {
  prefer <- match.arg(prefer)
  best <- max(auc, na.rm = TRUE)
  candidates <- which(is.finite(auc) & auc >= best - 1e-12)
  if (!length(candidates)) stop("No finite tuning AUROC was produced.")
  if (prefer == "larger") candidates[which.max(complexity[candidates])]
  else candidates[which.min(complexity[candidates])]
}

tune_glmnet_pathway <- function(x, y, ids, alpha_grid, lambda_grid,
                                inner_folds, seed, correlation_threshold) {
  if (!requireNamespace("glmnet", quietly = TRUE)) stop("Package 'glmnet' is required.")
  blocks <- build_inner_blocks(
    x, y, ids, inner_folds, seed, correlation_threshold
  )
  alpha_rows <- lapply(alpha_grid, function(alpha) {
    predictions <- matrix(NA_real_, nrow(x), length(lambda_grid))
    for (block in blocks) {
      fit <- glmnet::glmnet(
        x = block$train, y = block$y_train, family = "binomial",
        alpha = alpha, lambda = lambda_grid, standardize = FALSE
      )
      prediction <- predict(
        fit, newx = block$assessment, s = lambda_grid, type = "response"
      )
      predictions[block$assessment_index, ] <- as.matrix(prediction)
    }
    auc <- vapply(seq_along(lambda_grid), function(j) {
      binary_auc(ifelse(y == 1, "DR", "DM_NO_DR"), predictions[, j], "DR")
    }, numeric(1))
    best <- select_best_auc(auc, lambda_grid, prefer = "larger")
    data.frame(
      alpha = alpha, lambda = lambda_grid[[best]], inner_auroc = auc[[best]],
      stringsAsFactors = FALSE
    )
  })
  tuning <- do.call(rbind, alpha_rows)
  best_alpha <- select_best_auc(
    tuning$inner_auroc, tuning$alpha, prefer = "smaller"
  )
  tuning[best_alpha, , drop = FALSE]
}

rank_simple_features <- function(x, y) {
  effect <- colMeans(x[y == 1, , drop = FALSE]) -
    colMeans(x[y == 0, , drop = FALSE])
  names(sort(abs(effect), decreasing = TRUE))
}

fit_simple_score <- function(x, y, top_k) {
  ranked <- rank_simple_features(x, y)
  active <- utils::head(ranked, min(top_k, length(ranked)))
  effect <- colMeans(x[y == 1, active, drop = FALSE]) -
    colMeans(x[y == 0, active, drop = FALSE])
  directions <- ifelse(effect >= 0, 1, -1)
  names(directions) <- active
  composite <- rowMeans(sweep(x[, active, drop = FALSE], 2, directions, "*"))
  model <- suppressWarnings(stats::glm(y ~ composite, family = stats::binomial()))
  list(model = model, active = active, directions = directions)
}

predict_simple_score <- function(fit, x, type = c("response", "link")) {
  type <- match.arg(type)
  composite <- rowMeans(sweep(
    x[, fit$active, drop = FALSE], 2, fit$directions, "*"
  ))
  stats::predict(fit$model, newdata = data.frame(composite = composite), type = type)
}

tune_simple_pathway <- function(x, y, ids, top_k_grid, inner_folds, seed,
                                correlation_threshold) {
  blocks <- build_inner_blocks(
    x, y, ids, inner_folds, seed, correlation_threshold
  )
  auc <- vapply(top_k_grid, function(top_k) {
    predictions <- rep(NA_real_, nrow(x))
    for (block in blocks) {
      fit <- fit_simple_score(block$train, block$y_train, top_k)
      predictions[block$assessment_index] <- predict_simple_score(
        fit, block$assessment, type = "response"
      )
    }
    binary_auc(ifelse(y == 1, "DR", "DM_NO_DR"), predictions, "DR")
  }, numeric(1))
  best <- select_best_auc(auc, top_k_grid, prefer = "smaller")
  data.frame(
    top_k = top_k_grid[[best]], inner_auroc = auc[[best]],
    stringsAsFactors = FALSE
  )
}

fit_locked_pathway_algorithm <- function(algorithm, prepared, y, tuning) {
  if (algorithm == "simple_unpenalized_pathway_score") {
    fit <- fit_simple_score(prepared$train, y, tuning$top_k[[1]])
    probability <- predict_simple_score(fit, prepared$assessment, "response")
    link <- predict_simple_score(fit, prepared$assessment, "link")
    slope <- stats::coef(fit$model)[["composite"]]
    coefficient <- setNames(rep(0, length(prepared$retained)), prepared$retained)
    coefficient[fit$active] <- slope * fit$directions / length(fit$active)
    return(list(
      fit = fit, probability = probability, link = link,
      coefficient = coefficient, intercept = stats::coef(fit$model)[["(Intercept)"]],
      active = fit$active
    ))
  }
  fit <- glmnet::glmnet(
    prepared$train, y, family = "binomial", alpha = tuning$alpha[[1]],
    lambda = tuning$lambda[[1]], standardize = FALSE
  )
  probability <- as.numeric(predict(
    fit, newx = prepared$assessment, s = tuning$lambda[[1]], type = "response"
  ))
  link <- as.numeric(predict(
    fit, newx = prepared$assessment, s = tuning$lambda[[1]], type = "link"
  ))
  coefficients <- as.matrix(stats::coef(fit, s = tuning$lambda[[1]]))[, 1]
  intercept <- unname(coefficients[["(Intercept)"]])
  coefficients <- coefficients[names(coefficients) != "(Intercept)"]
  active <- names(coefficients)[abs(coefficients) > 1e-8]
  list(
    fit = fit, probability = probability, link = link,
    coefficient = coefficients, intercept = intercept, active = active
  )
}

predict_locked_pathway_algorithm <- function(algorithm, locked, x,
                                             type = c("response", "link")) {
  type <- match.arg(type)
  x <- as.matrix(x)[, locked$prepared$retained, drop = FALSE]
  x <- sweep(sweep(x, 2, locked$prepared$center, "-"), 2,
             locked$prepared$scale, "/")
  if (algorithm == "simple_unpenalized_pathway_score") {
    return(as.numeric(predict_simple_score(locked$model, x, type)))
  }
  as.numeric(predict(
    locked$model, newx = x, s = locked$tuning$lambda[[1]], type = type
  ))
}

choose_pathway_algorithm <- function(repeat_performance, tolerance = 0.01) {
  means <- aggregate(auroc ~ algorithm, repeat_performance, mean)
  best <- max(means$auroc)
  candidates <- means$algorithm[means$auroc >= best - tolerance]
  priority <- c(
    "simple_unpenalized_pathway_score", "ridge_logistic",
    "elastic_net_logistic"
  )
  selected <- priority[priority %in% candidates][[1]]
  list(selected = selected, mean_performance = means, best = best)
}

locked_youden_cutoff <- function(truth, probability, positive = "DR") {
  values <- sort(unique(probability))
  thresholds <- c(max(values) + .Machine$double.eps, values)
  rows <- lapply(thresholds, function(threshold) {
    predicted <- probability >= threshold
    actual <- truth == positive
    sensitivity <- sum(predicted & actual) / sum(actual)
    specificity <- sum(!predicted & !actual) / sum(!actual)
    data.frame(
      threshold = threshold, sensitivity = sensitivity,
      specificity = specificity, youden_j = sensitivity + specificity - 1,
      balance_gap = abs(sensitivity - specificity), stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, rows)
  result <- result[result$youden_j >= max(result$youden_j) - 1e-12, , drop = FALSE]
  result <- result[result$balance_gap <= min(result$balance_gap) + 1e-12, , drop = FALSE]
  result[which.max(result$threshold), , drop = FALSE]
}

median_pairwise_jaccard <- function(active_sets) {
  if (length(active_sets) < 2L) return(NA_real_)
  pairs <- utils::combn(seq_along(active_sets), 2)
  values <- apply(pairs, 2, function(ix) {
    union_n <- length(union(active_sets[[ix[[1]]]], active_sets[[ix[[2]]]]))
    if (!union_n) return(1)
    length(intersect(active_sets[[ix[[1]]]], active_sets[[ix[[2]]]])) / union_n
  })
  stats::median(values)
}
