#!/usr/bin/env Rscript

source(file.path("R", "utils.R"))
root <- project_root()

datasets <- c("GSE221521", "GSE189005", "GSE185011", "GSE160306")
metadata <- utils::read.csv(
  file.path(root, "metadata", "sample_metadata.csv"), stringsAsFactors = FALSE
)
signatures <- utils::read.csv(
  file.path(root, "literature", "signatures.csv"), stringsAsFactors = FALSE
)

contrast_definitions <- data.frame(
  contrast_id = c(
    "DR_vs_DM_NO_DR", "DR_vs_HC", "DR_vs_DN", "DR_vs_DPN",
    "DR_vs_all_non_DR_diabetic"
  ),
  positive_group = "DR",
  negative_groups = c("DM_NO_DR", "HC", "DN", "DPN", "DM_NO_DR;DN;DPN"),
  primary_contrast = c(TRUE, FALSE, FALSE, FALSE, FALSE),
  stringsAsFactors = FALSE
)

rows <- list()
k <- 0L
for (dataset_id in datasets) {
  coverage_path <- file.path(
    root, "results", "qc", paste0("signature_coverage_", tolower(dataset_id), ".csv")
  )
  if (!file.exists(coverage_path)) stop("Missing coverage audit: ", coverage_path)
  coverage <- utils::read.csv(coverage_path, stringsAsFactors = FALSE)
  cohort <- metadata[metadata$dataset_id == dataset_id & metadata$included, , drop = FALSE]
  groups_present <- unique(cohort$group_harmonized)

  for (i in seq_len(nrow(coverage))) {
    signature_id <- coverage$signature_id[[i]]
    signature <- signatures[signatures$signature_id == signature_id, , drop = FALSE]
    complete_formula <- all(!is.na(signature$coefficient))
    for (j in seq_len(nrow(contrast_definitions))) {
      definition <- contrast_definitions[j, ]
      requested_negative <- strsplit(definition$negative_groups, ";", fixed = TRUE)[[1]]
      available_negative <- intersect(requested_negative, groups_present)
      contrast_available <- "DR" %in% groups_present && length(available_negative) > 0L
      if (definition$contrast_id == "DR_vs_all_non_DR_diabetic") {
        contrast_available <- contrast_available &&
          any(available_negative %in% c("DN", "DPN"))
      }
      positive_n <- sum(cohort$group_harmonized == "DR")
      negative_n <- sum(cohort$group_harmonized %in% available_negative)
      coverage_eligible <- coverage$coverage_class[[i]] %in% c("primary", "primary_flagged")
      lineage_eligible <- isTRUE(coverage$lineage_eligible[[i]])
      released <- contrast_available && coverage_eligible && lineage_eligible
      reason <- if (!contrast_available) {
        "contrast_unavailable_or_not_distinct"
      } else if (!coverage_eligible) {
        "coverage_below_primary_gate"
      } else if (!lineage_eligible) {
        "lineage_or_tissue_ineligible"
      } else {
        "released_before_performance_inspection"
      }
      k <- k + 1L
      rows[[k]] <- data.frame(
        dataset_id = dataset_id,
        signature_id = signature_id,
        paper_id = coverage$paper_id[[i]],
        contrast_id = definition$contrast_id,
        positive_group = definition$positive_group,
        negative_groups_requested = definition$negative_groups,
        negative_groups_available = paste(available_negative, collapse = ";"),
        positive_n = positive_n,
        negative_n = negative_n,
        primary_contrast = definition$primary_contrast,
        score_method = if (complete_formula) "published_linear_formula" else "directional_rank_score",
        score_orientation = "higher_is_more_DR",
        coverage = coverage$coverage[[i]],
        coverage_class = coverage$coverage_class[[i]],
        lineage_class = coverage$lineage_class[[i]],
        contrast_available = contrast_available,
        coverage_eligible = coverage_eligible,
        lineage_eligible = lineage_eligible,
        release_performance = released,
        evaluation_tier = if (released && definition$primary_contrast) {
          "primary"
        } else if (released) {
          "secondary"
        } else {
          "not_released"
        },
        release_reason = reason,
        stringsAsFactors = FALSE
      )
    }
  }
}

grid <- do.call(rbind, rows)
grid <- grid[order(grid$dataset_id, grid$signature_id, grid$contrast_id), ]
write_csv_atomic(grid, file.path(root, "results", "qc", "phase4_evaluation_grid.csv"))
cat(sprintf(
  "Phase 4 grid frozen: %d rows, %d primary and %d secondary evaluations released.\n",
  nrow(grid), sum(grid$evaluation_tier == "primary"),
  sum(grid$evaluation_tier == "secondary")
))
