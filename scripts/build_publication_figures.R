#!/usr/bin/env Rscript

# Publication-grade figure suite for the frozen DR circulating-transcriptome benchmark.
# This script only visualizes prespecified outputs already created by the analysis pipeline.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

read_csv <- function(path) utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)

main_dir <- file.path("results", "figures")
supp_dir <- file.path(main_dir, "supplementary")
source_dir <- file.path(main_dir, "source_data")
dir.create(main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(source_dir, c(
  "Figure1C_lineage_matrix.csv",
  "Figure1D_analysis_modules.csv",
  "Figure2D_evaluable_signatures.csv"
)))

write_source <- function(x, name) {
  utils::write.csv(x, file.path(source_dir, name), row.names = FALSE, na = "")
}

save_figure <- function(plot, stem, width, height, dpi = 450, tiff_dpi = 600) {
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = width, height = height,
                  units = "in", device = grDevices::cairo_pdf, bg = "white")
  ggplot2::ggsave(paste0(stem, ".png"), plot, width = width, height = height,
                  units = "in", dpi = dpi, bg = "white")
  ggplot2::ggsave(paste0(stem, ".tif"), plot, width = width, height = height,
                  units = "in", dpi = tiff_dpi, compression = "lzw", bg = "white")
}

NAVY <- "#1F4E79"
BLUE <- "#2C7FB8"
TEAL <- "#1B9E77"
ORANGE <- "#D95F02"
PURPLE <- "#756BB1"
RED <- "#B2182B"
GOLD <- "#D9A400"
MID <- "#6B7280"
LIGHT <- "#E9EEF3"
DARK <- "#17212B"

group_palette <- c(HC = "#6B7280", DM_NO_DR = BLUE, DR = ORANGE,
                   DN = TEAL, DPN = PURPLE)
stage_palette <- c(Ctrl = "#6B7280", DM = BLUE, NPDR = TEAL,
                   `NPDR+DME` = GOLD, `PDR+DME` = ORANGE)

theme_pub <- function(base_size = 8.3) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(colour = DARK),
      # Panel headings belong in the manuscript legend, not inside the graphic.
      # Keep only panel tags, axes, legends, and scientifically necessary labels.
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.tag = element_text(face = "bold", size = base_size + 2.7, colour = DARK),
      plot.tag.position = c(0.020, 0.996),
      axis.title = element_text(face = "bold", size = base_size),
      axis.text = element_text(size = base_size - 0.4, colour = DARK),
      strip.background = element_rect(fill = "#EEF3F7", colour = NA),
      strip.text = element_text(face = "bold", colour = DARK, size = base_size - 0.1),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(colour = "#E5E7EB", linewidth = 0.28),
      legend.title = element_text(face = "bold"),
      legend.key.height = grid::unit(0.34, "cm"),
      legend.key.width = grid::unit(0.45, "cm"),
      plot.margin = margin(7, 7, 7, 7)
    )
}

theme_matrix <- function(base_size = 8.1) {
  theme_pub(base_size) +
    theme(panel.grid = element_blank(), axis.title = element_blank(),
          axis.ticks = element_blank())
}

forest_panel <- function(data, x, xmin, xmax, y, colour = NULL, xref = 0.5,
                         xlim = NULL, title = NULL, subtitle = NULL, xlab = NULL) {
  p <- ggplot(data, aes(x = .data[[x]], y = .data[[y]])) +
    geom_vline(xintercept = xref, linetype = 2, colour = "#89939E", linewidth = 0.42)
  if (is.null(colour)) {
    p <- p +
      geom_errorbar(aes(xmin = .data[[xmin]], xmax = .data[[xmax]]),
                    orientation = "y", width = 0.12, linewidth = 0.46, colour = NAVY) +
      geom_point(size = 2.15, colour = NAVY)
  } else {
    p <- p +
      geom_errorbar(aes(xmin = .data[[xmin]], xmax = .data[[xmax]], colour = .data[[colour]]),
                    orientation = "y", width = 0.12, linewidth = 0.46) +
      geom_point(aes(colour = .data[[colour]]), size = 2.15)
  }
  p <- p + labs(title = title, subtitle = subtitle, x = xlab, y = NULL) + theme_pub()
  if (!is.null(xlim)) p <- p + coord_cartesian(xlim = xlim)
  p
}

cohorts <- read_csv(file.path("metadata", "cohort_manifest.csv"))
classes <- read_csv(file.path("results", "signatures", "specificity_classification.csv"))
sig_names <- stats::setNames(classes$signature_name, classes$signature_id)
sig_order <- classes$signature_name
benchmark <- read_csv(file.path("results", "signatures", "benchmark_performance.csv"))
lineage <- read_csv(file.path("literature", "signature_dataset_lineage.csv"))
lineage$signature_name <- unname(sig_names[lineage$signature_id])

# -------------------------------------------------------------------------
# MAIN FIGURE 1: evidence acquisition, cohort roles, lineage, analysis map
# -------------------------------------------------------------------------
pubmed <- read_csv(file.path("literature", "pubmed_candidate_metadata.csv"))
queue <- read_csv(file.path("literature", "signature_extraction_queue.csv"))
genes <- read_csv(file.path("literature", "signatures.csv"))

flow <- data.frame(
  x = c(1, 2.15, 3.35, 4.55), y = 1,
  label = c(
    sprintf("%d PubMed records\nfrom frozen queries", length(unique(pubmed$pmid))),
    sprintf("%d full-text reports\nmanually audited", nrow(queue)),
    sprintf("%d reconstructed signatures\n%d unique genes", length(unique(genes$signature_id)), length(unique(genes$gene_symbol))),
    "Lineage-eligible\ncohort-by-signature tests"
  ),
  stage = c("Search", "Audit", "Reconstruction", "Evaluation"),
  stringsAsFactors = FALSE
)
p1a <- ggplot(flow, aes(x, y)) +
  geom_segment(data = data.frame(x = c(1, 2.15, 3.35), xend = c(2.15, 3.35, 4.55)),
               aes(x = x, xend = xend, y = 1, yend = 1), inherit.aes = FALSE,
               arrow = grid::arrow(type = "closed", length = grid::unit(0.07, "in")),
               colour = "#9AA5B1", linewidth = 0.6) +
  geom_label(aes(label = label, fill = stage), size = 2.25, lineheight = 0.95,
             linewidth = 0, label.padding = grid::unit(0.20, "lines"),
             colour = DARK, fontface = "bold") +
  scale_fill_manual(values = c(Search = "#DCEAF4", Audit = "#D8EFE7",
                               Reconstruction = "#F7E7D6", Evaluation = "#E8E1F4")) +
  coord_cartesian(xlim = c(0.45, 5.10), ylim = c(0.75, 1.25), clip = "off") +
  labs(title = "Evidence acquisition and signature reconstruction") +
  theme_void(base_family = "sans", base_size = 8.2) +
  theme(plot.title = element_blank(), plot.subtitle = element_blank(),
        legend.position = "none", plot.margin = margin(8, 6, 4, 6))

role_labels <- c(
  primary_discovery = "Pathway discovery",
  external_validation_and_dn_specificity = "External + DN specificity",
  small_sample_complication_stress_test = "DN/DPN stress test",
  donor_aware_retinal_concordance = "Retinal concordance"
)
cohort_plot <- cohorts
cohort_plot$role <- unname(role_labels[cohort_plot$locked_role])
cohort_plot$sample_label <- ifelse(cohort_plot$dataset_id == "GSE160306",
                                   "79 samples / 43 donors", paste0("n = ", cohort_plot$observed_n))
cohort_plot$dataset_id <- factor(cohort_plot$dataset_id,
                                 levels = c("GSE221521", "GSE189005", "GSE185011", "GSE160306"))
p1b <- ggplot(cohort_plot, aes(1, dataset_id)) +
  geom_tile(aes(fill = locked_role), width = 0.96, height = 0.86, colour = "white", linewidth = 1.0) +
  geom_text(aes(label = paste(role, sample_label, sep = "\n")), lineheight = 1.05,
            size = 2.15, fontface = "bold", colour = DARK) +
  scale_fill_manual(values = c(primary_discovery = "#DCEAF4",
                               external_validation_and_dn_specificity = "#D8EFE7",
                               small_sample_complication_stress_test = "#F7E7D6",
                               donor_aware_retinal_concordance = "#E8E1F4")) +
  scale_x_continuous(NULL, breaks = NULL) +
  labs(title = "Frozen cohort roles", y = NULL) +
  theme_matrix(7.5) + theme(legend.position = "none", axis.text.y = element_text(face = "bold", size = 6.7))

lineage$lineage_class <- factor(lineage$lineage_class,
                                levels = c("independent", "partially_contaminated", "reused"))
lineage$dataset_id <- factor(lineage$dataset_id,
                             levels = c("GSE221521", "GSE189005", "GSE185011", "GSE160306"))
lineage$signature_name <- factor(lineage$signature_name, levels = rev(sig_order))
lineage$cell <- ifelse(lineage$eligible_for_primary_evaluation, "PRIMARY", ifelse(lineage$dataset_id == "GSE160306", "TISSUE", ""))
p1c <- ggplot(lineage, aes(dataset_id, signature_name, fill = lineage_class)) +
  geom_tile(colour = "white", linewidth = 0.48) +
  geom_text(aes(label = cell), size = 2.0, fontface = "bold", colour = DARK) +
  scale_fill_manual(values = c(independent = "#A9D6C5", partially_contaminated = "#F5C27A", reused = "#D5D9DE"),
                    labels = c("Independent", "Partially contaminated", "Reused"), drop = FALSE) +
  labs(title = "Dataset lineage and permitted use", fill = "Lineage") +
  theme_matrix() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

analysis_map <- data.frame(
  module = factor(c("Published signatures", "Pathway model", "Retinal analysis", "Final interpretation"),
                  levels = rev(c("Published signatures", "Pathway model", "Retinal analysis", "Final interpretation"))),
  check = c("Transportability + matched null", "Repeated nested CV + zero recalibration",
            "Donor-aware stage/region models", "Prespecified multi-gate classification"),
  status = c("9 signatures", "34 active pathways", "43 donors", "No diagnostic claim"),
  stringsAsFactors = FALSE
)
p1d <- ggplot(analysis_map, aes(1, module)) +
  geom_tile(fill = "#F4F6F8", colour = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(check, "\n", status)), hjust = 0.5, size = 2.45, lineheight = 1.05) +
  scale_x_continuous(NULL, breaks = NULL) +
  labs(title = "Analysis modules", y = NULL) +
  theme_matrix() + theme(axis.text.y = element_text(face = "bold"))

write_source(flow, "Figure1A_evidence_flow.csv")
write_source(cohort_plot, "Figure1B_cohort_roles.csv")
write_source(analysis_map, "Figure1C_analysis_modules.csv")
write_source(lineage, "Figure1D_lineage_matrix.csv")
fig1 <- p1a / (p1b | p1d) / p1c + plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(0.40, 0.92, 1.48), widths = c(1.10, 0.90))
save_figure(fig1, file.path(main_dir, "Figure1_study_design_and_lineage"), 6.69, 7.05)

# -------------------------------------------------------------------------
# MAIN FIGURE 2: composition, frozen QC, coverage, evaluability
# -------------------------------------------------------------------------
groups <- read_csv(file.path("results", "qc", "observed_group_counts.csv"))
groups$dataset_id <- factor(groups$dataset_id, levels = levels(cohort_plot$dataset_id))
groups$group_harmonized <- factor(groups$group_harmonized, levels = names(group_palette))
totals <- aggregate(observed_n ~ dataset_id, groups, sum)
p2a <- ggplot(groups, aes(dataset_id, observed_n, fill = group_harmonized)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.35) +
  geom_text(aes(label = ifelse(observed_n >= 8, observed_n, "")), position = position_stack(vjust = 0.5),
            colour = "white", fontface = "bold", size = 2.35) +
  geom_text(data = totals, aes(dataset_id, observed_n, label = paste0("n=", observed_n)),
            inherit.aes = FALSE, vjust = -0.35, size = 2.35, fontface = "bold") +
  scale_fill_manual(values = group_palette, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(title = "Cohort composition", x = NULL, y = "Samples", fill = "Group") +
  theme_pub() + theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

rna_qc <- read_csv(file.path("results", "qc", "rnaseq_sample_qc.csv"))
arr_qc <- read_csv(file.path("results", "qc", "gse189005_rma_sample_qc.csv"))
arr_qc$dataset_id <- "GSE189005"
flag_rows <- rbind(rna_qc[c("dataset_id", "sample_id", "technical_flag_any")],
                   arr_qc[c("dataset_id", "sample_id", "technical_flag_any")])
flag_summary <- do.call(rbind, lapply(split(flag_rows, flag_rows$dataset_id), function(z) {
  data.frame(dataset_id = z$dataset_id[1], n = nrow(z), flagged_n = sum(as.logical(z$technical_flag_any)),
             flagged_fraction = mean(as.logical(z$technical_flag_any)))
}))
flag_summary$dataset_id <- factor(flag_summary$dataset_id, levels = levels(cohort_plot$dataset_id))
p2b <- ggplot(flag_summary, aes(dataset_id, flagged_fraction)) +
  geom_col(width = 0.60, fill = ORANGE) +
  geom_text(aes(label = sprintf("%d/%d", flagged_n, n)), vjust = -0.35, size = 2.6, fontface = "bold") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 0.4, 0.1)) +
  coord_cartesian(ylim = c(0, 0.50)) +
  labs(title = "Frozen technical flags", subtitle = "Sensitivity exclusion only; no post-hoc deletion",
       x = NULL, y = "Flagged samples") +
  theme_pub() + theme(axis.text.x = element_text(angle = 25, hjust = 1))

coverage_files <- file.path("results", "qc", paste0("signature_coverage_", tolower(c("GSE221521", "GSE189005", "GSE185011", "GSE160306")), ".csv"))
coverage <- do.call(rbind, lapply(coverage_files, read_csv))
coverage$signature_name <- unname(sig_names[coverage$signature_id])
coverage$signature_name <- factor(coverage$signature_name, levels = rev(sig_order))
coverage$dataset_id <- factor(coverage$dataset_id, levels = levels(cohort_plot$dataset_id))
p2c <- ggplot(coverage, aes(dataset_id, signature_name, fill = coverage)) +
  geom_tile(colour = "white", linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * coverage), colour = coverage > 0.62), size = 2.2, fontface = "bold") +
  scale_fill_gradientn(colours = c("#F3F6F8", "#9ECAE1", NAVY), limits = c(0, 1),
                       labels = scales::percent_format()) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = DARK), guide = "none") +
  labs(title = "Measured-gene coverage", fill = "Coverage") +
  theme_matrix() + theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

eval_counts <- aggregate(signature_id ~ dataset_id + evaluation_tier, benchmark, length)
names(eval_counts)[3] <- "released_evaluations"
eval_counts$dataset_id <- factor(eval_counts$dataset_id, levels = levels(cohort_plot$dataset_id))
eval_counts$evaluation_tier <- factor(eval_counts$evaluation_tier, levels = c("primary", "secondary"),
                                      labels = c("Primary DR vs DM", "Secondary specificity"))
p2d <- ggplot(eval_counts, aes(evaluation_tier, dataset_id, fill = released_evaluations)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = released_evaluations), size = 3.0, fontface = "bold") +
  scale_fill_gradient(low = "#EEF3F7", high = TEAL,
                      limits = c(0, max(eval_counts$released_evaluations))) +
  labs(title = "Released benchmark evaluations", fill = "Evaluations") +
  theme_matrix() + theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

write_source(groups, "Figure2A_group_counts.csv")
write_source(flag_summary, "Figure2B_technical_flags.csv")
write_source(coverage, "Figure2C_signature_coverage.csv")
write_source(eval_counts, "Figure2D_released_evaluations.csv")
fig2 <- (p2a | p2b) / (p2c | p2d) + plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(0.92, 1.35), widths = c(1.28, 0.82))
save_figure(fig2, file.path(main_dir, "Figure2_cohort_qc_and_coverage"), 6.69, 7.38)

# -------------------------------------------------------------------------
# MAIN FIGURE 3: primary performance, random-set calibration, sensitivity
# -------------------------------------------------------------------------
primary <- benchmark[benchmark$evaluation_tier == "primary", ]
primary$signature_name <- unname(sig_names[primary$signature_id])
primary$signature_name <- factor(primary$signature_name, levels = rev(sig_order))
primary$dataset_id <- factor(primary$dataset_id, levels = c("GSE221521", "GSE189005", "GSE185011"))
primary$direction <- ifelse(primary$observed_direction == "concordant_higher_in_DR", "Concordant", "Reversed")
pd <- position_dodge(width = 0.56)
p3a <- ggplot(primary, aes(auroc, signature_name, colour = dataset_id, shape = direction)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "#89939E") +
  geom_errorbar(aes(xmin = auroc_ci_low, xmax = auroc_ci_high), orientation = "y",
                position = pd, width = 0.13, linewidth = 0.42) +
  geom_point(position = pd, size = 2.25, stroke = 0.7) +
  scale_colour_manual(values = c(GSE221521 = NAVY, GSE189005 = TEAL, GSE185011 = ORANGE)) +
  scale_shape_manual(values = c(Concordant = 16, Reversed = 4)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(title = "Independent primary evaluations", subtitle = "AUROC and 2,000-bootstrap 95% intervals",
       x = "AUROC: DR vs diabetes without DR", y = NULL, colour = "Cohort", shape = "Direction") +
  theme_pub() + theme(legend.position = "bottom", legend.text = element_text(size = 6.5)) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

random_sum <- read_csv(file.path("results", "signatures", "random_gene_set_summary.csv"))
random_sum$signature_name <- unname(sig_names[random_sum$signature_id])
random_sum$signature_name <- factor(random_sum$signature_name, levels = rev(sig_order))
random_sum$dataset_id <- factor(random_sum$dataset_id, levels = levels(primary$dataset_id))
p3b <- ggplot(random_sum, aes(observed_percentile, signature_name, colour = dataset_id)) +
  geom_vline(xintercept = 0.95, linetype = 2, colour = RED, linewidth = 0.45) +
  geom_segment(aes(x = 0.5, xend = observed_percentile, yend = signature_name), colour = "#D8DEE5", linewidth = 0.7) +
  geom_point(size = 2.35) +
  scale_colour_manual(values = c(GSE221521 = NAVY, GSE189005 = TEAL, GSE185011 = ORANGE)) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  labs(title = "Expression-matched random-set calibration", subtitle = "Observed percentile among 500 matched gene sets",
       x = "Observed AUROC percentile", y = NULL, colour = "Cohort") +
  theme_pub() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "none")

sens <- read_csv(file.path("results", "signatures", "benchmark_sensitivity.csv"))
sens$signature_name <- unname(sig_names[sens$signature_id])
sens$signature_name <- factor(sens$signature_name, levels = rev(sig_order))
sens$analysis <- ifelse(sens$sensitivity_analysis == "highest_iqr_duplicate_collapse", "Highest-IQR collapse", "Technical flags excluded")
sens$analysis <- paste(sens$dataset_id, sens$analysis, sep = "\n")
sens$analysis <- factor(sens$analysis, levels = unique(sens$analysis))
p3c <- ggplot(sens, aes(analysis, signature_name, fill = auroc_change)) +
  geom_tile(colour = "white", linewidth = 0.42) +
  geom_point(aes(shape = direction_stable), size = 1.75, colour = DARK) +
  scale_fill_gradient2(low = "#3B7EA1", mid = "white", high = "#C95A49", midpoint = 0, limits = c(-0.35, 0.35), oob = scales::squish) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4), labels = c(`TRUE` = "Stable", `FALSE` = "Reversed")) +
  labs(title = "Primary-estimate sensitivity", subtitle = "Tile = AUROC change; symbol = direction stability",
       fill = "AUROC change", shape = "Direction") +
  theme_matrix() + theme(axis.text.x = element_text(angle = 34, hjust = 1, size = 6.4), legend.position = "bottom")

write_source(primary, "Figure3A_primary_performance.csv")
write_source(random_sum, "Figure3B_random_set_summary.csv")
write_source(sens, "Figure3C_primary_sensitivity.csv")
fig3 <- (p3a | p3b) / p3c + plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(1, 1.08), widths = c(1.38, 0.72))
save_figure(fig3, file.path(main_dir, "Figure3_signature_transportability"), 6.69, 7.61)

# -------------------------------------------------------------------------
# MAIN FIGURE 4: specificity stress tests and final evidence classes
# -------------------------------------------------------------------------
secondary <- benchmark[benchmark$evaluation_tier == "secondary", ]
secondary$signature_name <- unname(sig_names[secondary$signature_id])
secondary$signature_name <- factor(secondary$signature_name, levels = rev(sig_order))
secondary$comparator <- ifelse(secondary$contrast_id == "DR_vs_HC", "Healthy controls",
                               ifelse(secondary$contrast_id == "DR_vs_DN", "Diabetic nephropathy",
                                      ifelse(secondary$contrast_id == "DR_vs_DPN", "Diabetic neuropathy",
                                             "All non-DR diabetes")))
secondary$comparator <- factor(secondary$comparator,
                               levels = c("Healthy controls", "All non-DR diabetes", "Diabetic nephropathy", "Diabetic neuropathy"))
secondary$dataset_id <- factor(secondary$dataset_id, levels = c("GSE221521", "GSE189005", "GSE185011"))
p4a <- ggplot(secondary, aes(auroc, signature_name, colour = dataset_id)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "#89939E") +
  geom_errorbar(aes(xmin = auroc_ci_low, xmax = auroc_ci_high), orientation = "y",
                width = 0.10, linewidth = 0.36, position = position_dodge(width = 0.50)) +
  geom_point(size = 1.85, position = position_dodge(width = 0.50)) +
  facet_wrap(~comparator, nrow = 1) +
  scale_colour_manual(values = c(GSE221521 = NAVY, GSE189005 = TEAL, GSE185011 = ORANGE), drop = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(title = "Complication and health-control stress tests", x = "AUROC", y = NULL, colour = "Cohort") +
  theme_pub(7.2) + theme(legend.position = "bottom", axis.text.y = element_text(size = 6.3),
                         strip.text = element_text(size = 6.3))

gate_specs <- list(
  `DR vs DM` = classes$primary_supported_any,
  `DR vs HC` = classes$health_control_supported,
  `DR vs DN` = classes$dn_separation_supported,
  `DR vs DPN` = classes$dpn_separation_supported,
  `Matched null` = classes$matched_random_supported,
  `Valid cutoff` = classes$valid_locked_cutoff,
  `Direction stable` = !classes$direction_instability
)
gate_matrix <- do.call(rbind, lapply(names(gate_specs), function(g) data.frame(
  signature_name = classes$signature_name, gate = g, pass = as.logical(gate_specs[[g]]))))
gate_matrix$signature_name <- factor(gate_matrix$signature_name, levels = rev(sig_order))
gate_matrix$gate <- factor(gate_matrix$gate, levels = names(gate_specs))
p4b <- ggplot(gate_matrix, aes(gate, signature_name, fill = pass)) +
  geom_tile(colour = "white", linewidth = 0.48) +
  geom_text(aes(label = ifelse(pass, "Y", "")), size = 2.7, fontface = "bold", colour = "white") +
  scale_fill_manual(values = c(`TRUE` = TEAL, `FALSE` = "#EEF1F4"), labels = c("Not supported", "Supported")) +
  labs(title = "Prespecified evidence gates", fill = NULL) +
  theme_matrix() + theme(axis.text.x = element_text(angle = 32, hjust = 1), legend.position = "bottom")

class_colours <- c(`insufficient evidence` = "#A6ADB4", `general diabetes signal` = BLUE,
                   `unstable/non-transportable` = ORANGE)
class_plot <- classes
class_plot$signature_name <- factor(class_plot$signature_name, levels = rev(sig_order))
class_plot$short_class <- c(`insufficient evidence` = "Insufficient",
                            `general diabetes signal` = "General diabetes",
                            `unstable/non-transportable` = "Unstable")[class_plot$specificity_category]
p4c <- ggplot(class_plot, aes(1, signature_name, fill = specificity_category)) +
  geom_tile(colour = "white", linewidth = 0.48) +
  geom_text(aes(label = short_class), size = 2.35, fontface = "bold",
            colour = ifelse(class_plot$specificity_category == "insufficient evidence", DARK, "white")) +
  scale_fill_manual(values = class_colours) +
  scale_x_continuous(NULL, breaks = NULL) +
  labs(title = "Evidence-class conclusion", x = NULL, y = NULL) +
  theme_matrix() + theme(axis.text.y = element_blank(), legend.position = "none")

write_source(secondary, "Figure4A_secondary_performance.csv")
write_source(gate_matrix, "Figure4B_specificity_gates.csv")
write_source(class_plot, "Figure4C_specificity_classes.csv")
fig4 <- p4a / (p4b | p4c) + plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(1.35, 1), widths = c(1.30, 0.80))
save_figure(fig4, file.path(main_dir, "Figure4_complication_specificity"), 6.69, 7.46)

# -------------------------------------------------------------------------
# MAIN FIGURE 5: pathway model learning, stability, external failure, gates
# -------------------------------------------------------------------------
alg <- read_csv(file.path("results", "pathway", "nested_algorithm_performance.csv"))
alg_labels <- c(simple_unpenalized_pathway_score = "Simple score", ridge_logistic = "Ridge logistic",
                elastic_net_logistic = "Elastic net")
alg$algorithm_label <- unname(alg_labels[alg$algorithm])
alg$algorithm_label <- factor(alg$algorithm_label, levels = rev(unname(alg_labels)))
rep_perf <- read_csv(file.path("results", "pathway", "nested_repeat_performance.csv"))
rep_perf$algorithm_label <- unname(alg_labels[rep_perf$algorithm])
p5a <- ggplot() +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "#89939E") +
  geom_jitter(data = rep_perf, aes(auroc, algorithm_label), height = 0.10, width = 0,
              size = 0.85, alpha = 0.35, colour = MID) +
  geom_errorbar(data = alg, aes(aggregate_oof_auroc, algorithm_label,
                                xmin = aggregate_oof_auroc_ci_low, xmax = aggregate_oof_auroc_ci_high,
                                colour = selected), orientation = "y", width = 0.14, linewidth = 0.55) +
  geom_point(data = alg, aes(aggregate_oof_auroc, algorithm_label, colour = selected), size = 2.5) +
  scale_colour_manual(values = c(`TRUE` = ORANGE, `FALSE` = NAVY), labels = c("Candidate", "Selected")) +
  coord_cartesian(xlim = c(0.48, 0.83)) +
  labs(title = "Repeated nested-CV learning", x = "Out-of-fold AUROC", y = NULL, colour = NULL) +
  theme_pub() + theme(legend.position = "bottom")

coef <- read_csv(file.path("results", "pathway", "final_model_coefficients.csv"))
stab <- read_csv(file.path("results", "pathway", "final_model_stability.csv"))
coef_stab <- merge(coef, stab, by = "pathway_id")
coef_stab$pathway_label <- gsub("^[A-Z]+__", "", coef_stab$pathway_id)
coef_stab$pathway_label <- gsub("^HALLMARK_", "", coef_stab$pathway_label)
coef_stab$pathway_label <- gsub("_", " ", coef_stab$pathway_label)
coef_stab <- coef_stab[order(abs(coef_stab$coefficient_standardized), decreasing = TRUE), ][1:12, ]
coef_stab$pathway_label <- factor(coef_stab$pathway_label, levels = rev(coef_stab$pathway_label))
p5b <- ggplot(coef_stab, aes(coefficient_standardized, pathway_label,
                             size = selection_frequency, colour = sign_stability)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#89939E") +
  geom_segment(aes(x = 0, xend = coefficient_standardized, yend = pathway_label), colour = "#CED5DC", linewidth = 0.55) +
  geom_point() +
  scale_colour_gradient(low = ORANGE, high = TEAL, limits = c(0.5, 1)) +
  scale_size(range = c(1.4, 3.7), limits = c(0, 1)) +
  labs(title = "Top locked coefficients", subtitle = "Size = outer-model selection; colour = sign stability",
       x = "Standardized ridge coefficient", y = NULL, size = "Selection", colour = "Sign stability") +
  theme_pub(7.5) + theme(legend.position = "bottom", axis.text.y = element_text(size = 6.5)) +
  guides(size = "none", colour = guide_colourbar(title.position = "top", barwidth = grid::unit(3.2, "cm"),
                                                   barheight = grid::unit(0.25, "cm")))

external <- read_csv(file.path("results", "pathway", "external_performance.csv"))
external <- external[external$contrast == "DR_vs_DM_NO_DR", ]
external$model_label <- "Locked primary"
variants <- read_csv(file.path("results", "sensitivity", "pathway_variant_external_performance.csv"))
variants$model_label <- ifelse(variants$variant == "hallmark_only_all_samples", "Hallmark only", "Flags excluded")
ext_plot <- rbind(external[c("dataset_id", "model_label", "auroc", "auroc_ci_low", "auroc_ci_high")],
                  variants[c("dataset_id", "model_label", "auroc", "auroc_ci_low", "auroc_ci_high")])
ext_plot$model_label <- factor(ext_plot$model_label, levels = c("Flags excluded", "Hallmark only", "Locked primary"))
p5c <- forest_panel(ext_plot, "auroc", "auroc_ci_low", "auroc_ci_high", "model_label",
                    xref = 0.5, xlim = c(0, 1), title = "External performance",
                    subtitle = "No external recalibration", xlab = "AUROC") +
  facet_wrap(~dataset_id, nrow = 1) + theme(axis.text.y = element_text(size = 6.7))

pred <- read_csv(file.path("results", "pathway", "external_predictions.csv"))
cutoff <- read_csv(file.path("results", "pathway", "locked_cutoff.csv"))$threshold[1]
pred$group_harmonized <- factor(pred$group_harmonized, levels = c("DM_NO_DR", "DR", "DN", "DPN", "HC"))
p5d <- ggplot(pred, aes(group_harmonized, probability, fill = group_harmonized)) +
  geom_hline(yintercept = cutoff, linetype = 2, colour = RED, linewidth = 0.5) +
  geom_violin(scale = "width", width = 0.86, alpha = 0.42, colour = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", linewidth = 0.35) +
  geom_jitter(width = 0.08, size = 0.75, alpha = 0.52) +
  facet_wrap(~dataset_id, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = group_palette, drop = FALSE) +
  labs(title = "Locked external probabilities", subtitle = sprintf("Dashed line = discovery cutoff %.3f", cutoff),
       x = NULL, y = "Predicted probability") +
  theme_pub(7.4) + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 6.3), legend.position = "none")

perm <- read_csv(file.path("results", "sensitivity", "pathway_label_permutations.csv"))
perm_sum <- read_csv(file.path("results", "sensitivity", "pathway_label_permutation_summary.csv"))
p5e <- ggplot(perm, aes(null_auroc)) +
  geom_histogram(binwidth = 0.025, boundary = 0.5, fill = "#CBD2D9", colour = "white", linewidth = 0.25) +
  geom_vline(xintercept = perm_sum$observed_first_repeat_auroc[1], colour = ORANGE, linewidth = 0.8) +
  annotate("label", x = perm_sum$observed_first_repeat_auroc[1], y = Inf,
           label = sprintf("Observed %.3f\nP = %.4f", perm_sum$observed_first_repeat_auroc[1], perm_sum$empirical_p_upper[1]),
           hjust = 1.05, vjust = 1.1, size = 2.4, linewidth = 0, fill = "white") +
  labs(title = "Nested permutation audit", x = "Null AUROC", y = "Permutations") + theme_pub()

gates <- read_csv(file.path("results", "pathway", "consensus_gates.csv"))
gate_labels <- c(discovery_oof_interval = "Discovery interval", gse189005_external_interval = "GSE189005 interval",
                 gse185011_external_direction = "GSE185011 direction", active_pathway_count = "Sparse active set",
                 outer_active_set_jaccard = "Outer-set overlap", selected_pathway_sign_stability = "Coefficient signs",
                 external_fixed_cutoff_non_degenerate = "External cutoff", complication_fixed_cutoff = "Complication cutoff",
                 retinal_all_samples = "Retinal trend", retinal_flag_exclusion = "Retinal sensitivity")
gates$gate_label <- factor(unname(gate_labels[gates$gate]), levels = rev(unname(gate_labels)))
p5f <- ggplot(gates, aes(1, gate_label, fill = pass)) +
  geom_tile(colour = "white", linewidth = 0.50) +
  geom_text(aes(label = ifelse(pass, "PASS", "FAIL")), size = 2.2, fontface = "bold", colour = "white") +
  scale_fill_manual(values = c(`TRUE` = TEAL, `FALSE` = ORANGE)) +
  scale_x_continuous(NULL, breaks = NULL) +
  labs(title = sprintf("Consensus: %d/10 gates passed", sum(gates$pass)), y = NULL) +
  theme_matrix(7.5) + theme(legend.position = "none", axis.text.y = element_text(size = 6.6))

write_source(alg, "Figure5A_nested_algorithms.csv")
write_source(rep_perf, "Figure5A_repeat_performance.csv")
write_source(coef_stab, "Figure5B_top_coefficient_stability.csv")
write_source(ext_plot, "Figure5C_external_performance.csv")
write_source(pred, "Figure5D_external_predictions.csv")
write_source(perm, "Figure5E_label_permutations.csv")
write_source(gates, "Figure5F_consensus_gates.csv")
fig5 <- (p5a | p5b) / (p5c | p5d) / (p5e | p5f) + plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(1.05, 1.05, 0.93))
save_figure(fig5, file.path(main_dir, "Figure5_pathway_model"), 6.69, 8.50)

# -------------------------------------------------------------------------
# MAIN FIGURE 6: donor-aware retinal concordance
# -------------------------------------------------------------------------
scores <- read_csv(file.path("results", "retina", "retinal_signature_scores.csv"))
green <- scores[scores$signature_id == "SIG_P421_GREEN4", ]
green$dr_stage <- factor(green$dr_stage,
                         levels = c("CONTROL", "DIABETES_NO_DR", "NPDR", "NPDR_DME", "PDR_DME"),
                         labels = c("Ctrl", "DM", "NPDR", "NPDR+DME", "PDR+DME"))
p6a <- ggplot(green, aes(dr_stage, score_z, fill = dr_stage)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.28, colour = NA) +
  geom_boxplot(width = 0.20, outlier.shape = NA, fill = "white", linewidth = 0.38) +
  geom_jitter(aes(group = interaction(dr_stage, donor_id)), width = 0.08, size = 0.72, alpha = 0.45) +
  facet_wrap(~retinal_region, nrow = 1) +
  scale_fill_manual(values = stage_palette) +
  labs(title = "Green-module-4 retinal scores", subtitle = "Display is sample-level; inference accounts for repeated donors",
       x = NULL, y = "Standardized score") +
  theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6.8), legend.position = "none")

mixed <- read_csv(file.path("results", "retina", "retinal_ordinal_trends.csv"))
dup <- read_csv(file.path("results", "retina", "retinal_duplicatecor_ordinal_trends.csv"))
flag <- read_csv(file.path("results", "retina", "retinal_flag_exclusion_ordinal_trends.csv"))
get_green <- function(d, est, lo, hi, model) data.frame(model = model,
  estimate = d[d$signature_id == "SIG_P421_GREEN4", est],
  ci_low = d[d$signature_id == "SIG_P421_GREEN4", lo], ci_high = d[d$signature_id == "SIG_P421_GREEN4", hi])
green_models <- rbind(get_green(mixed, "estimate_z_per_stage", "ci_low", "ci_high", "Mixed model: all"),
                      get_green(dup, "estimate_z", "ci_low", "ci_high", "Duplicate correlation: all"),
                      get_green(flag, "estimate_z", "ci_low", "ci_high", "Duplicate correlation: flags excluded"))
green_models$model <- factor(green_models$model, levels = rev(green_models$model))
p6b <- forest_panel(green_models, "estimate", "ci_low", "ci_high", "model", xref = 0,
                    title = "Green-module robustness", xlab = "SD per DR stage (95% CI)") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.12, colour = TEAL) +
  geom_point(colour = TEAL, size = 2.2)

mixed$signature_name <- unname(sig_names[mixed$signature_id])
mixed$signature_name <- factor(mixed$signature_name, levels = rev(sig_order))
mixed$highlight <- mixed$signature_id == "SIG_P421_GREEN4"
p6c <- ggplot(mixed, aes(estimate_z_per_stage, signature_name, colour = highlight)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#89939E") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.10, linewidth = 0.42) +
  geom_point(size = 2.0) +
  scale_colour_manual(values = c(`TRUE` = TEAL, `FALSE` = MID)) +
  labs(title = "All published signatures", x = "SD per DR stage (95% CI)", y = NULL) +
  theme_pub() + theme(legend.position = "none", plot.tag.position = c(0.14, 0.996))

regions <- read_csv(file.path("results", "retina", "retinal_region_effects.csv"))
regions$signature_name <- unname(sig_names[regions$signature_id])
regions$signature_name <- factor(regions$signature_name, levels = rev(sig_order))
p6d <- forest_panel(regions, "estimate_z", "ci_low", "ci_high", "signature_name", xref = 0,
                    title = "Regional heterogeneity", xlab = "Periphery - macula (SD)") +
  theme(axis.text.y = element_text(size = 6.0))

path_ret <- read_csv(file.path("results", "pathway", "retinal_locked_model_ordinal.csv"))
path_ret$model_label <- factor(c("Mixed: all", "Duplicate correlation: all", "Duplicate correlation: flags excluded"),
                               levels = rev(c("Mixed: all", "Duplicate correlation: all", "Duplicate correlation: flags excluded")))
p6e <- forest_panel(path_ret, "estimate_z_per_stage", "ci_low", "ci_high", "model_label", xref = 0,
                    title = "Locked pathway score", subtitle = "No retinal-stage concordance",
                    xlab = "SD per DR stage (95% CI)") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.12, colour = ORANGE) +
  geom_point(colour = ORANGE, size = 2.2) +
  theme(plot.margin = margin(7, 16, 7, 7), plot.tag.position = c(0.14, 0.996))

write_source(green, "Figure6A_green_scores.csv")
write_source(green_models, "Figure6B_green_model_sensitivity.csv")
write_source(mixed, "Figure6C_signature_ordinal_trends.csv")
write_source(regions, "Figure6D_region_effects.csv")
write_source(path_ret, "Figure6E_pathway_retinal_trends.csv")
fig6 <- p6a / (p6b | p6c) / (p6d | p6e) + plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(1.10, 0.92, 0.92), widths = c(1, 1))
save_figure(fig6, file.path(main_dir, "Figure6_blood_retina_concordance"), 6.69, 8.28)

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S1: literature audit and signature architecture
# -------------------------------------------------------------------------
sig_structure <- aggregate(gene_symbol ~ signature_id, genes, function(x) length(unique(x)))
names(sig_structure)[2] <- "gene_count"
sig_structure$signature_name <- unname(sig_names[sig_structure$signature_id])
sig_structure$signature_name <- factor(sig_structure$signature_name, levels = rev(sig_order))
pS1a <- ggplot(sig_structure, aes(gene_count, signature_name)) +
  geom_segment(aes(x = 0, xend = gene_count, yend = signature_name), colour = "#CED5DC", linewidth = 1.0) +
  geom_point(size = 2.7, colour = NAVY) +
  geom_text(aes(label = gene_count), hjust = -0.6, size = 2.4) +
  scale_x_continuous(limits = c(0, max(sig_structure$gene_count) + 2), breaks = 0:10) +
  labs(title = "Reconstructed signature size", x = "Unique genes", y = NULL) + theme_pub()

lineage_detail <- lineage
lineage_detail$use_label <- ifelse(lineage_detail$eligible_for_primary_evaluation, "Primary",
                                   ifelse(lineage_detail$dataset_id == "GSE160306", "Tissue-only", "Excluded"))
pS1b <- ggplot(lineage_detail, aes(dataset_id, signature_name, fill = lineage_class)) +
  geom_tile(colour = "white", linewidth = 0.48) +
  geom_text(aes(label = use_label), size = 2.0) +
  scale_fill_manual(values = c(independent = "#A9D6C5", partially_contaminated = "#F5C27A", reused = "#D5D9DE")) +
  labs(title = "Complete lineage adjudication", fill = "Lineage") + theme_matrix() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")

pS1c <- ggplot(queue, aes(seq_len(nrow(queue)), 1)) +
  geom_tile(aes(fill = verification_status), colour = "white", linewidth = 0.7) +
  geom_text(aes(label = paste0(candidate_signature, "\n", paper_id)), size = 2.0, angle = 30, hjust = 0.5) +
  scale_fill_manual(values = c(verified_signed = TEAL, verified_coefficients = BLUE,
                               closed_nonreconstructable = "#A6ADB4"),
                    labels = c(verified_signed = "Signed genes verified",
                               verified_coefficients = "Coefficients verified",
                               closed_nonreconstructable = "Closed: not reconstructable")) +
  scale_x_continuous(NULL, breaks = NULL) + scale_y_continuous(NULL, breaks = NULL) +
  labs(title = "Full-text extraction queue and verification status", fill = "Status") +
  theme_matrix() + theme(legend.position = "bottom", legend.text = element_text(size = 6.4)) +
  guides(fill = guide_legend(nrow = 1))
figS1 <- (pS1a | pS1b) / pS1c + plot_annotation(tag_levels = "A") + plot_layout(heights = c(1.45, 0.70))
save_figure(figS1, file.path(supp_dir, "FigureS1_literature_and_signature_audit"), 7.25, 7.4)
write_source(sig_structure, "FigureS1A_signature_structure.csv")
write_source(lineage_detail, "FigureS1B_lineage_detail.csv")
write_source(queue, "FigureS1C_extraction_queue.csv")

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S2: sample-level QC landscape
# -------------------------------------------------------------------------
robust_z <- function(x) {
  med <- stats::median(x, na.rm = TRUE); madv <- stats::mad(x, center = med, constant = 1, na.rm = TRUE)
  if (!is.finite(madv) || madv == 0) return(rep(0, length(x)))
  pmax(-4, pmin(4, (x - med) / madv))
}
rna_metrics <- c("raw_total", "detected_feature_count", "tmm_norm_factor", "normalized_iqr", "median_sample_correlation", "pca_5pc_distance")
arr_metrics <- c("raw_log2_median", "raw_log2_iqr", "rma_median", "rma_iqr", "median_array_correlation", "pca_5pc_distance")
make_qc_long <- function(d, metrics) {
  out <- do.call(rbind, lapply(metrics, function(m) data.frame(dataset_id = d$dataset_id, sample_id = d$sample_id,
    metric = m, robust_z = ave(d[[m]], d$dataset_id, FUN = robust_z), technical_flag_any = as.logical(d$technical_flag_any))))
  out
}
qc_long <- rbind(make_qc_long(rna_qc, rna_metrics), make_qc_long(arr_qc, arr_metrics))
qc_long <- qc_long[order(qc_long$dataset_id, qc_long$technical_flag_any, qc_long$sample_id), ]
sample_index <- do.call(rbind, lapply(split(unique(qc_long[c("dataset_id", "sample_id", "technical_flag_any")]),
                                           unique(qc_long[c("dataset_id", "sample_id", "technical_flag_any")])$dataset_id), function(z) {
  z <- z[order(z$technical_flag_any, z$sample_id), ]; z$sample_index <- seq_len(nrow(z)); z
}))
qc_long <- merge(qc_long, sample_index[c("dataset_id", "sample_id", "sample_index")],
                 by = c("dataset_id", "sample_id"), all.x = TRUE)
qc_long$metric_label <- gsub("_", " ", qc_long$metric)
pS2a <- ggplot(qc_long, aes(sample_index, metric_label, fill = robust_z)) +
  geom_tile() +
  facet_wrap(~dataset_id, ncol = 1, scales = "free") +
  scale_fill_gradient2(low = BLUE, mid = "white", high = ORANGE, midpoint = 0, limits = c(-4, 4)) +
  labs(title = "Within-cohort robust standardized QC metrics", x = "Samples (ordered within cohort)", y = NULL, fill = "Robust z") +
  theme_matrix(7.4) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
flag_strip <- unique(qc_long[c("dataset_id", "sample_index", "technical_flag_any")])
pS2b <- ggplot(flag_strip, aes(sample_index, 1, fill = technical_flag_any)) +
  geom_tile() +
  facet_wrap(~dataset_id, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = c(`TRUE` = ORANGE, `FALSE` = "#E5E7EB"), labels = c("Not flagged", "Flagged")) +
  scale_y_continuous(NULL, breaks = NULL) +
  labs(title = "Frozen sample-level flag status", x = "Samples ordered by flag status within cohort", y = NULL, fill = NULL) +
  theme_matrix() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
figS2 <- pS2a / pS2b + plot_annotation(tag_levels = "A") + plot_layout(heights = c(1.55, 0.45))
save_figure(figS2, file.path(supp_dir, "FigureS2_sample_level_qc"), 7.4, 7.9)
write_source(qc_long, "FigureS2A_sample_qc_robust_z.csv")
write_source(flag_strip, "FigureS2B_sample_flags.csv")

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S3: all secondary comparisons
# -------------------------------------------------------------------------
secondary$cell <- sprintf("%.2f", secondary$auroc)
pS3a <- ggplot(secondary, aes(dataset_id, signature_name, fill = auroc)) +
  geom_tile(colour = "white", linewidth = 0.45) + geom_text(aes(label = cell), size = 2.0) +
  facet_wrap(~comparator, nrow = 1, scales = "free_x") +
  scale_fill_gradient2(low = "#4575B4", mid = "white", high = "#D73027", midpoint = 0.5, limits = c(0, 1)) +
  labs(title = "Complete secondary-comparison AUROC matrix", fill = "AUROC") +
  theme_matrix(7.7) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
secondary$precision <- secondary$auroc_ci_high - secondary$auroc_ci_low
pS3b <- ggplot(secondary, aes(precision, signature_name, colour = comparator)) +
  geom_point(size = 1.65, alpha = 0.75, position = position_jitter(height = 0.10)) +
  scale_colour_manual(values = c("Healthy controls" = NAVY, "All non-DR diabetes" = PURPLE,
                                 "Diabetic nephropathy" = TEAL, "Diabetic neuropathy" = ORANGE)) +
  labs(title = "Interval width exposes small-sample uncertainty", x = "Bootstrap 95% interval width", y = NULL, colour = "Comparator") +
  theme_pub() + theme(legend.position = "bottom")
figS3 <- pS3a / pS3b + plot_annotation(tag_levels = "A") + plot_layout(heights = c(1.45, 0.75))
save_figure(figS3, file.path(supp_dir, "FigureS3_secondary_comparisons"), 7.4, 8.0)
write_source(secondary, "FigureS3_secondary_comparisons.csv")

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S4: matched random-gene-set null distributions
# -------------------------------------------------------------------------
random_null <- read_csv(file.path("results", "signatures", "random_gene_set_null.csv"))
random_null <- merge(random_null, random_sum[c("dataset_id", "signature_id", "observed_auroc", "empirical_upper_tail_p")],
                     by = c("dataset_id", "signature_id"))
random_null$signature_name <- unname(sig_names[random_null$signature_id])
random_null$panel <- paste(random_null$signature_name, random_null$dataset_id, sep = " | ")
pS4 <- ggplot(random_null, aes(random_auroc)) +
  geom_histogram(binwidth = 0.04, boundary = 0.5, fill = "#CBD2D9", colour = "white", linewidth = 0.18) +
  geom_vline(aes(xintercept = observed_auroc), colour = ORANGE, linewidth = 0.65) +
  facet_wrap(~panel, ncol = 4, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + coord_cartesian(xlim = c(0, 1)) +
  labs(title = "Matched random-gene-set null distributions", subtitle = "Orange line = observed signature AUROC; 500 expression-decile-matched sets per evaluation",
       x = "Random-set AUROC", y = "Count") + theme_pub(7.0) +
  theme(strip.text = element_text(size = 5.8), axis.text = element_text(size = 5.8))
save_figure(pS4, file.path(supp_dir, "FigureS4_random_gene_set_nulls"), 7.5, 9.1)
write_source(random_null, "FigureS4_random_gene_set_nulls.csv")

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S5: full benchmark sensitivity diagnostics
# -------------------------------------------------------------------------
sens$pair_id <- paste(sens$dataset_id, sens$signature_name, sep = " | ")
pS5a <- ggplot(sens, aes(primary_auroc, sensitivity_auroc, colour = sensitivity_analysis)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "#89939E") +
  geom_segment(aes(xend = sensitivity_auroc, yend = sensitivity_auroc), alpha = 0) +
  geom_point(size = 2.0, alpha = 0.82) +
  scale_colour_manual(values = c(highest_iqr_duplicate_collapse = NAVY, exclude_frozen_technical_flags = ORANGE),
                      labels = c("Highest-IQR duplicate collapse", "Frozen flags excluded")) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Primary versus sensitivity AUROC", x = "Primary AUROC", y = "Sensitivity AUROC", colour = "Analysis") +
  theme_pub() + theme(legend.position = "bottom")
pS5b <- ggplot(sens, aes(auroc_change, reorder(pair_id, auroc_change), colour = direction_stable)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#89939E") + geom_point(size = 1.8) +
  facet_wrap(~sensitivity_analysis, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c(`TRUE` = TEAL, `FALSE` = ORANGE)) +
  labs(title = "Evaluation-level AUROC change", x = "Sensitivity - primary AUROC", y = NULL, colour = "Direction stable") +
  theme_pub(6.8) + theme(axis.text.y = element_text(size = 5.5), legend.position = "bottom")
figS5 <- pS5a / pS5b + plot_annotation(tag_levels = "A") + plot_layout(heights = c(0.78, 1.35))
save_figure(figS5, file.path(supp_dir, "FigureS5_signature_sensitivity"), 7.4, 8.8)
write_source(sens, "FigureS5_signature_sensitivity.csv")

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S6: complete pathway coefficient stability
# -------------------------------------------------------------------------
coef_all <- merge(coef, stab, by = "pathway_id")
coef_all$pathway_label <- gsub("_", " ", gsub("^[A-Z]+__(HALLMARK_)?", "", coef_all$pathway_id))
coef_all <- coef_all[order(coef_all$coefficient_standardized), ]
coef_all$pathway_label <- factor(coef_all$pathway_label, levels = coef_all$pathway_label)
pS6a <- ggplot(coef_all, aes(coefficient_standardized, pathway_label, colour = sign_stability)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#89939E") +
  geom_segment(aes(x = 0, xend = coefficient_standardized, yend = pathway_label), colour = "#D2D8DE", linewidth = 0.45) +
  geom_point(aes(size = selection_frequency)) +
  scale_colour_gradient(low = ORANGE, high = TEAL, limits = c(0.5, 1)) + scale_size(range = c(1.0, 3.1)) +
  labs(title = "All locked pathway coefficients", x = "Standardized coefficient", y = NULL,
       colour = "Sign stability", size = "Selection frequency") + theme_pub(6.8) +
  theme(axis.text.y = element_text(size = 5.6), legend.position = "bottom") +
  guides(size = "none", colour = guide_colourbar(title.position = "top", barwidth = grid::unit(3.2, "cm"),
                                                   barheight = grid::unit(0.25, "cm")))

outer_coef <- read_csv(file.path("results", "pathway", "nested_outer_coefficients.csv"))
outer_coef <- outer_coef[outer_coef$algorithm == "ridge_logistic", ]
top_ids <- coef_stab$pathway_id
outer_top <- outer_coef[outer_coef$pathway_id %in% top_ids, ]
outer_top$pathway_label <- gsub("_", " ", gsub("^[A-Z]+__(HALLMARK_)?", "", outer_top$pathway_id))
outer_top$pathway_label <- factor(outer_top$pathway_label, levels = levels(coef_stab$pathway_label))
pS6b <- ggplot(outer_top, aes(coefficient_standardized, pathway_label)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#89939E") +
  geom_boxplot(outlier.shape = NA, width = 0.55, fill = "#E6EEF5", colour = NAVY, linewidth = 0.38) +
  geom_jitter(height = 0.10, width = 0, size = 0.42, alpha = 0.18, colour = MID) +
  labs(title = "Outer-model coefficient distributions", subtitle = "Selected ridge model; 10 repeats x 5 folds",
       x = "Standardized coefficient", y = NULL) + theme_pub(7.0) +
  theme(axis.text.y = element_text(size = 5.8))
figS6 <- (pS6a | pS6b) + plot_annotation(tag_levels = "A")
save_figure(figS6, file.path(supp_dir, "FigureS6_pathway_stability"), 7.5, 9.0)
write_source(coef_all, "FigureS6A_all_pathway_coefficients.csv")
write_source(outer_top, "FigureS6B_outer_coefficient_distributions.csv")

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S7: locked predictions and fixed-cutoff diagnostics
# -------------------------------------------------------------------------
oof <- read_csv(file.path("results", "pathway", "nested_oof_predictions.csv"))
oof_ridge <- oof[oof$algorithm == "ridge_logistic", ]
oof_ridge$truth <- factor(oof_ridge$truth, levels = c("DM_NO_DR", "DR"))
pS7a <- ggplot(oof_ridge, aes(factor(truth), probability, fill = factor(truth))) +
  geom_violin(scale = "width", alpha = 0.40, colour = NA) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white") +
  facet_wrap(~repeat_id, ncol = 5) +
  scale_fill_manual(values = c(DM_NO_DR = BLUE, DR = ORANGE), labels = c("DM without DR", "DR")) +
  labs(title = "Repeated out-of-fold discovery predictions", x = "Truth", y = "Predicted probability", fill = NULL) +
  theme_pub(6.8) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")

conf <- read_csv(file.path("results", "pathway", "external_fixed_cutoff_confusion.csv"))
conf_long <- rbind(data.frame(dataset_id = conf$dataset_id, contrast = conf$contrast, metric = "Sensitivity", value = conf$sensitivity),
                   data.frame(dataset_id = conf$dataset_id, contrast = conf$contrast, metric = "Specificity", value = conf$specificity))
conf_long$label <- ifelse(is.na(conf_long$value), "NA", sprintf("%.2f", conf_long$value))
conf_long$row_label <- paste(conf_long$dataset_id, conf_long$contrast, sep = " | ")
pS7b <- ggplot(conf_long, aes(metric, row_label, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.5) + geom_text(aes(label = label), size = 2.1) +
  scale_fill_gradient(low = "#F2F4F6", high = TEAL, limits = c(0, 1), na.value = "#D1D5DB") +
  labs(title = "Locked-cutoff external confusion metrics", y = NULL, fill = "Value") +
  theme_matrix(7.0) + theme(axis.text.y = element_text(size = 5.9), legend.position = "bottom")
pS7c <- p5d + labs(title = "External predictions and cutoff")
figS7 <- pS7a / (pS7b | pS7c) + plot_annotation(tag_levels = "A") + plot_layout(heights = c(0.95, 1.10))
save_figure(figS7, file.path(supp_dir, "FigureS7_prediction_and_cutoff_diagnostics"), 7.5, 8.6)
write_source(oof_ridge, "FigureS7A_oof_predictions.csv")
write_source(conf_long, "FigureS7B_fixed_cutoff_metrics.csv")

# -------------------------------------------------------------------------
# SUPPLEMENTARY FIGURE S8: duration and detailed retinal sensitivity
# -------------------------------------------------------------------------
duration <- read_csv(file.path("results", "sensitivity", "gse189005_duration_strata.csv"))
duration$signature_name <- unname(sig_names[duration$signature_id])
duration$signature_name <- factor(duration$signature_name, levels = rev(sig_order))
duration$diabetes_duration <- factor(duration$diabetes_duration, levels = c("within 5 years", "above 15 years"),
                                     labels = c("Within 5 years", "Above 15 years"))
pS8a <- ggplot(duration, aes(auroc, signature_name, colour = diabetes_duration)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "#89939E") +
  geom_errorbar(aes(xmin = auroc_ci_low, xmax = auroc_ci_high), orientation = "y", width = 0.12,
                position = position_dodge(width = 0.42)) +
  geom_point(position = position_dodge(width = 0.42), size = 2.0) +
  scale_colour_manual(values = c("Within 5 years" = NAVY, "Above 15 years" = ORANGE)) +
  labs(title = "GSE189005 diabetes-duration strata", x = "AUROC: DR vs diabetes without DR", y = NULL, colour = NULL) +
  theme_pub() + theme(legend.position = "bottom")

stage_con <- read_csv(file.path("results", "retina", "retinal_stage_contrasts.csv"))
stage_con$signature_name <- unname(sig_names[stage_con$signature_id])
stage_con$contrast_label <- gsub("_vs_CONTROL", "", stage_con$contrast)
stage_con$contrast_label <- gsub("_", " ", stage_con$contrast_label)
pS8b <- ggplot(stage_con, aes(estimate_z, signature_name, colour = contrast_label)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#89939E") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.10,
                position = position_dodge(width = 0.58), linewidth = 0.38) +
  geom_point(position = position_dodge(width = 0.58), size = 1.7) +
  scale_colour_brewer(palette = "Dark2") +
  labs(title = "All retinal stage contrasts", x = "Difference from control (SD)", y = NULL, colour = "Stage") +
  theme_pub(6.8) + theme(axis.text.y = element_text(size = 5.8), legend.position = "bottom")

ret_sens <- read_csv(file.path("results", "retina", "retinal_model_sensitivity_summary.csv"))
ret_sens$signature_name <- unname(sig_names[ret_sens$signature_id])
ret_sens$contrast_label <- gsub("_vs_CONTROL", "", ret_sens$contrast)
ret_long <- rbind(data.frame(signature_name = ret_sens$signature_name, contrast = ret_sens$contrast_label,
                             model = "Mixed model", estimate = ret_sens$estimate_z_mixed, q = ret_sens$q_value_mixed),
                  data.frame(signature_name = ret_sens$signature_name, contrast = ret_sens$contrast_label,
                             model = "Duplicate correlation", estimate = ret_sens$estimate_z_duplicatecor, q = ret_sens$q_value_duplicatecor))
ret_long$row_label <- paste(ret_long$signature_name, ret_long$contrast, sep = " | ")
pS8c <- ggplot(ret_long, aes(model, row_label, fill = estimate)) +
  geom_tile(colour = "white", linewidth = 0.30) +
  scale_fill_gradient2(low = BLUE, mid = "white", high = ORANGE, midpoint = 0) +
  labs(title = "Mixed-model versus duplicate-correlation estimates", y = NULL, fill = "Estimate") +
  theme_matrix(6.4) + theme(axis.text.y = element_text(size = 4.8), axis.text.x = element_text(angle = 20, hjust = 1),
                            legend.position = "bottom", plot.tag.position = c(0.14, 0.996))
left_s8 <- pS8a / pS8b + plot_layout(heights = c(0.82, 1.18))
figS8 <- (left_s8 | pS8c) + plot_annotation(tag_levels = "A") +
  plot_layout(widths = c(0.88, 1.12))
save_figure(figS8, file.path(supp_dir, "FigureS8_duration_and_retinal_sensitivity"), 8.2, 7.2)
write_source(duration, "FigureS8A_duration_strata.csv")
write_source(stage_con, "FigureS8B_retinal_stage_contrasts.csv")
write_source(ret_long, "FigureS8C_retinal_model_comparison.csv")

spec <- data.frame(
  figure = c(paste0("Figure ", 1:6), paste0("Figure S", 1:8)),
  stem = c("Figure1_study_design_and_lineage", "Figure2_cohort_qc_and_coverage",
           "Figure3_signature_transportability", "Figure4_complication_specificity",
           "Figure5_pathway_model", "Figure6_blood_retina_concordance",
           "FigureS1_literature_and_signature_audit", "FigureS2_sample_level_qc",
           "FigureS3_secondary_comparisons", "FigureS4_random_gene_set_nulls",
           "FigureS5_signature_sensitivity", "FigureS6_pathway_stability",
           "FigureS7_prediction_and_cutoff_diagnostics", "FigureS8_duration_and_retinal_sensitivity"),
  kind = c(rep("main", 6), rep("supplementary", 8)),
  formats = "PDF vector; 450-dpi PNG; 600-dpi LZW TIFF",
  stringsAsFactors = FALSE
)
write_source(spec, "FIGURE_BUILD_SPECIFICATION.csv")

cat("Created 6 main and 8 supplementary figures in PDF, PNG, and LZW-TIFF formats.\n")
