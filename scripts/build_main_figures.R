#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

source(file.path("R", "plotting.R"))

read_csv <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

write_source <- function(x, name) {
  path <- file.path("results", "figures", "source_data", name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
  invisible(path)
}

stopifnot(
  file.exists(file.path("metadata", "cohort_manifest.csv")),
  file.exists(file.path("results", "signatures", "benchmark_performance.csv")),
  file.exists(file.path("results", "pathway", "nested_algorithm_performance.csv")),
  file.exists(file.path("results", "retina", "retinal_signature_scores.csv"))
)

dir.create(file.path("results", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("results", "figures", "source_data"), recursive = TRUE, showWarnings = FALSE)

signature_classes <- read_csv(file.path("results", "signatures", "specificity_classification.csv"))
signature_names <- stats::setNames(signature_classes$signature_name, signature_classes$signature_id)

# Figure 1: study design and data lineage ------------------------------------
cohorts <- read_csv(file.path("metadata", "cohort_manifest.csv"))
cohort_nodes <- data.frame(
  id = cohorts$dataset_id,
  x = 1:4,
  y = 3.25,
  label = c(
    "GSE221521\nBlood RNA-seq\nn = 193\nDiscovery",
    "GSE189005\nWhole-blood array\nn = 45\nExternal validation",
    "GSE185011\nPBMC RNA-seq\nn = 25\nStress test",
    "GSE160306\nRetinal RNA-seq\n79 samples / 43 donors\nTissue concordance"
  ),
  node_type = "Cohort",
  stringsAsFactors = FALSE
)
analysis_nodes <- data.frame(
  id = c("signature", "pathway", "retina", "interpretation"),
  x = c(1.25, 2.45, 3.55, 2.45),
  y = c(1.95, 1.95, 1.95, 0.65),
  label = c(
    "Published-signature\ntransportability",
    "Nested pathway model\n+ external testing",
    "Donor-aware retinal\nstage analysis",
    "Evidence-graded benchmark\n(no diagnostic claim)"
  ),
  node_type = c("Analysis", "Analysis", "Analysis", "Interpretation"),
  stringsAsFactors = FALSE
)
figure1_nodes <- rbind(cohort_nodes, analysis_nodes)
figure1_edges <- data.frame(
  from = c("GSE221521", "GSE189005", "GSE185011", "GSE221521", "GSE189005", "GSE185011", "GSE160306", "signature", "pathway", "retina"),
  to = c("signature", "signature", "signature", "pathway", "pathway", "pathway", "retina", "interpretation", "interpretation", "interpretation"),
  stringsAsFactors = FALSE
)
figure1_edges <- merge(figure1_edges, figure1_nodes[c("id", "x", "y")], by.x = "from", by.y = "id")
names(figure1_edges)[names(figure1_edges) %in% c("x", "y")] <- c("x_from", "y_from")
figure1_edges <- merge(figure1_edges, figure1_nodes[c("id", "x", "y")], by.x = "to", by.y = "id")
names(figure1_edges)[names(figure1_edges) %in% c("x", "y")] <- c("x_to", "y_to")

p1a <- ggplot() +
  geom_segment(
    data = figure1_edges,
    aes(x = x_from, y = y_from - 0.25, xend = x_to, yend = y_to + 0.25),
    arrow = grid::arrow(length = grid::unit(0.09, "inches"), type = "closed"),
    linewidth = 0.45, colour = "#808080"
  ) +
  geom_label(
    data = figure1_nodes,
    aes(x = x, y = y, label = label, fill = node_type),
    size = 2.7, lineheight = 0.95, linewidth = 0.25, label.padding = grid::unit(0.16, "lines")
  ) +
  scale_fill_manual(values = c(Cohort = "#DCEAF5", Analysis = "#E5F2E9", Interpretation = "#F8E5D9")) +
  coord_cartesian(xlim = c(0.55, 4.45), ylim = c(0.25, 3.75), clip = "off") +
  labs(title = "Cohort roles and locked analysis flow") +
  theme_void(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "none")

lineage <- read_csv(file.path("literature", "signature_dataset_lineage.csv"))
lineage$signature_name <- unname(signature_names[lineage$signature_id])
lineage$lineage_label <- ifelse(lineage$eligible_for_primary_evaluation, "P", "")
lineage_levels <- c("independent", "partially_contaminated", "reused")
lineage$lineage_class <- factor(lineage$lineage_class, levels = lineage_levels)
lineage$dataset_id <- factor(lineage$dataset_id, levels = cohort_nodes$id)
lineage$signature_name <- factor(lineage$signature_name, levels = rev(signature_classes$signature_name))

p1b <- ggplot(lineage, aes(dataset_id, signature_name, fill = lineage_class)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = lineage_label), fontface = "bold", size = 3.1) +
  scale_fill_manual(
    values = c(independent = "#56B4E9", partially_contaminated = "#E69F00", reused = "#BDBDBD"),
    drop = FALSE,
    labels = c(independent = "Independent", partially_contaminated = "Partially contaminated", reused = "Reused")
  ) +
  labs(
    title = "Dataset lineage for nine published signatures",
    subtitle = "P = eligible primary evaluation; retinal tissue is concordance-only",
    x = NULL, y = NULL, fill = "Lineage"
  ) +
  theme_benchmark() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")

write_source(figure1_nodes, "Figure1A_flow_nodes.csv")
write_source(figure1_edges, "Figure1A_flow_edges.csv")
write_source(lineage, "Figure1B_signature_lineage.csv")
fig1 <- p1a / p1b + plot_annotation(tag_levels = "A") + plot_layout(heights = c(1.02, 1))
save_publication_figure(fig1, file.path("results", "figures", "Figure1_study_design_and_lineage"), 8.8, 8.0)

# Figure 2: cohort composition, QC, and signature coverage -------------------
group_counts <- read_csv(file.path("results", "qc", "observed_group_counts.csv"))
group_counts$dataset_id <- factor(group_counts$dataset_id, levels = cohort_nodes$id)
group_counts$group_harmonized <- factor(group_counts$group_harmonized, levels = names(benchmark_palette()))

p2a <- ggplot(group_counts, aes(dataset_id, observed_n, fill = group_harmonized)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(observed_n >= 8, observed_n, "")), position = position_stack(vjust = 0.5), size = 2.7, colour = "white", fontface = "bold") +
  geom_text(
    data = aggregate(observed_n ~ dataset_id, group_counts, sum),
    aes(dataset_id, observed_n, label = paste0("n = ", observed_n)),
    inherit.aes = FALSE, vjust = -0.35, size = 2.7
  ) +
  scale_fill_manual(values = benchmark_palette(), drop = FALSE) +
  labs(title = "Sample composition (N = 342)", x = NULL, y = "Samples", fill = "Group") +
  theme_benchmark() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

rna_qc <- read_csv(file.path("results", "qc", "rnaseq_sample_qc.csv"))
array_qc <- read_csv(file.path("results", "qc", "gse189005_rma_sample_qc.csv"))
array_qc$dataset_id <- "GSE189005"
flag_rows <- rbind(
  rna_qc[c("dataset_id", "sample_id", "technical_flag_any")],
  array_qc[c("dataset_id", "sample_id", "technical_flag_any")]
)
flag_summary <- do.call(rbind, lapply(split(flag_rows, flag_rows$dataset_id), function(z) {
  data.frame(
    dataset_id = z$dataset_id[1], n = nrow(z), flagged_n = sum(z$technical_flag_any),
    flagged_fraction = mean(z$technical_flag_any), stringsAsFactors = FALSE
  )
}))
flag_summary$dataset_id <- factor(flag_summary$dataset_id, levels = cohort_nodes$id)

p2b <- ggplot(flag_summary, aes(dataset_id, flagged_fraction)) +
  geom_col(fill = "#D55E00", width = 0.65) +
  geom_text(aes(label = sprintf("%d/%d", flagged_n, n)), vjust = -0.35, size = 3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, max(flag_summary$flagged_fraction) * 1.25 + 0.02)) +
  labs(title = "Frozen technical-flag audit", subtitle = "Flags trigger sensitivity analyses, not post-hoc deletion", x = NULL, y = "Flagged samples") +
  theme_benchmark() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

coverage_files <- file.path("results", "qc", paste0("signature_coverage_", tolower(cohort_nodes$id), ".csv"))
coverage <- do.call(rbind, lapply(coverage_files, read_csv))
coverage$signature_name <- unname(signature_names[coverage$signature_id])
coverage$dataset_id <- factor(coverage$dataset_id, levels = cohort_nodes$id)
coverage$signature_name <- factor(coverage$signature_name, levels = rev(signature_classes$signature_name))

p2c <- ggplot(coverage, aes(dataset_id, signature_name, fill = coverage)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * coverage), colour = coverage >= 0.55), size = 2.45) +
  scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), limits = c(0, 1), labels = scales::percent_format()) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  labs(title = "Measured-gene coverage", x = NULL, y = NULL, fill = "Coverage") +
  theme_benchmark() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

write_source(group_counts, "Figure2A_group_counts.csv")
write_source(flag_summary, "Figure2B_technical_flags.csv")
write_source(coverage, "Figure2C_signature_coverage.csv")
fig2 <- (p2a | p2b) / p2c + plot_annotation(tag_levels = "A") + plot_layout(heights = c(0.82, 1.25))
save_publication_figure(fig2, file.path("results", "figures", "Figure2_cohort_qc_and_coverage"), 9.2, 8.0)

# Figure 3: primary published-signature transportability ---------------------
benchmark <- read_csv(file.path("results", "signatures", "benchmark_performance.csv"))
primary <- benchmark[benchmark$evaluation_tier == "primary", ]
primary$signature_name <- unname(signature_names[primary$signature_id])
primary$signature_name <- factor(primary$signature_name, levels = rev(signature_classes$signature_name))
primary$direction_label <- ifelse(primary$observed_direction == "concordant_higher_in_DR", "Concordant", "Reversed")
primary$dataset_id <- factor(primary$dataset_id, levels = c("GSE221521", "GSE189005", "GSE185011"))

p3 <- ggplot(primary, aes(auroc, signature_name, colour = direction_label)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "#777777") +
  geom_errorbar(aes(xmin = auroc_ci_low, xmax = auroc_ci_high), orientation = "y", width = 0.16, linewidth = 0.55) +
  geom_point(size = 2.5) +
  facet_wrap(~dataset_id, nrow = 1) +
  scale_colour_manual(values = c(Concordant = "#0072B2", Reversed = "#D55E00")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "Independent primary evaluations show mixed transportability",
    subtitle = "Direction-aware scores; points are AUROC with 2,000-bootstrap 95% intervals",
    x = "AUROC for DR vs diabetes without DR", y = NULL, colour = "Observed direction"
  ) +
  theme_benchmark() +
  theme(legend.position = "bottom")

write_source(primary, "Figure3_primary_signature_performance.csv")
fig3 <- p3 + plot_annotation(tag_levels = "A")
save_publication_figure(fig3, file.path("results", "figures", "Figure3_signature_transportability"), 9.2, 5.9)

# Figure 4: complication specificity classification --------------------------
category_colours <- c(
  "insufficient evidence" = "#BDBDBD",
  "general diabetes signal" = "#56B4E9",
  "unstable/non-transportable" = "#E69F00"
)
class_plot <- signature_classes
class_plot$signature_name <- factor(class_plot$signature_name, levels = rev(signature_classes$signature_name))

p4a <- ggplot(class_plot, aes(1, signature_name, fill = specificity_category)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = specificity_category), size = 2.55) +
  scale_fill_manual(values = category_colours) +
  scale_x_continuous(breaks = NULL) +
  labs(title = "Final evidence category", x = NULL, y = NULL) +
  theme_benchmark() +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    legend.position = "none", panel.grid = element_blank()
  )

gate_specs <- list(
  "DR vs DM" = signature_classes$primary_supported_any,
  "DR vs HC" = signature_classes$health_control_supported,
  "DR vs DN" = signature_classes$dn_separation_supported,
  "DR vs DPN" = signature_classes$dpn_separation_supported,
  "Matched null" = signature_classes$matched_random_supported,
  "Locked cutoff" = signature_classes$valid_locked_cutoff,
  "Direction stable" = !signature_classes$direction_instability
)
gate_matrix <- do.call(rbind, lapply(names(gate_specs), function(gate_name) {
  data.frame(
    signature_id = signature_classes$signature_id,
    signature_name = signature_classes$signature_name,
    gate = gate_name,
    pass = gate_specs[[gate_name]],
    stringsAsFactors = FALSE
  )
}))
gate_matrix$signature_name <- factor(gate_matrix$signature_name, levels = rev(signature_classes$signature_name))
gate_matrix$gate <- factor(gate_matrix$gate, levels = names(gate_specs))

p4b <- ggplot(gate_matrix, aes(gate, signature_name, fill = pass)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(pass, "Y", "")), size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c(`TRUE` = "#009E73", `FALSE` = "#EFEFEF"), labels = c(`TRUE` = "Supported", `FALSE` = "Not supported")) +
  labs(title = "Prespecified evidence gates", x = NULL, y = NULL, fill = NULL) +
  theme_benchmark() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom")

write_source(class_plot, "Figure4A_specificity_classes.csv")
write_source(gate_matrix, "Figure4B_specificity_gates.csv")
fig4 <- (p4a | p4b) + plot_annotation(tag_levels = "A") + plot_layout(widths = c(0.9, 1.6))
save_publication_figure(fig4, file.path("results", "figures", "Figure4_complication_specificity"), 10.0, 5.8)

# Figure 5: pathway model performance, gates, and label permutation -----------
algorithm_perf <- read_csv(file.path("results", "pathway", "nested_algorithm_performance.csv"))
algorithm_labels <- c(
  simple_unpenalized_pathway_score = "Simple pathway score",
  ridge_logistic = "Ridge logistic",
  elastic_net_logistic = "Elastic-net logistic"
)
algorithm_perf$algorithm_label <- unname(algorithm_labels[algorithm_perf$algorithm])
algorithm_perf$algorithm_label <- factor(algorithm_perf$algorithm_label, levels = rev(unname(algorithm_labels)))

p5a <- ggplot(algorithm_perf, aes(aggregate_oof_auroc, algorithm_label, colour = selected)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "#777777") +
  geom_errorbar(aes(xmin = aggregate_oof_auroc_ci_low, xmax = aggregate_oof_auroc_ci_high), orientation = "y", width = 0.18, linewidth = 0.6) +
  geom_point(size = 2.7) +
  scale_colour_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "#0072B2"), labels = c(`TRUE` = "Selected", `FALSE` = "Candidate")) +
  scale_x_continuous(limits = c(0.45, 0.9), breaks = seq(0.5, 0.9, 0.1)) +
  labs(title = "Repeated nested-CV performance", x = "Aggregate out-of-fold AUROC", y = NULL, colour = NULL) +
  theme_benchmark() + theme(legend.position = "bottom")

external <- read_csv(file.path("results", "pathway", "external_performance.csv"))
external <- external[external$contrast == "DR_vs_DM_NO_DR", ]
external$model_label <- "Primary locked model"
names(external)[names(external) == "auroc_ci_low"] <- "ci_low"
names(external)[names(external) == "auroc_ci_high"] <- "ci_high"
variants_external <- read_csv(file.path("results", "sensitivity", "pathway_variant_external_performance.csv"))
variants_external$model_label <- ifelse(
  variants_external$variant == "hallmark_only_all_samples", "Hallmark-only sensitivity", "Flag-exclusion sensitivity"
)
names(variants_external)[names(variants_external) == "auroc_ci_low"] <- "ci_low"
names(variants_external)[names(variants_external) == "auroc_ci_high"] <- "ci_high"
external_plot <- rbind(
  external[c("dataset_id", "model_label", "auroc", "ci_low", "ci_high")],
  variants_external[c("dataset_id", "model_label", "auroc", "ci_low", "ci_high")]
)
external_plot$model_label <- factor(external_plot$model_label, levels = c("Flag-exclusion sensitivity", "Hallmark-only sensitivity", "Primary locked model"))

p5b <- ggplot(external_plot, aes(auroc, model_label)) +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "#777777") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15, linewidth = 0.55, colour = "#0072B2") +
  geom_point(size = 2.4, colour = "#0072B2") +
  facet_wrap(~dataset_id, nrow = 1) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(title = "External performance was not rescued", x = "AUROC for DR vs diabetes without DR", y = NULL) +
  theme_benchmark()

gates <- read_csv(file.path("results", "pathway", "consensus_gates.csv"))
gate_labels <- c(
  discovery_oof_interval = "Discovery OOF interval",
  gse189005_external_interval = "GSE189005 interval",
  gse185011_external_direction = "GSE185011 direction",
  active_pathway_count = "Sparse active set",
  outer_active_set_jaccard = "Outer-fold overlap",
  selected_pathway_sign_stability = "Coefficient signs",
  external_fixed_cutoff_non_degenerate = "External cutoff",
  complication_fixed_cutoff = "Complication cutoff",
  retinal_all_samples = "Retinal trend",
  retinal_flag_exclusion = "Retinal flag sensitivity"
)
gates$gate_label <- unname(gate_labels[gates$gate])
gates$gate_label <- factor(gates$gate_label, levels = rev(unname(gate_labels)))
gates$value_label <- ifelse(gates$pass, "PASS", "FAIL")

p5c <- ggplot(gates, aes(1, gate_label, fill = pass)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = value_label), size = 2.7, fontface = "bold") +
  scale_fill_manual(values = c(`TRUE` = "#009E73", `FALSE` = "#D55E00")) +
  scale_x_continuous(breaks = NULL) +
  labs(title = sprintf("Consensus gates: %d/10 passed", sum(gates$pass)), x = NULL, y = NULL) +
  theme_benchmark() + theme(legend.position = "none", panel.grid = element_blank())

permutations <- read_csv(file.path("results", "sensitivity", "pathway_label_permutations.csv"))
permutation_summary <- read_csv(file.path("results", "sensitivity", "pathway_label_permutation_summary.csv"))
observed_auc <- permutation_summary$observed_first_repeat_auroc[1]
empirical_p <- permutation_summary$empirical_p_upper[1]

p5d <- ggplot(permutations, aes(null_auroc)) +
  geom_histogram(binwidth = 0.025, boundary = 0.5, fill = "#BDBDBD", colour = "white") +
  geom_vline(xintercept = observed_auc, colour = "#D55E00", linewidth = 0.9) +
  annotate("text", x = observed_auc, y = Inf, label = sprintf("Observed %.3f\nP = %.4f", observed_auc, empirical_p), hjust = 1.08, vjust = 1.15, size = 3, colour = "#D55E00") +
  labs(title = "Limited nested label-permutation audit", subtitle = "200 fully nested ridge permutations", x = "First-repeat out-of-fold AUROC", y = "Permutations") +
  theme_benchmark()

write_source(algorithm_perf, "Figure5A_nested_algorithm_performance.csv")
write_source(external_plot, "Figure5B_external_and_sensitivity_performance.csv")
write_source(gates, "Figure5C_consensus_gates.csv")
write_source(permutations, "Figure5D_label_permutations.csv")
write_source(permutation_summary, "Figure5D_label_permutation_summary.csv")
fig5 <- (p5a | p5b) / (p5c | p5d) + plot_annotation(tag_levels = "A") + plot_layout(heights = c(1, 1.25))
save_publication_figure(fig5, file.path("results", "figures", "Figure5_pathway_model"), 10.5, 8.0)

# Figure 6: donor-aware blood-retina concordance ------------------------------
retinal_scores <- read_csv(file.path("results", "retina", "retinal_signature_scores.csv"))
green_scores <- retinal_scores[retinal_scores$signature_id == "SIG_P421_GREEN4", ]
stage_levels <- c("CONTROL", "DIABETES_NO_DR", "NPDR", "NPDR_DME", "PDR_DME")
stage_labels <- c("Ctrl", "DM", "NPDR", "NPDR+DME", "PDR+DME")
green_scores$dr_stage <- factor(green_scores$dr_stage, levels = stage_levels, labels = stage_labels)

p6a <- ggplot(green_scores, aes(dr_stage, score_z, fill = dr_stage)) +
  geom_boxplot(width = 0.67, outlier.shape = NA, alpha = 0.82) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.55) +
  facet_wrap(~retinal_region, nrow = 1) +
  scale_fill_manual(values = c("#999999", "#56B4E9", "#009E73", "#E69F00", "#D55E00")) +
  labs(title = "Green-module-4 retinal scores", subtitle = "Displayed by stage and region; inference uses donor-aware models", x = NULL, y = "Standardized signature score") +
  theme_benchmark() + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7.5), legend.position = "none")

mixed <- read_csv(file.path("results", "retina", "retinal_ordinal_trends.csv"))
dup <- read_csv(file.path("results", "retina", "retinal_duplicatecor_ordinal_trends.csv"))
flag <- read_csv(file.path("results", "retina", "retinal_flag_exclusion_ordinal_trends.csv"))
green_models <- rbind(
  data.frame(model = "Mixed model: all samples", estimate = mixed$estimate_z_per_stage[mixed$signature_id == "SIG_P421_GREEN4"], ci_low = mixed$ci_low[mixed$signature_id == "SIG_P421_GREEN4"], ci_high = mixed$ci_high[mixed$signature_id == "SIG_P421_GREEN4"]),
  data.frame(model = "Duplicate correlation: all samples", estimate = dup$estimate_z[dup$signature_id == "SIG_P421_GREEN4"], ci_low = dup$ci_low[dup$signature_id == "SIG_P421_GREEN4"], ci_high = dup$ci_high[dup$signature_id == "SIG_P421_GREEN4"]),
  data.frame(model = "Duplicate correlation: flags excluded", estimate = flag$estimate_z[flag$signature_id == "SIG_P421_GREEN4"], ci_low = flag$ci_low[flag$signature_id == "SIG_P421_GREEN4"], ci_high = flag$ci_high[flag$signature_id == "SIG_P421_GREEN4"])
)
green_models$model <- factor(green_models$model, levels = rev(green_models$model))

p6b <- ggplot(green_models, aes(estimate, model)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#777777") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15, linewidth = 0.6, colour = "#009E73") +
  geom_point(size = 2.7, colour = "#009E73") +
  labs(title = "Robust ordinal stage trend", x = "SD per DR stage (95% CI)", y = NULL) +
  theme_benchmark()

mixed$signature_name <- unname(signature_names[mixed$signature_id])
mixed$signature_name <- factor(mixed$signature_name, levels = rev(signature_classes$signature_name))
mixed$highlight <- mixed$signature_id == "SIG_P421_GREEN4"

p6c <- ggplot(mixed, aes(estimate_z_per_stage, signature_name, colour = highlight)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#777777") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.14, linewidth = 0.5) +
  geom_point(size = 2.3) +
  scale_colour_manual(values = c(`TRUE` = "#009E73", `FALSE` = "#7F7F7F")) +
  labs(title = "Ordinal trends across all signatures", x = "SD per DR stage (95% CI)", y = NULL) +
  theme_benchmark() + theme(legend.position = "none")

pathway_retina <- read_csv(file.path("results", "pathway", "retinal_locked_model_ordinal.csv"))
pathway_retina$model_label <- c("Mixed: all samples", "Duplicate correlation: all", "Duplicate correlation: flags excluded")
pathway_retina$model_label <- factor(pathway_retina$model_label, levels = rev(pathway_retina$model_label))

p6d <- ggplot(pathway_retina, aes(estimate_z_per_stage, model_label)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#777777") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15, linewidth = 0.6, colour = "#D55E00") +
  geom_point(size = 2.6, colour = "#D55E00") +
  labs(title = "Locked pathway model lacks retinal concordance", x = "SD per DR stage (95% CI)", y = NULL) +
  theme_benchmark()

write_source(green_scores, "Figure6A_green_module_scores.csv")
write_source(green_models, "Figure6B_green_module_model_sensitivity.csv")
write_source(mixed, "Figure6C_all_signature_ordinal_trends.csv")
write_source(pathway_retina, "Figure6D_pathway_retinal_trends.csv")
fig6 <- ((p6a / p6b) | (p6c / p6d)) + plot_annotation(tag_levels = "A") + plot_layout(widths = c(1.25, 1))
save_publication_figure(fig6, file.path("results", "figures", "Figure6_blood_retina_concordance"), 10.5, 8.2)

cat("Created Figures 1-6 with PDF, 300-dpi PNG, and source-data tables.\n")
