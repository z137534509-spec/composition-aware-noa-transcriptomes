suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ragg)
  library(svglite)
})

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/source_data", recursive = TRUE, showWarnings = FALSE)

palette <- c(OA = "#6E6E6E", NOA = "#2C7FB8", Exploratory = "#7A7A7A", Sensitivity = "#C77800")
theme_r1 <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.text = element_text(size = base_size - 0.7),
      axis.title = element_text(size = base_size),
      plot.title = element_text(size = base_size + 0.5, face = "bold"),
      plot.tag = element_text(size = base_size + 1.2, face = "bold"),
      panel.grid = element_blank()
    )
}

save_r1 <- function(plot, base, width_mm = 183, height_mm = 120) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  svglite::svglite(paste0(base, ".svg"), width = w, height = h)
  print(plot); dev.off()
  grDevices::cairo_pdf(paste0(base, ".pdf"), width = w, height = h, family = "Arial")
  print(plot); dev.off()
  ragg::agg_tiff(paste0(base, ".tiff"), width = w, height = h, units = "in", res = 600, compression = "lzw")
  print(plot); dev.off()
}

# Figure 1: dataset roles and evidence hierarchy.
# The design intentionally uses a restrained evidence map instead of workflow boxes:
# roles are communicated by position, typography, and small colour keys rather than
# decorative labels.
datasets <- data.table(
  dataset = c("GSE149512", "GSE145467", "GSE9210", "GSE216907", "GSE238078", "GSE154535", "GSE169062"),
  role = c("Single-cell discovery", "External OA validation", "External OA validation", "Mixed-control sensitivity", "Spermatocyte exploratory", "Descriptive single-cell support", "Pathology-context support"),
  comparison = c("5 adult normal; 7 NOA donors", "10 OA; 10 NOA", "11 OA; 47 NOA", "6 mixed controls; 8 NOA", "3 patients per group", "3 iNOA; 1 OA donors", "2 Klinefelter; 2 idiopathic donors"),
  evidence = c("Discovery", "Validation", "Validation", "Sensitivity", "Exploratory", "Exploratory", "Exploratory"),
  y = rev(seq_len(7))
)
datasets[, evidence_colour := fifelse(evidence == "Discovery", "#4C78A8",
  fifelse(evidence == "Validation", "#2C7FB8",
    fifelse(evidence == "Sensitivity", "#C77800", "#8A8A8A")))]
fwrite(datasets, "results/source_data/Fig1_R1_dataset_roles.csv")

p1a <- ggplot(datasets, aes(y = y)) +
  geom_segment(aes(x = -0.33, xend = -0.33, y = y - 0.27, yend = y + 0.27, colour = evidence_colour), linewidth = 1.0, show.legend = FALSE) +
  geom_text(aes(x = 0, label = dataset), hjust = 0, size = 2.45, fontface = "bold") +
  geom_text(aes(x = 2.00, label = role), hjust = 0, size = 2.35) +
  geom_text(aes(x = 5.40, label = comparison), hjust = 0, size = 2.15, colour = "#454545") +
  geom_segment(aes(x = -0.42, xend = 8.95, y = y - 0.52, yend = y - 0.52), linewidth = 0.20, colour = "#D8D8D8") +
  scale_colour_identity() +
  annotate("text", x = 0, y = 7.78, label = "Dataset", fontface = "bold", size = 2.55, hjust = 0) +
  annotate("text", x = 2.00, y = 7.78, label = "Fixed role", fontface = "bold", size = 2.55, hjust = 0) +
  annotate("text", x = 5.40, y = 7.78, label = "Cohort structure", fontface = "bold", size = 2.55, hjust = 0) +
  annotate("segment", x = -0.42, xend = 8.95, y = 7.43, yend = 7.43, linewidth = 0.45) +
  coord_cartesian(xlim = c(-0.55, 9.0), ylim = c(0.25, 8.15), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(4, 3, 3, 9))

steps <- data.table(
  x = 1:4,
  heading = c("Discovery", "Primary validation", "Sensitivity analysis", "Exploratory interpretation"),
  detail = c("Define tissue-state signatures\nin donor-level single-cell data", "Test fixed signatures\nin two independent OA cohorts", "Use mixed-control bulk data\nwithin cohort only", "Keep cell-state and clinical\ninferences descriptive"),
  colour = c("#4C78A8", "#2C7FB8", "#C77800", "#8A8A8A")
)
p1b <- ggplot(steps, aes(x = x)) +
  geom_segment(data = steps[x < 4], aes(x = x + 0.30, xend = x + 0.68, y = 0.04, yend = 0.04), arrow = arrow(length = unit(1.15, "mm")), linewidth = 0.32, colour = "#777777") +
  geom_segment(aes(x = x - 0.28, xend = x + 0.28, y = 0.20, yend = 0.20, colour = colour), linewidth = 0.9, show.legend = FALSE) +
  geom_text(aes(y = 0.42, label = heading), fontface = "bold", size = 2.25) +
  geom_text(aes(y = -0.26, label = detail), size = 2.05, lineheight = 1.05) +
  scale_colour_identity() +
  coord_cartesian(xlim = c(0.48, 4.52), ylim = c(-0.52, 0.62), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(5, 2, 7, 2))

fig1 <- (p1a / p1b) + plot_layout(heights = c(5.2, 1.1)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 9))
save_r1(fig1, "results/figures/Figure_1_R1_study_design", 183, 118)

# Figure 4: transparent presentation of the GSE216907 within-cohort sensitivity.
circ <- fread("processed_results/GSE216907_circularity_sensitivity_sample_scores.csv")
circ[, analysis_group := factor(analysis_group, levels = c("Control", "NOA"))]
col_diag <- fread("results/tables/GSE216907_remodeling_axis_collinearity_diagnostics.csv")
fwrite(circ[, .(sample, Sample_title, group, analysis_group, remodeling_axis_original)], "results/source_data/Fig4_R1_panelA_axis_scores.csv")

p4a <- ggplot(circ, aes(x = remodeling_axis_original, y = analysis_group, colour = analysis_group)) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "#808080") +
  geom_jitter(height = 0.09, width = 0, size = 2.05) +
  scale_colour_manual(values = c(Control = "#6E6E6E", NOA = "#2C7FB8")) +
  labs(x = "Within-cohort remodeling axis", y = NULL,
       title = "Remodeling axis by diagnostic group",
       subtitle = sprintf("Pearson r = %.3f; VIF = %.2f", col_diag$remodeling_axis_pearson_r_with_NOA_label, col_diag$VIF_for_NOA_label_in_two_predictor_model)) +
  theme_r1() + theme(legend.position = "none", plot.title = element_text(size = 7, face = "bold"), plot.subtitle = element_text(size = 6, colour = "#4A4A4A"))

models <- fread("processed_results/GSE216907_circularity_sensitivity_models.csv")
models <- models[module %in% c("Germ_cell_meiosis", "BTB_niche") & model %in% c("Unadjusted", "Adjusted: original remodeling axis")]
models[, model_short := fifelse(model == "Unadjusted", "Unadjusted", "Axis adjusted")]
models[, module_label := factor(module, levels = c("Germ_cell_meiosis", "BTB_niche"), labels = c("Germ cell/meiosis", "BTB/niche"))]
fwrite(models, "results/source_data/Fig4_R1_panelB_module_sensitivity.csv")

p4b <- ggplot(models, aes(x = group_coef_NOA_vs_Control, y = module_label, colour = model_short)) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "#808080") +
  geom_errorbar(aes(xmin = group_ci_low, xmax = group_ci_high), width = 0.16, linewidth = 0.35, position = position_dodge(width = 0.55)) +
  geom_point(size = 2.0, position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = c(Unadjusted = "#2C7FB8", `Axis adjusted` = "#C77800")) +
  labs(x = "NOA minus mixed-control coefficient", y = NULL, colour = NULL) +
  theme_r1() + theme(legend.position = "bottom", legend.text = element_text(size = 6), legend.title = element_blank())

p4c <- ggplot(data.table(x = 0, y = 0), aes(x, y)) +
  annotate("text", x = -0.93, y = 0.36, label = "Collinearity summary", hjust = 0, fontface = "bold", size = 2.85) +
  annotate("segment", x = -0.93, xend = 0.93, y = 0.20, yend = 0.20, linewidth = 0.35, colour = "#777777") +
  annotate("text", x = -0.93, y = 0.02, label = "Axis-label correlation", hjust = 0, size = 2.35, colour = "#4A4A4A") +
  annotate("text", x = -0.08, y = 0.02, label = sprintf("%.3f", col_diag$remodeling_axis_pearson_r_with_NOA_label), hjust = 1, size = 2.55, fontface = "bold") +
  annotate("text", x = 0.06, y = 0.02, label = "VIF for NOA label", hjust = 0, size = 2.35, colour = "#4A4A4A") +
  annotate("text", x = 0.93, y = 0.02, label = sprintf("%.2f", col_diag$VIF_for_NOA_label_in_two_predictor_model), hjust = 1, size = 2.55, fontface = "bold") +
  annotate("text", x = -0.93, y = -0.32, label = "Adjusted coefficients are reported as descriptive sensitivity analyses,\nnot as a causal decomposition.", hjust = 0, size = 2.40, lineheight = 1.12) +
  coord_cartesian(xlim = c(-1, 1), ylim = c(-0.55, 0.55), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(4, 4, 4, 4))

fig4 <- (p4a | p4b) / p4c + plot_layout(heights = c(1, 0.38)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 9))
save_r1(fig4, "results/figures/Figure_4_R1_mixed_control_sensitivity", 183, 112)
