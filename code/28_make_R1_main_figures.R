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
datasets <- data.table(
  dataset = c("GSE149512", "GSE145467", "GSE9210", "GSE216907", "GSE238078", "GSE154535", "GSE169062"),
  role = c("Single-cell discovery", "External OA validation", "External OA validation", "Mixed-control sensitivity", "Spermatocyte exploratory", "Descriptive single-cell support", "Pathology-context support"),
  comparison = c("5 adult normal; 7 NOA donors", "10 OA; 10 NOA", "11 OA; 47 NOA", "6 mixed controls; 8 NOA", "3 patients per group", "3 iNOA; 1 OA donors", "2 Klinefelter; 2 idiopathic donors"),
  evidence = c("Discovery", "Validation", "Validation", "Sensitivity", "Exploratory", "Exploratory", "Exploratory"),
  y = rev(seq_len(7))
)
fwrite(datasets, "results/source_data/Fig1_R1_dataset_roles.csv")

p1a <- ggplot(datasets, aes(x = 0, y = y)) +
  geom_label(aes(label = dataset, fill = evidence), size = 2.5, label.size = 0.3, colour = "black", show.legend = FALSE) +
  geom_text(aes(x = 1.45, label = role), hjust = 0, size = 2.5) +
  geom_text(aes(x = 4.60, label = comparison), hjust = 0, size = 2.2, colour = "#3F3F3F") +
  scale_fill_manual(values = c(Discovery = "#A6CEE3", Validation = "#B2DF8A", Sensitivity = "#FDBF6F", Exploratory = "#D9D9D9")) +
  annotate("text", x = 0, y = 7.75, label = "Dataset", fontface = "bold", size = 2.6) +
  annotate("text", x = 1.45, y = 7.75, label = "Fixed role", fontface = "bold", hjust = 0, size = 2.6) +
  annotate("text", x = 4.60, y = 7.75, label = "Cohort structure", fontface = "bold", hjust = 0, size = 2.6) +
  coord_cartesian(xlim = c(-0.9, 8.5), ylim = c(0.35, 8.15), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(5.5, 5.5, 5.5, 15))

steps <- data.table(
  x = 1:4,
  label = c("Define tissue-state signatures\nin donor-level single-cell data", "Test fixed signatures\nin independent OA cohorts", "Use mixed-control bulk data\nfor sensitivity only", "Keep cell-state and clinical\ninterpretations exploratory"),
  fill = c("#A6CEE3", "#B2DF8A", "#FDBF6F", "#D9D9D9")
)
p1b <- ggplot(steps, aes(x = x, y = 0)) +
  geom_segment(data = steps[x < 4], aes(xend = x + 0.78, yend = 0), arrow = arrow(length = unit(1.5, "mm")), linewidth = 0.35, colour = "#6A6A6A") +
  geom_label(aes(label = label, fill = fill), size = 2.3, label.size = 0.3, colour = "black", show.legend = FALSE, label.padding = unit(0.18, "lines")) +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0.4, 4.6), ylim = c(-0.55, 0.55), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(8, 3, 8, 3))

fig1 <- (p1a / p1b) + plot_layout(heights = c(5, 1)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 9))
save_r1(fig1, "results/figures/Figure_1_R1_study_design", 183, 130)

# Figure 4: transparent presentation of the GSE216907 within-cohort sensitivity.
circ <- fread("processed_results/GSE216907_circularity_sensitivity_sample_scores.csv")
circ[, analysis_group := factor(analysis_group, levels = c("Control", "NOA"))]
col_diag <- fread("results/tables/GSE216907_remodeling_axis_collinearity_diagnostics.csv")
fwrite(circ[, .(sample, Sample_title, group, analysis_group, remodeling_axis_original)], "results/source_data/Fig4_R1_panelA_axis_scores.csv")

p4a <- ggplot(circ, aes(x = remodeling_axis_original, y = analysis_group, colour = analysis_group)) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "#808080") +
  geom_jitter(height = 0.10, width = 0, size = 2.1) +
  scale_colour_manual(values = c(Control = "#6E6E6E", NOA = "#2C7FB8")) +
  labs(x = "Within-cohort remodeling axis", y = NULL,
       subtitle = sprintf("Axis-label correlation r=%.3f; VIF=%.2f", col_diag$remodeling_axis_pearson_r_with_NOA_label, col_diag$VIF_for_NOA_label_in_two_predictor_model)) +
  theme_r1() + theme(legend.position = "none", plot.subtitle = element_text(size = 6))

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
  annotate("label", x = 0, y = 0.34, label = "Interpretation boundary", fontface = "bold", size = 2.8, fill = "#F2F2F2", label.size = 0.25) +
  annotate("text", x = 0, y = 0.04, label = "The axis is almost completely separated by disease label.\nAttenuation after adjustment is therefore reported as a within-cohort\ndescriptive sensitivity analysis, not a causal decomposition.", size = 2.45, lineheight = 1.15) +
  coord_cartesian(xlim = c(-1, 1), ylim = c(-0.45, 0.55), clip = "off") +
  theme_void(base_family = "Arial")

fig4 <- (p4a | p4b) / p4c + plot_layout(heights = c(1, 0.45)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 9))
save_r1(fig4, "results/figures/Figure_4_R1_mixed_control_sensitivity", 183, 125)
