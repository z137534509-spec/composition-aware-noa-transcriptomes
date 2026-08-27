suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

dir.create("results/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/source_data", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/14_make_main_fig3_gse216907.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Figure 3 build started: ", Sys.time())

palette <- c(
  Control = "#6C7A89",
  NOA = "#B04A3A",
  decrease = "#3A6EA5",
  increase = "#B04A3A",
  neutral = "#767676",
  line = "#2F2F2F",
  light = "#E6E6E6",
  sig = "#B04A3A",
  ns = "#9B9B9B"
)
pal <- function(x) unname(palette[x])

theme_nature_contract <- function(base_size = 6.6, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.28, colour = "black"),
      axis.ticks = element_line(linewidth = 0.25, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, colour = "black"),
      legend.title = element_text(size = base_size - 0.4),
      legend.text = element_text(size = base_size - 0.7),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 0.2, face = "bold"),
      plot.title = element_text(size = base_size + 0.5, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.4, colour = "#555555", hjust = 0),
      panel.grid = element_blank()
    )
}
theme_set(theme_nature_contract())

save_pub_r <- function(plot, filename, width_mm = 183, height_mm = 170, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite::svglite(paste0(filename, ".svg"), width = w, height = h)
  print(plot)
  dev.off()
  grDevices::cairo_pdf(paste0(filename, ".pdf"), width = w, height = h, family = "Arial")
  print(plot)
  dev.off()
  ragg::agg_tiff(paste0(filename, ".tiff"), width = w, height = h, units = "in", res = dpi, compression = "lzw")
  print(plot)
  dev.off()
  ragg::agg_png(paste0(filename, "_preview.png"), width = w, height = h, units = "in", res = 220)
  print(plot)
  dev.off()
}

fmt_fdr <- function(x) {
  ifelse(is.na(x), "n/a",
         ifelse(x < 0.001, "FDR<0.001",
                paste0("FDR=", signif(x, 2))))
}

clean_name <- function(x) {
  x <- gsub("^HALLMARK_", "", x)
  x <- gsub("^GOBP_", "", x)
  x <- gsub("_", " ", x)
  tools::toTitleCase(tolower(x))
}

signature_scores <- fread("results/tables/GSE216907_sc_derived_celltype_signature_scores.csv")
signature_stats <- fread("results/tables/GSE216907_sc_derived_celltype_signature_stats.csv")
nnls_axes <- fread("results/tables/GSE216907_NNLS_deconvolution_axes.csv")
nnls_axis_stats <- fread("results/tables/GSE216907_NNLS_deconvolution_axis_group_stats.csv")
gsea_h <- fread("results/tables/GSE216907_GSEA_Hallmark_NOA_vs_Control.csv")
composition <- fread("results/tables/GSE216907_module_composition_sensitivity.csv")
correlations <- fread("results/tables/GSE216907_signature_module_spearman_correlations.csv")

cell_order <- c("Spermatid", "Spermatocyte", "Spermatogonia", "Sertoli", "Myoid_Stromal", "Macrophage")
cell_labels <- c(
  Spermatid = "Spermatid",
  Spermatocyte = "Spermatocyte",
  Spermatogonia = "Spermatogonia",
  Sertoli = "Sertoli",
  Myoid_Stromal = "Myoid/stromal",
  Macrophage = "Macrophage"
)

panel_a <- signature_stats[signature %in% cell_order]
panel_a[, signature := factor(signature, levels = rev(cell_order), labels = rev(cell_labels[cell_order]))]
panel_a[, direction := ifelse(delta_NOA_minus_Control >= 0, "increase", "decrease")]
panel_a[, sig := ifelse(FDR < 0.05, "FDR<0.05", "n.s.")]
fwrite(panel_a, "results/source_data/Fig3_panelA_signature_delta.csv")

p_a <- ggplot(panel_a, aes(x = delta_NOA_minus_Control, y = signature)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = palette["neutral"]) +
  geom_point(aes(fill = direction, shape = sig), size = 2.6, colour = "black", stroke = 0.25) +
  geom_text(aes(label = fmt_fdr(FDR)), hjust = -0.08,
            size = 1.85, colour = "#333333") +
  scale_fill_manual(values = c(decrease = pal("decrease"), increase = pal("increase")), guide = "none") +
  scale_shape_manual(values = c("FDR<0.05" = 21, "n.s." = 24), guide = "none") +
  coord_cartesian(xlim = c(-2.05, 1.95), clip = "off") +
  labs(
    title = "Single-cell signatures in bulk",
    subtitle = "NOA versus mixed controls",
    x = "Delta signature score",
    y = NULL
  ) +
  theme(legend.position = "bottom", plot.margin = margin(4, 18, 4, 4))

score_cols <- paste0(cell_order, "_signature_score")
score_cols <- intersect(score_cols, names(signature_scores))
panel_b <- melt(
  signature_scores,
  id.vars = c("sample", "sample_short", "group", "analysis_group"),
  measure.vars = score_cols,
  variable.name = "signature",
  value.name = "score"
)
panel_b[, signature := sub("_signature_score$", "", signature)]
panel_b <- panel_b[signature %in% c("Spermatid", "Spermatocyte", "Myoid_Stromal", "Macrophage")]
panel_b[, signature := factor(signature,
                              levels = c("Spermatid", "Spermatocyte", "Myoid_Stromal", "Macrophage"),
                              labels = c("Spermatid", "Spermatocyte", "Myoid/stromal", "Macrophage"))]
panel_b[, analysis_group := factor(analysis_group, levels = c("Control", "NOA"))]
fwrite(panel_b, "results/source_data/Fig3_panelB_signature_scores.csv")

p_b <- ggplot(panel_b, aes(x = analysis_group, y = score, colour = analysis_group)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = palette["light"]) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.28, width = 0.58, alpha = 0.08) +
  geom_jitter(width = 0.11, size = 1.7, alpha = 0.95) +
  facet_wrap(~ signature, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c(Control = pal("Control"), NOA = pal("NOA")), guide = "none") +
  labs(
    title = "Donor-level signature scores",
    subtitle = "Points are bulk samples",
    x = NULL,
    y = "Mean z score"
  ) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

axis_labels <- c(
  germline_weight = "Germline",
  somatic_immune_weight = "Somatic/immune",
  stromal_macrophage_weight = "Stromal/Mac"
)
panel_c <- melt(
  nnls_axes,
  id.vars = c("sample", "sample_short", "group", "analysis_group"),
  measure.vars = names(axis_labels),
  variable.name = "axis",
  value.name = "nnls_weight"
)
panel_c[, axis := factor(axis, levels = names(axis_labels), labels = axis_labels)]
panel_c[, analysis_group := factor(analysis_group, levels = c("Control", "NOA"))]
fwrite(panel_c, "results/source_data/Fig3_panelC_NNLS_axes.csv")

p_c <- ggplot(panel_c, aes(x = axis, y = nnls_weight, colour = analysis_group)) +
  geom_boxplot(position = position_dodge(width = 0.66), outlier.shape = NA, linewidth = 0.28, width = 0.50, alpha = 0.08) +
  geom_point(position = position_jitterdodge(jitter.width = 0.06, dodge.width = 0.66), size = 1.7, alpha = 0.95) +
  scale_colour_manual(values = c(Control = pal("Control"), NOA = pal("NOA")), name = NULL) +
  scale_y_continuous(labels = label_number(accuracy = 0.01)) +
  labs(
    title = "Exploratory NNLS deconvolution",
    subtitle = "Normalized weights, not absolute fractions",
    x = NULL,
    y = "NNLS weight"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "bottom")

gsea_keep <- c(
  "HALLMARK_SPERMATOGENESIS",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION"
)
panel_d <- gsea_h[pathway %in% gsea_keep]
panel_d[, pathway_clean := clean_name(pathway)]
panel_d[pathway == "HALLMARK_TNFA_SIGNALING_VIA_NFKB", pathway_clean := "TNF/NF-kB Signaling"]
panel_d[pathway == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", pathway_clean := "EMT"]
panel_d[pathway == "HALLMARK_OXIDATIVE_PHOSPHORYLATION", pathway_clean := "Oxidative Phosphorylation*"]
panel_d[, direction := ifelse(NES >= 0, "increase", "decrease")]
setorder(panel_d, NES)
panel_d[, pathway_clean := factor(pathway_clean, levels = pathway_clean)]
fwrite(panel_d, "results/source_data/Fig3_panelD_GSEA_Hallmark.csv")

p_d <- ggplot(panel_d, aes(x = NES, y = pathway_clean, fill = direction)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = palette["neutral"]) +
  geom_col(width = 0.68, colour = NA) +
  scale_fill_manual(values = c(decrease = pal("decrease"), increase = pal("increase")), guide = "none") +
  labs(
    title = "Unbiased Hallmark GSEA",
    subtitle = "*bulk OXPHOS is composition-sensitive",
    x = "NES",
    y = NULL
  )

module_order <- c("Germ_cell_meiosis", "BTB_niche", "Stress_senescence", "Sertoli_support", "Mito_OXPHOS")
module_labels <- c(
  Germ_cell_meiosis = "Germ cell/meiosis",
  BTB_niche = "BTB/niche",
  Stress_senescence = "Stress/senescence",
  Sertoli_support = "Sertoli support",
  Mito_OXPHOS = "Mito/OXPHOS"
)
panel_e <- composition[module %in% module_order & model %in% c("Unadjusted", "Adjust_remodeling_axis")]
panel_e[, module_clean := factor(module, levels = rev(module_order), labels = rev(module_labels[module_order]))]
panel_e[, model_clean := factor(model,
                                levels = c("Unadjusted", "Adjust_remodeling_axis"),
                                labels = c("Unadjusted", "Adjusted for remodeling axis"))]
y_index <- data.table(module_clean = levels(panel_e$module_clean), y_base = seq_along(levels(panel_e$module_clean)))
panel_e <- merge(panel_e, y_index, by = "module_clean", all.x = TRUE)
panel_e[, y_pos := y_base + fifelse(model == "Unadjusted", 0.13, -0.13)]
fwrite(panel_e, "results/source_data/Fig3_panelE_composition_sensitivity.csv")

p_e <- ggplot(panel_e, aes(y = y_pos, x = group_coef_NOA_vs_Control, colour = model_clean)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = palette["neutral"]) +
  geom_segment(aes(x = group_ci_low, xend = group_ci_high, yend = y_pos), linewidth = 0.45) +
  geom_point(size = 2.0) +
  scale_y_continuous(breaks = y_index$y_base, labels = y_index$module_clean, expand = expansion(mult = c(0.05, 0.1))) +
  scale_colour_manual(values = c("Unadjusted" = pal("line"), "Adjusted for remodeling axis" = pal("NOA")), name = NULL) +
  labs(
    title = "Composition sensitivity",
    subtitle = "NOA effect before and after adjustment",
    x = "Group coefficient",
    y = NULL
  ) +
  theme(legend.position = "bottom")

heat_signatures <- c("Spermatid", "Spermatocyte", "Myoid_Stromal", "Macrophage", "Sertoli")
heat_modules <- c("Germ_cell_meiosis", "BTB_niche", "Stress_senescence", "Mito_OXPHOS", "Sertoli_support")
panel_f <- correlations[signature %in% heat_signatures & module %in% heat_modules]
panel_f[, signature_clean := factor(signature, levels = heat_signatures,
                                    labels = c("Spermatid", "Spermatocyte", "Myoid/stromal", "Macrophage", "Sertoli"))]
panel_f[, module_clean := factor(module, levels = rev(heat_modules), labels = rev(module_labels[heat_modules]))]
panel_f[, label := ifelse(FDR < 0.05, sprintf("%.2f*", spearman_rho), sprintf("%.2f", spearman_rho))]
fwrite(panel_f, "results/source_data/Fig3_panelF_signature_module_correlations.csv")

p_f <- ggplot(panel_f, aes(x = signature_clean, y = module_clean, fill = spearman_rho)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 1.7, colour = "black") +
  scale_fill_gradient2(low = "#3A6EA5", mid = "white", high = "#B04A3A",
                       midpoint = 0, limits = c(-1, 1), name = "Spearman\nrho") +
  labs(
    title = "Signature-module coupling",
    subtitle = "*FDR<0.05",
    x = NULL,
    y = NULL
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

top_row <- (p_a | p_b) + plot_layout(widths = c(0.9, 1.55))
middle_row <- (p_c | p_d) + plot_layout(widths = c(1.32, 1.0))
bottom_row <- (p_e | p_f) + plot_layout(widths = c(1.18, 1.05))

fig3 <- top_row / middle_row / bottom_row +
  plot_layout(heights = c(1.0, 1.0, 1.12), guides = "keep") +
  plot_annotation(
    title = "GSE216907 bulk transcriptomes capture a germline-low and somatic-high NOA remodeling axis",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 8.5, face = "bold"),
    plot.title = element_text(size = 8.0, face = "bold")
  )

save_pub_r(fig3, "results/main_figures/Fig3_GSE216907_bulk_sc_bridge_composition", width_mm = 183, height_mm = 176, dpi = 600)

message("Figure 3 build completed: ", Sys.time())
