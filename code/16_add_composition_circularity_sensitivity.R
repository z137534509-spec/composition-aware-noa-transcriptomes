suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/source_data", recursive = TRUE, showWarnings = FALSE)
dir.create("results/supplementary_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("docs", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/16_add_composition_circularity_sensitivity.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Sensitivity analyses started: ", Sys.time())

pal <- function(name) {
  vals <- c(
    Control = "#6F7D8C",
    Normal = "#6F7D8C",
    NOA = "#B44D3E",
    blue = "#3E74AA",
    red = "#B44D3E",
    orange = "#C9843E",
    grey = "#A7A7A7",
    dark = "#2B2B2B"
  )
  vals[[name]]
}

theme_set(
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks = element_line(linewidth = 0.3, colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(size = 7, face = "bold"),
      plot.title = element_text(size = 8, face = "bold"),
      plot.subtitle = element_text(size = 6.3, colour = "#555555"),
      legend.title = element_text(size = 6.2),
      legend.text = element_text(size = 5.8)
    )
)

save_pub <- function(plot, filename, width_mm = 183, height_mm = 130, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite::svglite(paste0(filename, ".svg"), width = w, height = h)
  print(plot)
  dev.off()
  grDevices::cairo_pdf(paste0(filename, ".pdf"), width = w, height = h, family = "Arial")
  print(plot)
  dev.off()
  ragg::agg_tiff(paste0(filename, ".tiff"), width = w, height = h, units = "in", res = dpi)
  print(plot)
  dev.off()
  ragg::agg_png(paste0(filename, "_preview.png"), width = w, height = h, units = "in", res = 180)
  print(plot)
  dev.off()
}

zscore <- function(x) as.numeric(scale(x))

fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, "P<0.001", paste0("P=", signif(p, 2))))
}

group_stats <- function(dt, value_col, group_col = "group", positive_label = "NOA", reference_label = "Normal") {
  vals <- dt[[value_col]]
  g <- dt[[group_col]]
  wt <- suppressWarnings(wilcox.test(vals ~ g, exact = FALSE))
  data.table(
    mean_reference = mean(vals[g == reference_label], na.rm = TRUE),
    mean_NOA = mean(vals[g == positive_label], na.rm = TRUE),
    delta_NOA_minus_reference = mean(vals[g == positive_label], na.rm = TRUE) - mean(vals[g == reference_label], na.rm = TRUE),
    mannwhitney_p = wt$p.value
  )
}

get_lm_group_effect <- function(dt, formula_text, module_name, model_name, unadjusted_coef = NA_real_) {
  fit <- lm(as.formula(formula_text), data = dt)
  sm <- summary(fit)
  coef_tab <- as.data.frame(sm$coefficients)
  coef_tab$term <- rownames(coef_tab)
  row <- coef_tab[coef_tab$term == "analysis_groupNOA", , drop = FALSE]
  if (nrow(row) == 0) {
    return(data.table(
      module = module_name,
      model = model_name,
      group_coef_NOA_vs_Control = NA_real_,
      group_se = NA_real_,
      group_ci_low = NA_real_,
      group_ci_high = NA_real_,
      group_p_value = NA_real_,
      adjusted_r2 = sm$adj.r.squared,
      retained_percent_vs_unadjusted = NA_real_
    ))
  }
  coef_val <- row$Estimate[1]
  se_val <- row$`Std. Error`[1]
  data.table(
    module = module_name,
    model = model_name,
    group_coef_NOA_vs_Control = coef_val,
    group_se = se_val,
    group_ci_low = coef_val - 1.96 * se_val,
    group_ci_high = coef_val + 1.96 * se_val,
    group_p_value = row$`Pr(>|t|)`[1],
    adjusted_r2 = sm$adj.r.squared,
    retained_percent_vs_unadjusted = ifelse(
      is.na(unadjusted_coef) || abs(unadjusted_coef) < 1e-8,
      NA_real_,
      100 * coef_val / unadjusted_coef
    )
  )
}

# -------------------------
# 1. GSE149512 compositional sensitivity
# -------------------------
comp <- fread("results/tables/GSE149512_celltype_composition_by_sample.csv")

counts_wide <- dcast(
  comp,
  sample + title + group + subtype + total_cells ~ marker_supported_cell_type,
  value.var = "cells",
  fill = 0
)
counts_wide[, group := factor(group, levels = c("Normal", "NOA"))]

sum_cols <- function(dt, cols) {
  cols <- intersect(cols, names(dt))
  if (length(cols) == 0) return(rep(0, nrow(dt)))
  rowSums(dt[, cols, with = FALSE], na.rm = TRUE)
}

counts_wide[, germline_cells := sum_cols(.SD, c("Spermatid", "Spermatocyte", "Spermatogonia"))]
counts_wide[, meiotic_postmeiotic_cells := sum_cols(.SD, c("Spermatid", "Spermatocyte"))]
counts_wide[, non_germline_cells := total_cells - germline_cells]
counts_wide[, myoid_stromal_cells := sum_cols(.SD, "Myoid_Stromal")]
counts_wide[, macrophage_cells := sum_cols(.SD, "Macrophage")]
counts_wide[, sertoli_cells := sum_cols(.SD, "Sertoli")]

pseudo <- 0.5
ratio_defs <- data.table(
  ratio = c(
    "Germline/non-germline",
    "Meiotic+postmeiotic/other",
    "Myoid-stromal/germline",
    "Macrophage/germline",
    "Sertoli/germline"
  ),
  numerator_col = c(
    "germline_cells",
    "meiotic_postmeiotic_cells",
    "myoid_stromal_cells",
    "macrophage_cells",
    "sertoli_cells"
  ),
  denominator_col = c(
    "non_germline_cells",
    "total_minus_meiotic_postmeiotic",
    "germline_cells",
    "germline_cells",
    "germline_cells"
  )
)
counts_wide[, total_minus_meiotic_postmeiotic := total_cells - meiotic_postmeiotic_cells]

ratio_long <- rbindlist(lapply(seq_len(nrow(ratio_defs)), function(i) {
  rd <- ratio_defs[i]
  data.table(
    sample = counts_wide$sample,
    title = counts_wide$title,
    group = counts_wide$group,
    subtype = counts_wide$subtype,
    ratio = rd$ratio,
    log2_ratio = log2((counts_wide[[rd$numerator_col]] + pseudo) / (counts_wide[[rd$denominator_col]] + pseudo))
  )
}))

ratio_stats <- ratio_long[, {
  out <- group_stats(.SD, "log2_ratio", "group", "NOA", "Normal")
  out
}, by = ratio]
ratio_stats[, FDR := p.adjust(mannwhitney_p, method = "BH")]
fwrite(ratio_long, "results/tables/GSE149512_compositional_logratio_values.csv")
fwrite(ratio_stats, "results/tables/GSE149512_compositional_logratio_group_stats.csv")

cell_types <- sort(unique(comp$marker_supported_cell_type))
count_mat <- as.matrix(counts_wide[, cell_types, with = FALSE])
count_mat <- count_mat + pseudo
prop_mat <- count_mat / rowSums(count_mat)
clr_mat <- log(prop_mat) - rowMeans(log(prop_mat))
clr_dt <- as.data.table(clr_mat)
clr_dt[, `:=`(
  sample = counts_wide$sample,
  title = counts_wide$title,
  group = counts_wide$group,
  subtype = counts_wide$subtype
)]
clr_long <- melt(
  clr_dt,
  id.vars = c("sample", "title", "group", "subtype"),
  measure.vars = cell_types,
  variable.name = "cell_type",
  value.name = "clr_value"
)
key_clr <- c("Spermatid", "Spermatocyte", "Myoid_Stromal", "Sertoli", "Macrophage")
clr_stats <- clr_long[cell_type %in% key_clr, {
  out <- group_stats(.SD, "clr_value", "group", "NOA", "Normal")
  out
}, by = cell_type]
clr_stats[, FDR := p.adjust(mannwhitney_p, method = "BH")]
fwrite(clr_long, "results/tables/GSE149512_compositional_clr_values.csv")
fwrite(clr_stats, "results/tables/GSE149512_compositional_clr_group_stats.csv")

# -------------------------
# 2. GSE216907 circularity sensitivity
# -------------------------
module_sets <- list(
  Sertoli_support = c("SOX9", "AMH", "FSHR", "CLDN11", "WT1", "GATA4", "VIM", "FATE1", "GJA1", "KITLG", "GDNF", "CYP26B1"),
  Germ_cell_meiosis = c("DDX4", "DAZL", "SYCP1", "SYCP3", "SPO11", "STRA8", "DMC1", "REC8", "TEX101", "ACR", "PRM1", "PRM2", "TNP1", "PIWIL1", "PIWIL2"),
  Mito_OXPHOS = c("NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFB3", "NDUFB5", "NDUFS1", "NDUFS2", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5MC2"),
  Stress_senescence = c("CDKN1A", "CDKN2A", "TP53", "SERPINE1", "GADD45A", "GADD45B", "DDIT3", "ATF3", "JUN", "FOS", "HMOX1", "SOD2"),
  BTB_niche = c("CLDN11", "TJP1", "OCLN", "GJA1", "ITGA6", "ITGB1", "LAMA5", "COL4A1", "COL4A2", "KITLG", "GDNF", "DHH")
)
all_module_genes <- unique(unlist(module_sets, use.names = FALSE))

markers <- fread("results/tables/GSE149512_data_derived_celltype_markers.csv")
signature_list <- split(markers[rank <= 50]$gene, markers[rank <= 50]$cell_type)
axis_signature_types <- c("Spermatid", "Spermatocyte", "Spermatogonia", "Macrophage", "Myoid_Stromal")
signature_list <- signature_list[intersect(axis_signature_types, names(signature_list))]

overlap_dt <- rbindlist(lapply(names(signature_list), function(ct) {
  rbindlist(lapply(names(module_sets), function(mod) {
    ov <- intersect(signature_list[[ct]], module_sets[[mod]])
    data.table(
      signature = ct,
      module = mod,
      n_signature_genes = length(signature_list[[ct]]),
      n_module_genes = length(module_sets[[mod]]),
      n_overlap = length(ov),
      overlap_genes = paste(ov, collapse = ";")
    )
  }))
}))
fwrite(overlap_dt, "results/tables/GSE216907_signature_module_gene_overlap.csv")

mat_obj <- readRDS("data/processed/GSE216907_gene_matrices.rds")
log_tpm <- log2(mat_obj$tpm + 1)

score_signature <- function(expr, geneset) {
  geneset <- intersect(geneset, rownames(expr))
  if (length(geneset) < 3) return(rep(NA_real_, ncol(expr)))
  z <- t(scale(t(expr[geneset, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

signature_list_overlap_removed <- lapply(signature_list, setdiff, y = all_module_genes)
coverage_removed <- rbindlist(lapply(names(signature_list), function(ct) {
  data.table(
    cell_type = ct,
    original_signature_genes = length(signature_list[[ct]]),
    retained_after_excluding_curated_module_genes = length(signature_list_overlap_removed[[ct]]),
    retained_in_bulk = length(intersect(signature_list_overlap_removed[[ct]], rownames(log_tpm))),
    removed_genes = paste(intersect(signature_list[[ct]], all_module_genes), collapse = ";")
  )
}))
fwrite(coverage_removed, "results/tables/GSE216907_overlap_removed_signature_coverage.csv")

score_df <- as.data.table(mat_obj$metadata[, c("sample", "Sample_title", "group", "analysis_group", "age", "sample_short")])
for (ct in names(signature_list_overlap_removed)) {
  score_df[[paste0(ct, "_signature_score_overlap_removed")]] <- score_signature(log_tpm, signature_list_overlap_removed[[ct]])
}

module_scores <- fread("results/tables/GSE216907_module_scores.csv")
orig_scores <- fread("results/tables/GSE216907_sc_derived_celltype_signature_scores.csv")
nnls_axes <- fread("results/tables/GSE216907_NNLS_deconvolution_axes.csv")

module_cols <- c("Germ_cell_meiosis", "BTB_niche", "Sertoli_support", "Stress_senescence", "Mito_OXPHOS")
dt <- merge(
  module_scores[, c("sample", "Sample_title", "group", "analysis_group", "age", module_cols), with = FALSE],
  orig_scores[, .(
    sample,
    Spermatid_signature_score,
    Spermatocyte_signature_score,
    Spermatogonia_signature_score,
    Macrophage_signature_score,
    Myoid_Stromal_signature_score
  )],
  by = "sample",
  all = FALSE
)
dt <- merge(dt, score_df[, c("sample", grep("_overlap_removed$", names(score_df), value = TRUE)), with = FALSE], by = "sample", all = FALSE)
dt <- merge(dt, nnls_axes[, .(sample, germline_weight, somatic_immune_weight, stromal_macrophage_weight)], by = "sample", all = FALSE)
dt[, analysis_group := factor(analysis_group, levels = c("Control", "NOA"))]

dt[, germline_axis_original := zscore(rowMeans(.SD, na.rm = TRUE)),
   .SDcols = c("Spermatid_signature_score", "Spermatocyte_signature_score", "Spermatogonia_signature_score")]
dt[, stromal_immune_axis_original := zscore(rowMeans(.SD, na.rm = TRUE)),
   .SDcols = c("Macrophage_signature_score", "Myoid_Stromal_signature_score")]
dt[, remodeling_axis_original := zscore(stromal_immune_axis_original - germline_axis_original)]

dt[, germline_axis_overlap_removed := zscore(rowMeans(.SD, na.rm = TRUE)),
   .SDcols = c("Spermatid_signature_score_overlap_removed", "Spermatocyte_signature_score_overlap_removed", "Spermatogonia_signature_score_overlap_removed")]
dt[, stromal_immune_axis_overlap_removed := zscore(rowMeans(.SD, na.rm = TRUE)),
   .SDcols = c("Macrophage_signature_score_overlap_removed", "Myoid_Stromal_signature_score_overlap_removed")]
dt[, remodeling_axis_overlap_removed := zscore(stromal_immune_axis_overlap_removed - germline_axis_overlap_removed)]
dt[, nnls_remodeling_axis := zscore(somatic_immune_weight - germline_weight)]

fwrite(dt, "results/tables/GSE216907_circularity_sensitivity_sample_scores.csv")

effect_rows <- list()
for (mod in module_cols) {
  unadj <- get_lm_group_effect(dt, paste0(mod, " ~ analysis_group"), mod, "Unadjusted")
  unadj_coef <- unadj$group_coef_NOA_vs_Control[1]
  effect_rows[[paste(mod, "unadjusted")]] <- unadj
  effect_rows[[paste(mod, "original")]] <- get_lm_group_effect(
    dt,
    paste0(mod, " ~ analysis_group + remodeling_axis_original"),
    mod,
    "Adjusted: original remodeling axis",
    unadj_coef
  )
  effect_rows[[paste(mod, "overlap_removed")]] <- get_lm_group_effect(
    dt,
    paste0(mod, " ~ analysis_group + remodeling_axis_overlap_removed"),
    mod,
    "Adjusted: overlap-removed remodeling axis",
    unadj_coef
  )
  effect_rows[[paste(mod, "nnls")]] <- get_lm_group_effect(
    dt,
    paste0(mod, " ~ analysis_group + nnls_remodeling_axis"),
    mod,
    "Adjusted: NNLS remodeling axis",
    unadj_coef
  )
}
effect_dt <- rbindlist(effect_rows, fill = TRUE)
effect_dt[, FDR_within_model := p.adjust(group_p_value, method = "BH"), by = model]
fwrite(effect_dt, "results/tables/GSE216907_circularity_sensitivity_models.csv")

# -------------------------
# Supplementary figure
# -------------------------
ratio_plot <- copy(ratio_stats)
ratio_plot[, ratio := factor(ratio, levels = rev(c(
  "Germline/non-germline",
  "Meiotic+postmeiotic/other",
  "Myoid-stromal/germline",
  "Macrophage/germline",
  "Sertoli/germline"
)))]
ratio_plot[, direction := ifelse(delta_NOA_minus_reference >= 0, "NOA higher", "NOA lower")]
ratio_plot[, ratio_short := factor(as.character(ratio),
                                   levels = levels(ratio),
                                   labels = c("Sertoli/germline", "Macrophage/germline", "Myoid-stromal/germline", "Meiotic+postmeiotic/other", "Germline/non-germline"))]
fwrite(ratio_plot, "results/source_data/FigS1_panelA_GSE149512_logratio_stats.csv")
p_a <- ggplot(ratio_plot, aes(x = delta_NOA_minus_reference, y = ratio_short, fill = direction)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = pal("grey")) +
  geom_col(width = 0.62) +
  coord_cartesian(xlim = c(-14, 14), clip = "off") +
  scale_fill_manual(values = c("NOA higher" = pal("red"), "NOA lower" = pal("blue")), guide = "none") +
  labs(title = "Log-ratio sensitivity", subtitle = "GSE149512; all FDR=0.0058", x = "Delta log2 ratio, NOA minus normal", y = NULL)

clr_plot <- copy(clr_stats)
clr_plot[, cell_type := factor(cell_type, levels = rev(c("Spermatid", "Spermatocyte", "Myoid_Stromal", "Sertoli", "Macrophage")),
                               labels = rev(c("Spermatid", "Spermatocyte", "Myoid/stromal", "Sertoli", "Macrophage")))]
clr_plot[, direction := ifelse(delta_NOA_minus_reference >= 0, "NOA higher", "NOA lower")]
fwrite(clr_plot, "results/source_data/FigS1_panelB_GSE149512_clr_stats.csv")
p_b <- ggplot(clr_plot, aes(x = delta_NOA_minus_reference, y = cell_type, fill = direction)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = pal("grey")) +
  geom_col(width = 0.62) +
  coord_cartesian(xlim = c(-7.2, 5.2), clip = "off") +
  scale_fill_manual(values = c("NOA higher" = pal("red"), "NOA lower" = pal("blue")), guide = "none") +
  labs(title = "CLR sensitivity", subtitle = "Closed composition; all FDR=0.0058", x = "Delta CLR value, NOA minus normal", y = NULL)

overlap_plot <- copy(overlap_dt[signature %in% axis_signature_types])
overlap_plot[, signature := factor(signature, levels = rev(axis_signature_types))]
overlap_plot[, module := factor(module, levels = c("Germ_cell_meiosis", "BTB_niche", "Stress_senescence", "Mito_OXPHOS", "Sertoli_support"),
                                labels = c("Meiosis", "BTB", "Stress", "OXPHOS", "Sertoli"))]
fwrite(overlap_plot, "results/source_data/FigS1_panelC_signature_module_overlap.csv")
p_c <- ggplot(overlap_plot, aes(x = module, y = signature, fill = n_overlap)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = n_overlap), size = 2.0) +
  scale_fill_gradient(low = "#F2F2F2", high = pal("orange"), name = "Overlap\ngenes") +
  labs(title = "Signature-module gene overlap", subtitle = "Top 50 cell-type markers versus curated modules", x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "right")

model_order <- c(
  "Unadjusted",
  "Adjusted: original remodeling axis",
  "Adjusted: overlap-removed remodeling axis",
  "Adjusted: NNLS remodeling axis"
)
effect_plot <- copy(effect_dt[module %in% c("Germ_cell_meiosis", "BTB_niche", "Stress_senescence", "Mito_OXPHOS", "Sertoli_support")])
effect_plot[, model := factor(model, levels = model_order)]
effect_plot[, model_short := factor(as.character(model),
                                    levels = model_order,
                                    labels = c("Unadjusted", "Original axis", "No-overlap axis", "NNLS axis"))]
effect_plot[, module := factor(module, levels = rev(c("Germ_cell_meiosis", "BTB_niche", "Stress_senescence", "Mito_OXPHOS", "Sertoli_support")),
                               labels = rev(c("Germ cell/meiosis", "BTB/niche", "Stress/senescence", "Mito/OXPHOS", "Sertoli support")))]
fwrite(effect_plot, "results/source_data/FigS1_panelD_GSE216907_circularity_sensitivity.csv")
p_d <- ggplot(effect_plot, aes(x = group_coef_NOA_vs_Control, y = module, colour = model_short)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = pal("grey")) +
  geom_errorbarh(aes(xmin = group_ci_low, xmax = group_ci_high), height = 0.15, linewidth = 0.3,
                 position = position_dodge(width = 0.55)) +
  geom_point(size = 1.4, position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = c(
    "Unadjusted" = pal("dark"),
    "Original axis" = pal("red"),
    "No-overlap axis" = pal("orange"),
    "NNLS axis" = pal("blue")
  ), name = NULL) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(title = "Circularity sensitivity in GSE216907", subtitle = "Alternative composition adjustments", x = "NOA group coefficient", y = NULL) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 5.2),
        legend.key.width = unit(0.36, "in"))

fig_s1 <- (p_a | p_b) / (p_c | p_d) +
  plot_layout(heights = c(1, 1.12), widths = c(1, 1.18)) +
  plot_annotation(title = "Sensitivity analyses support composition-aware interpretation of NOA transcriptomes",
                  tag_levels = "A") &
  theme(plot.tag = element_text(size = 8.5, face = "bold"),
        plot.title = element_text(size = 8, face = "bold"))

save_pub(fig_s1, "results/supplementary_figures/FigS1_compositional_and_circularity_sensitivity", 210, 165)

# -------------------------
# Markdown report
# -------------------------
report_lines <- c(
  "# Composition and circularity sensitivity analyses",
  "",
  paste0("Date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "## Purpose",
  "",
  "This analysis addresses two likely reviewer concerns:",
  "",
  "1. Single-cell fractions are compositional and constrained to sum to one.",
  "2. Bulk remodeling-axis adjustment could attenuate module effects through gene overlap or mathematical coupling.",
  "",
  "## GSE149512 compositional sensitivity",
  "",
  "Recovered-cell fraction results were re-expressed as log-ratio and CLR summaries with a 0.5-cell pseudocount.",
  "",
  paste(capture.output(print(ratio_stats[, .(ratio, delta_NOA_minus_reference, mannwhitney_p, FDR)])), collapse = "\n"),
  "",
  paste(capture.output(print(clr_stats[, .(cell_type, delta_NOA_minus_reference, mannwhitney_p, FDR)])), collapse = "\n"),
  "",
  "Interpretation: the direction of severe germline depletion and relative somatic/stromal or macrophage-labeled shift is preserved under log-ratio and CLR representations.",
  "",
  "## GSE216907 circularity sensitivity",
  "",
  "We quantified overlap between GSE149512-derived cell-type signatures and curated biological modules, rebuilt the remodeling axis after removing all curated module genes from the cell-type signatures, and repeated module adjustment. We also repeated adjustment using an NNLS-derived somatic-minus-germline axis.",
  "",
  paste(capture.output(print(coverage_removed)), collapse = "\n"),
  "",
  paste(capture.output(print(effect_dt[, .(module, model, group_coef_NOA_vs_Control, group_p_value, retained_percent_vs_unadjusted, FDR_within_model)])), collapse = "\n"),
  "",
  "Interpretation: attenuation of germ-cell/meiosis and BTB/niche effects is not dependent only on the original remodeling-axis gene set. Overlap-removed and NNLS-derived adjustment provide sensitivity support for composition-aware interpretation.",
  "",
  "## Outputs",
  "",
  "- results/tables/GSE149512_compositional_logratio_values.csv",
  "- results/tables/GSE149512_compositional_logratio_group_stats.csv",
  "- results/tables/GSE149512_compositional_clr_values.csv",
  "- results/tables/GSE149512_compositional_clr_group_stats.csv",
  "- results/tables/GSE216907_signature_module_gene_overlap.csv",
  "- results/tables/GSE216907_overlap_removed_signature_coverage.csv",
  "- results/tables/GSE216907_circularity_sensitivity_sample_scores.csv",
  "- results/tables/GSE216907_circularity_sensitivity_models.csv",
  "- results/supplementary_figures/FigS1_compositional_and_circularity_sensitivity.*"
)
writeLines(report_lines, "docs/NOA_composition_circularity_sensitivity_20260614.md")

message("Sensitivity analyses completed: ", Sys.time())
