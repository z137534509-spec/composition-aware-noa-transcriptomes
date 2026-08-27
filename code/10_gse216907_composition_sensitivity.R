suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/10_gse216907_composition_sensitivity.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Composition sensitivity started: ", Sys.time())

zscore <- function(x) as.numeric(scale(x))

get_group_effect <- function(fit, model_name, module_name, unadjusted_coef = NA_real_) {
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

module_scores <- fread("results/tables/GSE216907_module_scores.csv")
signature_scores <- fread("results/tables/GSE216907_sc_derived_celltype_signature_scores.csv")

meta_cols <- c("sample", "Sample_title", "group", "analysis_group", "age", "sample_short")
signature_cols <- grep("_signature_score$", colnames(signature_scores), value = TRUE)
module_cols <- c("Germ_cell_meiosis", "BTB_niche", "Sertoli_support", "Stress_senescence", "Mito_OXPHOS")

module_meta_cols <- intersect(c("sample", "Sample_title", "group", "analysis_group", "age"), colnames(module_scores))
signature_meta_cols <- intersect(c("sample", "sample_short"), colnames(signature_scores))
dt <- merge(
  module_scores[, c(module_meta_cols, module_cols), with = FALSE],
  signature_scores[, c(signature_meta_cols, signature_cols), with = FALSE],
  by = "sample",
  all = FALSE
)
if (!"sample_short" %in% colnames(dt)) {
  dt[, sample_short := sample]
}
dt[, analysis_group := factor(analysis_group, levels = c("Control", "NOA"))]

germ_cols <- c("Spermatid_signature_score", "Spermatocyte_signature_score", "Spermatogonia_signature_score")
stromal_immune_cols <- c("Macrophage_signature_score", "Myoid_Stromal_signature_score")
support_cols <- c("Sertoli_signature_score", "Endothelial_signature_score")

required_cols <- c(germ_cols, stromal_immune_cols, support_cols, module_cols)
missing_cols <- setdiff(required_cols, colnames(dt))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

dt[, germline_axis := zscore(rowMeans(.SD, na.rm = TRUE)), .SDcols = germ_cols]
dt[, stromal_immune_axis := zscore(rowMeans(.SD, na.rm = TRUE)), .SDcols = stromal_immune_cols]
dt[, support_axis := zscore(rowMeans(.SD, na.rm = TRUE)), .SDcols = support_cols]
dt[, remodeling_axis := zscore(stromal_immune_axis - germline_axis)]

axis_cols <- c("germline_axis", "stromal_immune_axis", "support_axis", "remodeling_axis")
axis_group_stats <- rbindlist(lapply(axis_cols, function(ax) {
  vals <- dt[[ax]]
  g <- dt$analysis_group
  tt <- t.test(vals ~ g)
  data.table(
    axis = ax,
    mean_NOA = mean(vals[g == "NOA"], na.rm = TRUE),
    mean_Control = mean(vals[g == "Control"], na.rm = TRUE),
    delta_NOA_minus_Control = mean(vals[g == "NOA"], na.rm = TRUE) - mean(vals[g == "Control"], na.rm = TRUE),
    p_value = tt$p.value
  )
}))
axis_group_stats[, FDR := p.adjust(p_value, method = "BH")]
fwrite(axis_group_stats, "results/tables/GSE216907_composition_axis_group_stats.csv")

cor_rows <- list()
for (ax in axis_cols) {
  for (mod in module_cols) {
    cc <- cor.test(dt[[ax]], dt[[mod]], method = "spearman", exact = FALSE)
    cor_rows[[paste(ax, mod, sep = "__")]] <- data.table(
      axis = ax,
      module = mod,
      spearman_rho = unname(cc$estimate),
      p_value = cc$p.value
    )
  }
}
axis_module_cor <- rbindlist(cor_rows)
axis_module_cor[, FDR := p.adjust(p_value, method = "BH")]
fwrite(axis_module_cor, "results/tables/GSE216907_composition_axis_module_correlations.csv")

effect_rows <- list()
for (mod in module_cols) {
  formulae <- list(
    Unadjusted = as.formula(paste(mod, "~ analysis_group")),
    Adjust_germline_axis = as.formula(paste(mod, "~ analysis_group + germline_axis")),
    Adjust_stromal_immune_axis = as.formula(paste(mod, "~ analysis_group + stromal_immune_axis")),
    Adjust_remodeling_axis = as.formula(paste(mod, "~ analysis_group + remodeling_axis")),
    Adjust_germline_and_stromal_immune = as.formula(paste(mod, "~ analysis_group + germline_axis + stromal_immune_axis")),
    Adjust_three_axes = as.formula(paste(mod, "~ analysis_group + germline_axis + stromal_immune_axis + support_axis"))
  )
  unfit <- lm(formulae$Unadjusted, data = dt)
  uncoef <- coef(unfit)[["analysis_groupNOA"]]
  for (nm in names(formulae)) {
    fit <- lm(formulae[[nm]], data = dt)
    effect_rows[[paste(mod, nm, sep = "__")]] <- get_group_effect(fit, nm, mod, uncoef)
  }
}
effect_dt <- rbindlist(effect_rows, fill = TRUE)
effect_dt[, group_FDR_within_model := p.adjust(group_p_value, method = "BH"), by = model]
fwrite(effect_dt, "results/tables/GSE216907_module_composition_sensitivity.csv")

residual_rows <- list()
residual_stats <- list()
for (mod in module_cols) {
  fit <- lm(as.formula(paste(mod, "~ remodeling_axis")), data = dt)
  resid_col <- paste0(mod, "_residual_after_remodeling_axis")
  tmp <- dt[, .(sample, Sample_title, sample_short, group, analysis_group)]
  tmp[, module := mod]
  tmp[, observed_score := dt[[mod]]]
  tmp[, residual_after_remodeling_axis := residuals(fit)]
  residual_rows[[mod]] <- tmp

  vals <- tmp$residual_after_remodeling_axis
  g <- tmp$analysis_group
  tt <- t.test(vals ~ g)
  residual_stats[[mod]] <- data.table(
    module = mod,
    model = "Residual_after_remodeling_axis",
    mean_residual_NOA = mean(vals[g == "NOA"], na.rm = TRUE),
    mean_residual_Control = mean(vals[g == "Control"], na.rm = TRUE),
    delta_residual_NOA_minus_Control = mean(vals[g == "NOA"], na.rm = TRUE) - mean(vals[g == "Control"], na.rm = TRUE),
    p_value = tt$p.value
  )
}
residual_dt <- rbindlist(residual_rows)
residual_stats_dt <- rbindlist(residual_stats)
residual_stats_dt[, FDR := p.adjust(p_value, method = "BH")]
fwrite(residual_dt, "results/tables/GSE216907_module_residual_scores_after_remodeling_axis.csv")
fwrite(residual_stats_dt, "results/tables/GSE216907_module_residual_group_stats_after_remodeling_axis.csv")

axis_plot_dt <- melt(
  dt[, c("sample", "sample_short", "analysis_group", axis_cols), with = FALSE],
  id.vars = c("sample", "sample_short", "analysis_group"),
  measure.vars = axis_cols,
  variable.name = "axis",
  value.name = "score"
)
axis_plot_dt[, axis := factor(axis, levels = axis_cols)]

pdf("results/figures/GSE216907_composition_axes_by_group.pdf", width = 10, height = 5)
print(ggplot(axis_plot_dt, aes(x = analysis_group, y = score, color = analysis_group)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.12, width = 0.55) +
        geom_jitter(width = 0.08, size = 2.8) +
        facet_wrap(~ axis, scales = "free_y", nrow = 1) +
        theme_bw(base_size = 10) +
        theme(legend.position = "none") +
        labs(x = NULL, y = "Z-scored composition proxy", title = "GSE216907 composition proxies from GSE149512-derived signatures"))
dev.off()

effect_plot_dt <- copy(effect_dt)
effect_plot_dt <- effect_plot_dt[model %in% c("Unadjusted", "Adjust_remodeling_axis", "Adjust_germline_and_stromal_immune")]
effect_plot_dt[, model := factor(model, levels = c("Unadjusted", "Adjust_remodeling_axis", "Adjust_germline_and_stromal_immune"))]
effect_plot_dt[, module := factor(module, levels = module_cols)]

pdf("results/figures/GSE216907_module_effects_before_after_composition_adjustment.pdf", width = 10, height = 6)
print(ggplot(effect_plot_dt, aes(x = group_coef_NOA_vs_Control, y = module, color = model)) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
        geom_errorbar(aes(xmin = group_ci_low, xmax = group_ci_high), width = 0.18,
                      orientation = "y", position = position_dodge(width = 0.55)) +
        geom_point(size = 2.6, position = position_dodge(width = 0.55)) +
        theme_bw(base_size = 10) +
        labs(x = "NOA vs Control coefficient", y = NULL, color = NULL,
             title = "Bulk module group effects before and after composition adjustment"))
dev.off()

scatter_dt <- melt(
  dt[, c("sample", "sample_short", "analysis_group", "remodeling_axis", module_cols), with = FALSE],
  id.vars = c("sample", "sample_short", "analysis_group", "remodeling_axis"),
  measure.vars = module_cols,
  variable.name = "module",
  value.name = "module_score"
)
scatter_dt[, module := factor(module, levels = module_cols)]

pdf("results/figures/GSE216907_modules_vs_remodeling_axis.pdf", width = 11, height = 7)
print(ggplot(scatter_dt, aes(x = remodeling_axis, y = module_score, color = analysis_group)) +
        geom_point(size = 2.7) +
        geom_smooth(method = "lm", se = FALSE, color = "grey40", linewidth = 0.4) +
        geom_text(aes(label = sample_short), vjust = -0.8, size = 2.5, show.legend = FALSE) +
        facet_wrap(~ module, scales = "free_y", nrow = 2) +
        theme_bw(base_size = 10) +
        labs(x = "Remodeling axis (stromal/immune high, germline low)", y = "Module score",
             title = "Bulk module scores track the inferred tissue-remodeling axis"))
dev.off()

message("Composition sensitivity completed: ", Sys.time())
