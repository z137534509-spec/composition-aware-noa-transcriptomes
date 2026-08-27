suppressPackageStartupMessages(library(data.table))

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
log_file <- file("logs/27_revision_sensitivity_statistics.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({ sink(type = "message"); sink(type = "output"); close(log_file) }, add = TRUE)
set.seed(20260827)

hedges_g <- function(x1, x0) {
  n1 <- length(x1); n0 <- length(x0)
  sp <- sqrt(((n1 - 1) * var(x1) + (n0 - 1) * var(x0)) / (n1 + n0 - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (1 - 3 / (4 * (n1 + n0) - 9)) * (mean(x1) - mean(x0)) / sp
}

exact_permutation_p <- function(x, group) {
  group <- as.character(group)
  n1 <- sum(group == unique(group)[1])
  observed <- abs(mean(x[group == unique(group)[1]]) - mean(x[group != unique(group)[1]]))
  comb <- combn(seq_along(x), n1)
  values <- apply(comb, 2, function(idx) abs(mean(x[idx]) - mean(x[-idx])))
  mean(values >= observed)
}

# R1-1: quantify the within-cohort collinearity that makes the original attenuation estimates descriptive.
circ_file <- "processed_results/GSE216907_circularity_sensitivity_sample_scores.csv"
circ <- fread(circ_file)
circ[, noa_binary := as.numeric(analysis_group == "NOA")]
axis_col <- "remodeling_axis_original"
fit_group_on_axis <- lm(noa_binary ~ get(axis_col), data = circ)
r2_group_on_axis <- summary(fit_group_on_axis)$r.squared
design <- model.matrix(as.formula(paste0("~ analysis_group + ", axis_col)), data = circ)
group_axis_cor <- cor.test(circ$noa_binary, circ[[axis_col]], method = "pearson")
group_axis_spearman <- cor.test(circ$noa_binary, circ[[axis_col]], method = "spearman", exact = FALSE)

collinearity_summary <- data.table(
  n_total = nrow(circ),
  n_NOA = sum(circ$analysis_group == "NOA"),
  n_mixed_controls = sum(circ$analysis_group == "Control"),
  remodeling_axis_pearson_r_with_NOA_label = unname(group_axis_cor$estimate),
  remodeling_axis_pearson_p = group_axis_cor$p.value,
  remodeling_axis_spearman_rho_with_NOA_label = unname(group_axis_spearman$estimate),
  remodeling_axis_spearman_p = group_axis_spearman$p.value,
  r2_NOA_label_predicted_by_remodeling_axis = r2_group_on_axis,
  VIF_for_NOA_label_in_two_predictor_model = 1 / (1 - r2_group_on_axis),
  condition_number_group_plus_axis = kappa(scale(design[, -1, drop = FALSE]), exact = TRUE)
)
axis_distribution <- circ[, .(
  n = .N,
  mean = mean(get(axis_col)),
  sd = sd(get(axis_col)),
  minimum = min(get(axis_col)),
  maximum = max(get(axis_col)),
  median = median(get(axis_col))
), by = analysis_group]
fwrite(collinearity_summary, "results/tables/GSE216907_remodeling_axis_collinearity_diagnostics.csv")
fwrite(axis_distribution, "results/tables/GSE216907_remodeling_axis_group_distribution.csv")

# R1 minor / R2: aggregate technical replicates before all spermatocyte-focused comparisons.
module_file <- "processed_results/GSE238078_module_scores.csv"
module_dt <- fread(module_file)
module_cols <- c("Germ_cell_meiosis", "Stress_senescence", "Mito_OXPHOS", "BTB_niche", "Sertoli_support")
patient_dt <- module_dt[, lapply(.SD, mean, na.rm = TRUE), by = .(group, patient_id), .SDcols = module_cols]
fwrite(patient_dt, "results/tables/GSE238078_patient_aggregated_module_scores_R1.csv")

contrasts <- list(c("SP_NOA", "OA"), c("rST_NOA", "OA"))
stats <- rbindlist(lapply(contrasts, function(contrast) {
  g1 <- contrast[1]; g0 <- contrast[2]
  rbindlist(lapply(module_cols, function(module) {
    x1 <- patient_dt[group == g1, get(module)]
    x0 <- patient_dt[group == g0, get(module)]
    tmp <- data.table(value = c(x1, x0), group = c(rep(g1, length(x1)), rep(g0, length(x0))))
    data.table(
      contrast = paste0(g1, " vs ", g0),
      module = module,
      n_group1 = length(x1),
      n_group0 = length(x0),
      mean_group1 = mean(x1),
      mean_group0 = mean(x0),
      delta_group1_minus_group0 = mean(x1) - mean(x0),
      hedges_g_group1_minus_group0 = hedges_g(x1, x0),
      exact_permutation_p = exact_permutation_p(tmp$value, tmp$group)
    )
  }))
}))
stats[, FDR_within_contrast := p.adjust(exact_permutation_p, method = "BH"), by = contrast]
fwrite(stats, "results/tables/GSE238078_patient_level_module_statistics_R1.csv")

message("Revision sensitivity statistics completed: ", Sys.time())
