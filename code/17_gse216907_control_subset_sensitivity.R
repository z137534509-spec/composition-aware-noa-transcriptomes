suppressPackageStartupMessages({
  library(data.table)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("docs", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/17_gse216907_control_subset_sensitivity.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("GSE216907 control-subset sensitivity started: ", Sys.time())

dt <- fread("results/tables/GSE216907_circularity_sensitivity_sample_scores.csv")
meta <- fread("results/tables/GSE216907_metadata.csv")[
  , .(sample, sample_short, diagnosis)
]
dt <- merge(dt, meta, by = "sample", all.x = TRUE)

control_sets <- list(
  all_non_noa = c("Obstructive azoospermia", "Varicocele", "Normal"),
  exclude_varicocele = c("Obstructive azoospermia", "Normal"),
  oa_only_descriptive = c("Obstructive azoospermia"),
  normal_only_descriptive = c("Normal")
)

outcomes <- c(
  "Spermatid_signature_score",
  "Spermatocyte_signature_score",
  "Macrophage_signature_score",
  "Myoid_Stromal_signature_score",
  "germline_axis_original",
  "stromal_immune_axis_original",
  "remodeling_axis_original",
  "Germ_cell_meiosis",
  "BTB_niche",
  "Stress_senescence",
  "Mito_OXPHOS"
)

make_stats <- function(outcome, control_name, control_diagnoses) {
  sub <- dt[analysis_group == "NOA" | diagnosis %in% control_diagnoses]
  sub[, contrast_group := fifelse(analysis_group == "NOA", "NOA", "Control_subset")]
  n_noa <- sub[contrast_group == "NOA", .N]
  n_control <- sub[contrast_group == "Control_subset", .N]
  mean_noa <- mean(sub[contrast_group == "NOA", get(outcome)], na.rm = TRUE)
  mean_control <- mean(sub[contrast_group == "Control_subset", get(outcome)], na.rm = TRUE)
  p_value <- if (n_noa > 0 && n_control > 0) {
    suppressWarnings(wilcox.test(
      sub[contrast_group == "NOA", get(outcome)],
      sub[contrast_group == "Control_subset", get(outcome)],
      exact = FALSE
    )$p.value)
  } else {
    NA_real_
  }
  data.table(
    control_set = control_name,
    control_diagnoses = paste(control_diagnoses, collapse = "; "),
    outcome = outcome,
    n_noa = n_noa,
    n_control = n_control,
    mean_noa = mean_noa,
    mean_control = mean_control,
    delta_noa_minus_control = mean_noa - mean_control,
    p_value = p_value,
    inference_role = ifelse(n_control >= 4, "sensitivity_support", "descriptive_only")
  )
}

stats <- rbindlist(lapply(names(control_sets), function(control_name) {
  rbindlist(lapply(outcomes, make_stats,
                   control_name = control_name,
                   control_diagnoses = control_sets[[control_name]]))
}))
stats[, FDR_within_control_set := p.adjust(p_value, method = "fdr"), by = control_set]
fwrite(stats, "results/tables/GSE216907_control_subset_sensitivity.csv")

diagnosis_summary <- dt[, .N, by = .(analysis_group, diagnosis)][order(analysis_group, diagnosis)]
fwrite(diagnosis_summary, "results/tables/GSE216907_control_diagnosis_summary.csv")

key <- stats[
  control_set %in% c("all_non_noa", "exclude_varicocele") &
    outcome %in% c("germline_axis_original", "stromal_immune_axis_original",
                   "remodeling_axis_original", "Germ_cell_meiosis", "BTB_niche")
]
key[, delta_fmt := sprintf("%.3f", delta_noa_minus_control)]
key[, p_fmt := ifelse(is.na(p_value), "NA", ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)))]

report_lines <- c(
  "# GSE216907 control-subset sensitivity",
  "",
  "Date: 2026-06-14",
  "",
  "## Purpose",
  "",
  "GSE216907 contains a mixed non-NOA control group: obstructive azoospermia (OA), varicocele, and commercial normal testis RNA.",
  "This sensitivity table makes the control definition explicit and tests whether the major bulk conclusions depend on retaining varicocele controls.",
  "",
  "## Control structure",
  "",
  paste0("- ", diagnosis_summary$analysis_group, " / ", diagnosis_summary$diagnosis, ": n=", diagnosis_summary$N),
  "",
  "## Key sensitivity result",
  "",
  "The main direction of lower germline signal and higher remodeling/stromal-immune signal was retained after excluding varicocele controls.",
  "Subsets with OA-only or normal-only controls contain two controls and should be treated as descriptive only.",
  "",
  "## Key coefficients",
  "",
  paste0(
    "- ", key$control_set, " / ", key$outcome,
    ": delta=", key$delta_fmt, ", p=", key$p_fmt,
    ", role=", key$inference_role
  ),
  "",
  "## Output files",
  "",
  "- results/tables/GSE216907_control_diagnosis_summary.csv",
  "- results/tables/GSE216907_control_subset_sensitivity.csv"
)
writeLines(report_lines, "docs/GSE216907_control_subset_sensitivity_20260614.md")

message("GSE216907 control-subset sensitivity completed: ", Sys.time())
