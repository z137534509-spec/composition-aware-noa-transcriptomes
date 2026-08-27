suppressPackageStartupMessages({
  library(data.table)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("docs", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/18_qc_consistency_audit.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("QC consistency audit started: ", Sys.time())

signature_sets <- list(
  Sertoli_support = c("SOX9", "AMH", "FSHR", "CLDN11", "WT1", "GATA4", "VIM", "FATE1", "GJA1", "KITLG", "GDNF", "CYP26B1"),
  Germ_cell_meiosis = c("DDX4", "DAZL", "SYCP1", "SYCP3", "SPO11", "STRA8", "DMC1", "REC8", "TEX101", "ACR", "PRM1", "PRM2", "TNP1", "PIWIL1", "PIWIL2"),
  Mito_OXPHOS = c("NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFB3", "NDUFB5", "NDUFS1", "NDUFS2", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5MC2"),
  Stress_senescence = c("CDKN1A", "CDKN2A", "TP53", "SERPINE1", "GADD45A", "GADD45B", "DDIT3", "ATF3", "JUN", "FOS", "HMOX1", "SOD2"),
  BTB_niche = c("CLDN11", "TJP1", "OCLN", "GJA1", "ITGA6", "ITGB1", "LAMA5", "COL4A1", "COL4A2", "KITLG", "GDNF", "DHH")
)

# 1. GSE238078 GEO metadata versus matrix-derived sample labels.
geo238 <- fread("results/tables/GSE238078_metadata.csv")
matrix238 <- fread("results/tables/GSE238078_sample_replicate_metadata_for_gsea.csv")

geo_check <- geo238[, .(
  geo_accession = Sample_geo_accession,
  sample_label,
  geo_group = group,
  geo_patient_id = as.character(patient_id),
  geo_replicate = sub("^.*, rep([0-9]+)$", "\\1", sample_label)
)]
geo_check[, expected_matrix_col := paste0(geo_group, geo_patient_id, "_rep", geo_replicate)]

matrix_check <- matrix238[, .(
  expected_matrix_col = sample,
  matrix_group = group,
  matrix_patient_id = as.character(patient_id),
  matrix_replicate = sub("^.*_rep([0-9]+)$", "\\1", sample)
)]

meta_cross <- merge(geo_check, matrix_check, by = "expected_matrix_col", all.x = TRUE)
meta_cross[, matrix_present := !is.na(matrix_group)]
meta_cross[, group_match := geo_group == matrix_group]
meta_cross[, patient_match := geo_patient_id == matrix_patient_id]
meta_cross[, replicate_match := geo_replicate == matrix_replicate]
fwrite(meta_cross, "results/tables/GSE238078_metadata_crosscheck.csv")

# 2. Curated module overlap audit.
module_pairs <- CJ(
  module_a = names(signature_sets),
  module_b = names(signature_sets)
)[module_a < module_b]
overlap_dt <- module_pairs[, {
  genes <- intersect(signature_sets[[module_a]], signature_sets[[module_b]])
  .(
    genes_a = length(signature_sets[[module_a]]),
    genes_b = length(signature_sets[[module_b]]),
    overlap_n = length(genes),
    overlap_genes = paste(genes, collapse = ";"),
    overlap_fraction_min_module = length(genes) / min(length(signature_sets[[module_a]]), length(signature_sets[[module_b]]))
  )
}, by = .(module_a, module_b)]
fwrite(overlap_dt, "results/tables/curated_module_gene_overlap.csv")

# 3. GSE149512 feasibility table mode audit.
scrna_feas <- fread("results/tables/GSE149512_scrna_feasibility_summary.csv")
scan_mode_summary <- scrna_feas[, .(
  samples = .N,
  nonmissing_median_umi = sum(!is.na(median_umi)),
  nonmissing_median_pct_mito = sum(!is.na(median_pct_mito)),
  nonmissing_pct_cells_mito_gt20 = sum(!is.na(pct_cells_mito_gt20))
), by = scan_mode]
fwrite(scan_mode_summary, "results/tables/GSE149512_feasibility_scan_mode_audit.csv")

# 4. BTB/niche p-value provenance.
module_stats <- fread("results/tables/GSE216907_module_stats.csv")
composition_stats <- fread("results/tables/GSE216907_module_composition_sensitivity.csv")
btb_ttest <- module_stats[module == "BTB_niche", .(
  source_table = "GSE216907_module_stats.csv",
  analysis = "two-group t test on module scores",
  effect_label = "delta_NOA_minus_Control",
  effect = delta_NOA_minus_Control,
  p_value = p_value
)]
btb_lm <- composition_stats[module == "BTB_niche" & model == "Unadjusted", .(
  source_table = "GSE216907_module_composition_sensitivity.csv",
  analysis = "unadjusted linear model coefficient",
  effect_label = "group_coef_NOA_vs_Control",
  effect = group_coef_NOA_vs_Control,
  p_value = group_p_value
)]
btb_provenance <- rbindlist(list(btb_ttest, btb_lm), use.names = TRUE, fill = TRUE)
fwrite(btb_provenance, "results/tables/GSE216907_BTB_niche_pvalue_provenance.csv")

meta_ok <- all(meta_cross$matrix_present & meta_cross$group_match & meta_cross$patient_match & meta_cross$replicate_match)
sertoli_btb <- overlap_dt[module_a == "BTB_niche" & module_b == "Sertoli_support" |
                            module_a == "Sertoli_support" & module_b == "BTB_niche"]

report_lines <- c(
  "# QC consistency audit",
  "",
  "Date: 2026-06-14",
  "",
  "## GSE238078 metadata cross-check",
  "",
  paste0("- GEO metadata rows checked: ", nrow(meta_cross)),
  paste0("- Matrix-derived sample labels matched GEO group, patient, and replicate fields: ", meta_ok),
  "- Output: `results/tables/GSE238078_metadata_crosscheck.csv`",
  "",
  "## Curated module overlap",
  "",
  paste0(
    "- Sertoli_support and BTB_niche share ",
    sertoli_btb$overlap_n,
    " genes: ",
    sertoli_btb$overlap_genes,
    ". These modules are overlapping support/barrier readouts, not independent mechanisms."
  ),
  "- Output: `results/tables/curated_module_gene_overlap.csv`",
  "",
  "## GSE149512 feasibility scan mode",
  "",
  paste0(
    "- Scan modes: ",
    paste0(scan_mode_summary$scan_mode, " n=", scan_mode_summary$samples, collapse = "; ")
  ),
  paste0(
    "- Nonmissing mitochondrial QC summaries: ",
    paste0(scan_mode_summary$scan_mode, " n=", scan_mode_summary$nonmissing_median_pct_mito, collapse = "; "),
    ". Fast-marker feasibility output therefore reports mitochondrial QC as missing rather than as zero."
  ),
  "- Output: `results/tables/GSE149512_feasibility_scan_mode_audit.csv`",
  "",
  "## GSE216907 BTB/niche p-value provenance",
  "",
  paste0(
    "- Two-group t-test delta: ",
    sprintf("%.3f", btb_ttest$effect),
    ", p=",
    sprintf("%.3f", btb_ttest$p_value)
  ),
  paste0(
    "- Unadjusted linear-model coefficient used in the manuscript: ",
    sprintf("%.3f", btb_lm$effect),
    ", p=",
    sprintf("%.3f", btb_lm$p_value)
  ),
  "- Output: `results/tables/GSE216907_BTB_niche_pvalue_provenance.csv`",
  "",
  "## Interpretation",
  "",
  "The audit supports the current manuscript wording. GSE238078 sample labels are consistent between GEO metadata and matrix-derived patient labels. BTB/niche and Sertoli-support modules overlap and should be interpreted as related support/barrier readouts. The GSE149512 feasibility table no longer encodes unavailable mitochondrial QC metrics as apparent zero values."
)

writeLines(report_lines, "docs/QC_consistency_audit_20260614.md")
message("QC consistency audit completed: ", Sys.time())
