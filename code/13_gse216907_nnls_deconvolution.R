suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(nnls)
  library(ggplot2)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("docs", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/13_gse216907_nnls_deconvolution.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("NNLS deconvolution started: ", Sys.time())

min_cells_for_reference <- 50L
excluded_cell_types <- c("Leydig")

bulk_obj <- readRDS("data/processed/GSE216907_gene_matrices.rds")
bulk_tpm <- bulk_obj$tpm
bulk_meta <- as.data.table(bulk_obj$metadata)
bulk_meta <- bulk_meta[match(colnames(bulk_tpm), sample)]

pb_counts <- fread("data/processed/GSE149512_pseudobulk/pseudobulk_counts_all_celltypes.csv.gz")
pb_counts <- pb_counts[, lapply(.SD, sum, na.rm = TRUE), by = gene]
pb_genes <- pb_counts$gene
pb_mat <- as.matrix(pb_counts[, -1])
rownames(pb_mat) <- pb_genes
storage.mode(pb_mat) <- "numeric"

pb_meta <- fread("data/processed/GSE149512_pseudobulk/pseudobulk_metadata.csv")
use_meta <- pb_meta[n_cells >= min_cells_for_reference & !(cell_type %in% excluded_cell_types)]
use_meta <- use_meta[pseudo_id %in% colnames(pb_mat)]
cell_types <- sort(unique(use_meta$cell_type))
message("Reference cell types: ", paste(cell_types, collapse = ", "))

pb_mat <- pb_mat[, use_meta$pseudo_id, drop = FALSE]
pb_logcpm <- cpm(pb_mat, log = TRUE, prior.count = 1)

reference <- sapply(cell_types, function(ct) {
  cols <- use_meta[cell_type == ct, pseudo_id]
  rowMeans(pb_logcpm[, cols, drop = FALSE], na.rm = TRUE)
})
reference <- as.matrix(reference)

markers <- fread("results/tables/GSE149512_data_derived_celltype_markers.csv")
markers <- markers[cell_type %in% cell_types]
marker_genes <- unique(markers$gene)
genes_use <- Reduce(intersect, list(marker_genes, rownames(reference), rownames(bulk_tpm)))

coverage <- markers[gene %in% genes_use, .(
  n_marker_genes_available = uniqueN(gene),
  marker_genes = paste(head(unique(gene), 100), collapse = ";")
), by = cell_type]
all_coverage <- data.table(cell_type = cell_types)
coverage <- merge(all_coverage, coverage, by = "cell_type", all.x = TRUE)
coverage[is.na(n_marker_genes_available), n_marker_genes_available := 0L]
ref_support <- use_meta[, .(n_reference_pseudobulk = .N), by = cell_type]
coverage <- merge(coverage, ref_support, by = "cell_type", all.x = TRUE)
coverage[, min_cells_threshold := min_cells_for_reference]
coverage[, excluded_from_main_reference := FALSE]
leydig_note <- pb_meta[cell_type %in% excluded_cell_types, .(
  n_marker_genes_available = NA_integer_,
  marker_genes = "Excluded: sparse pseudobulk support in GSE149512",
  n_reference_pseudobulk = sum(n_cells >= min_cells_for_reference),
  min_cells_threshold = min_cells_for_reference,
  excluded_from_main_reference = TRUE
), by = cell_type]
coverage <- rbindlist(list(coverage, leydig_note), fill = TRUE)
fwrite(coverage, "results/tables/GSE216907_NNLS_deconvolution_marker_coverage.csv")

message("Marker genes used for NNLS: ", length(genes_use))
if (length(genes_use) < 40) {
  stop("Too few overlapping marker genes for stable exploratory NNLS deconvolution.")
}

ref_use <- reference[genes_use, cell_types, drop = FALSE]
bulk_log <- log2(bulk_tpm[genes_use, colnames(bulk_tpm), drop = FALSE] + 1)

# Scale each marker by its maximum reference expression so highly expressed genes do not dominate.
gene_scale <- apply(ref_use, 1, max, na.rm = TRUE)
keep_genes <- is.finite(gene_scale) & gene_scale > 0
ref_scaled <- ref_use[keep_genes, , drop = FALSE] / gene_scale[keep_genes]
bulk_scaled <- sweep(bulk_log[keep_genes, , drop = FALSE], 1, gene_scale[keep_genes], "/")

fit_one <- function(y) {
  fit <- nnls(ref_scaled, y)
  coef_raw <- coef(fit)
  names(coef_raw) <- colnames(ref_scaled)
  coef_sum <- sum(coef_raw)
  weights <- if (coef_sum > 0) coef_raw / coef_sum else rep(NA_real_, length(coef_raw))
  data.table(
    cell_type = names(weights),
    nnls_weight = as.numeric(weights),
    nnls_coef_raw = as.numeric(coef_raw),
    residual_norm = sqrt(sum(residuals(fit)^2))
  )
}

dec_list <- lapply(colnames(bulk_scaled), function(s) {
  out <- fit_one(bulk_scaled[, s])
  out[, sample := s]
  out
})
dec <- rbindlist(dec_list)
dec <- merge(dec, bulk_meta[, .(sample, sample_short, group, analysis_group, diagnosis, age)], by = "sample", all.x = TRUE)
setcolorder(dec, c("sample", "sample_short", "group", "analysis_group", "cell_type", "nnls_weight", "nnls_coef_raw", "residual_norm"))
fwrite(dec, "results/tables/GSE216907_NNLS_deconvolution_weights.csv")

axis_dt <- dcast(dec, sample + sample_short + group + analysis_group + diagnosis + age ~ cell_type, value.var = "nnls_weight")
germ_cols <- intersect(c("Spermatogonia", "Spermatocyte", "Spermatid"), names(axis_dt))
somatic_cols <- intersect(c("Endothelial", "Macrophage", "Myoid_Stromal", "Sertoli", "T_NK"), names(axis_dt))
axis_dt[, germline_weight := rowSums(.SD, na.rm = TRUE), .SDcols = germ_cols]
axis_dt[, somatic_immune_weight := rowSums(.SD, na.rm = TRUE), .SDcols = somatic_cols]
axis_dt[, stromal_macrophage_weight := rowSums(.SD, na.rm = TRUE), .SDcols = intersect(c("Myoid_Stromal", "Macrophage"), names(axis_dt))]
fwrite(axis_dt, "results/tables/GSE216907_NNLS_deconvolution_axes.csv")

weight_stats <- dec[, {
  vals <- nnls_weight
  g <- analysis_group
  wt <- try(wilcox.test(vals ~ g, exact = FALSE), silent = TRUE)
  data.table(
    mean_NOA = mean(vals[g == "NOA"], na.rm = TRUE),
    mean_Control = mean(vals[g == "Control"], na.rm = TRUE),
    delta_NOA_minus_Control = mean(vals[g == "NOA"], na.rm = TRUE) - mean(vals[g == "Control"], na.rm = TRUE),
    p_value = if (inherits(wt, "try-error")) NA_real_ else wt$p.value
  )
}, by = cell_type]
weight_stats[, FDR := p.adjust(p_value, method = "BH")]
weight_stats[, abs_delta := abs(delta_NOA_minus_Control)]
setorder(weight_stats, FDR, -abs_delta)
weight_stats[, abs_delta := NULL]
fwrite(weight_stats, "results/tables/GSE216907_NNLS_deconvolution_celltype_group_stats.csv")

axis_long <- melt(axis_dt,
                  id.vars = c("sample", "sample_short", "group", "analysis_group", "diagnosis", "age"),
                  measure.vars = c("germline_weight", "somatic_immune_weight", "stromal_macrophage_weight"),
                  variable.name = "axis", value.name = "nnls_weight")
axis_stats <- axis_long[, {
  vals <- nnls_weight
  g <- analysis_group
  wt <- try(wilcox.test(vals ~ g, exact = FALSE), silent = TRUE)
  data.table(
    mean_NOA = mean(vals[g == "NOA"], na.rm = TRUE),
    mean_Control = mean(vals[g == "Control"], na.rm = TRUE),
    delta_NOA_minus_Control = mean(vals[g == "NOA"], na.rm = TRUE) - mean(vals[g == "Control"], na.rm = TRUE),
    p_value = if (inherits(wt, "try-error")) NA_real_ else wt$p.value
  )
}, by = axis]
axis_stats[, FDR := p.adjust(p_value, method = "BH")]
axis_stats[, abs_delta := abs(delta_NOA_minus_Control)]
setorder(axis_stats, FDR, -abs_delta)
axis_stats[, abs_delta := NULL]
fwrite(axis_stats, "results/tables/GSE216907_NNLS_deconvolution_axis_group_stats.csv")

if (file.exists("results/tables/GSE216907_sc_derived_celltype_signature_scores.csv")) {
  sig <- fread("results/tables/GSE216907_sc_derived_celltype_signature_scores.csv")
  sig_score_cols <- grep("_signature_score$", names(sig), value = TRUE)
  sig_long <- melt(sig,
                   id.vars = intersect(c("sample", "sample_short", "group", "analysis_group"), names(sig)),
                   measure.vars = sig_score_cols,
                   variable.name = "cell_type", value.name = "signature_score")
  sig_long[, cell_type := sub("_signature$", "", cell_type)]
  sig_long[, cell_type := sub("_signature_score$", "", cell_type)]
  cor_dt <- merge(dec[, .(sample, cell_type, nnls_weight)], sig_long[, .(sample, cell_type, signature_score)],
                  by = c("sample", "cell_type"))
  cor_stats <- cor_dt[, {
    ok <- is.finite(nnls_weight) & is.finite(signature_score)
    ct <- if (sum(ok) >= 4) suppressWarnings(cor.test(nnls_weight[ok], signature_score[ok], method = "spearman", exact = FALSE)) else NULL
    data.table(
      n = sum(ok),
      spearman_rho = if (is.null(ct)) NA_real_ else unname(ct$estimate),
      p_value = if (is.null(ct)) NA_real_ else ct$p.value
    )
  }, by = cell_type]
  cor_stats[, FDR := p.adjust(p_value, method = "BH")]
  fwrite(cor_stats, "results/tables/GSE216907_NNLS_vs_signature_score_correlations.csv")
}

plot_dec <- copy(dec)
plot_dec[, sample_short := factor(sample_short, levels = unique(axis_dt[order(analysis_group, group), sample_short]))]
pdf("results/figures/GSE216907_NNLS_deconvolution_stacked_weights.pdf", width = 8.5, height = 4.8)
print(
  ggplot(plot_dec, aes(x = sample_short, y = nnls_weight, fill = cell_type)) +
    geom_col(width = 0.85) +
    facet_grid(. ~ analysis_group, scales = "free_x", space = "free_x") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") +
    labs(x = NULL, y = "NNLS normalized weight", fill = "Reference", title = "Exploratory GSE216907 NNLS deconvolution using GSE149512 pseudobulk reference")
)
dev.off()

key_plot <- rbind(
  dec[cell_type %in% c("Spermatid", "Spermatocyte", "Spermatogonia", "Myoid_Stromal", "Macrophage", "Sertoli")],
  axis_long[, .(sample, sample_short, group, analysis_group, cell_type = axis, nnls_weight, nnls_coef_raw = NA_real_, residual_norm = NA_real_, diagnosis, age)]
)
key_plot[, cell_type := factor(cell_type, levels = c("Spermatid", "Spermatocyte", "Spermatogonia", "Myoid_Stromal", "Macrophage", "Sertoli", "germline_weight", "somatic_immune_weight", "stromal_macrophage_weight"))]
pdf("results/figures/GSE216907_NNLS_deconvolution_key_weights.pdf", width = 8.5, height = 6)
print(
  ggplot(key_plot, aes(x = analysis_group, y = nnls_weight, color = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.12) +
    geom_jitter(width = 0.12, size = 2.3) +
    facet_wrap(~ cell_type, scales = "free_y", ncol = 3) +
    theme_bw(base_size = 10) +
    labs(x = NULL, y = "NNLS normalized weight", color = "Group", title = "Exploratory NNLS weights by group")
)
dev.off()

message("NNLS deconvolution completed: ", Sys.time())
