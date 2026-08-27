suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/09_gse149512_to_gse216907_bulk_bridge.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Bulk bridge started: ", Sys.time())

exclude_gene <- function(g) {
  grepl("^MT[\\.-]", g) |
    grepl("^RP[SL][0-9]", g) |
    grepl("^RPLP", g) |
    grepl("^RPSA", g) |
    grepl("^MALAT1$", g) |
    grepl("^RP[0-9]", g)
}

pb_counts <- fread("data/processed/GSE149512_pseudobulk/pseudobulk_counts_all_celltypes.csv.gz")
genes <- pb_counts$gene
pb_mat <- as.matrix(pb_counts[, -1, drop = FALSE])
rownames(pb_mat) <- genes
storage.mode(pb_mat) <- "numeric"
rm(pb_counts)
gc()

pb_meta <- fread("data/processed/GSE149512_pseudobulk/pseudobulk_metadata.csv")
pb_meta <- pb_meta[pseudo_id %in% colnames(pb_mat)]
pb_meta <- pb_meta[match(colnames(pb_mat), pseudo_id)]

eligible <- pb_meta$n_cells >= 50
pb_mat_eligible <- pb_mat[, eligible, drop = FALSE]
pb_meta_eligible <- pb_meta[eligible]

logcpm <- cpm(DGEList(counts = round(pb_mat_eligible)), log = TRUE, prior.count = 1)
cell_types <- sort(unique(pb_meta_eligible$cell_type))
mean_by_ct <- sapply(cell_types, function(ct) {
  rowMeans(logcpm[, pb_meta_eligible$cell_type == ct, drop = FALSE], na.rm = TRUE)
})
if (is.null(dim(mean_by_ct))) {
  stop("Could not compute cell-type means.")
}

marker_rows <- list()
for (ct in cell_types) {
  other_ct <- setdiff(cell_types, ct)
  target_mean <- mean_by_ct[, ct]
  other_max <- apply(mean_by_ct[, other_ct, drop = FALSE], 1, max, na.rm = TRUE)
  specificity <- target_mean - other_max
  dt <- data.table(
    gene = rownames(mean_by_ct),
    cell_type = ct,
    target_mean_logcpm = target_mean,
    other_max_logcpm = other_max,
    specificity = specificity
  )
  dt <- dt[!exclude_gene(gene)]
  dt <- dt[target_mean_logcpm >= 2 & specificity > 0]
  dt <- dt[order(-specificity, -target_mean_logcpm)]
  dt[, rank := seq_len(.N)]
  marker_rows[[ct]] <- head(dt, 75)
}
markers <- rbindlist(marker_rows, fill = TRUE)
fwrite(markers, "results/tables/GSE149512_data_derived_celltype_markers.csv")

signature_list <- split(markers[rank <= 50]$gene, markers[rank <= 50]$cell_type)
signature_coverage <- data.table(
  cell_type = names(signature_list),
  n_signature_genes = lengths(signature_list),
  genes = vapply(signature_list, paste, collapse = ";", FUN.VALUE = character(1))
)
fwrite(signature_coverage, "results/tables/GSE149512_data_derived_signature_coverage.csv")

bulk <- readRDS("data/processed/GSE216907_gene_matrices.rds")
tpm <- bulk$tpm
meta216 <- bulk$metadata
log_tpm <- log2(tpm + 1)

score_signature <- function(expr, geneset) {
  geneset <- intersect(geneset, rownames(expr))
  if (length(geneset) < 3) return(rep(NA_real_, ncol(expr)))
  z <- t(scale(t(expr[geneset, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

score_df <- meta216[, c("sample", "Sample_title", "group", "analysis_group", "age", "sample_short")]
for (ct in names(signature_list)) {
  score_df[[paste0(ct, "_signature_score")]] <- score_signature(log_tpm, signature_list[[ct]])
  score_df[[paste0(ct, "_genes_in_bulk")]] <- length(intersect(signature_list[[ct]], rownames(log_tpm)))
}
fwrite(as.data.table(score_df), "results/tables/GSE216907_sc_derived_celltype_signature_scores.csv")

score_cols <- grep("_signature_score$", colnames(score_df), value = TRUE)
score_stats <- rbindlist(lapply(score_cols, function(sc) {
  vals <- score_df[[sc]]
  g <- score_df$analysis_group
  tt <- tryCatch(t.test(vals ~ g), error = function(e) NULL)
  data.table(
    signature = sub("_signature_score$", "", sc),
    genes_in_bulk = score_df[[sub("_signature_score$", "_genes_in_bulk", sc)]][1],
    mean_NOA = mean(vals[g == "NOA"], na.rm = TRUE),
    mean_Control = mean(vals[g == "Control"], na.rm = TRUE),
    delta_NOA_minus_Control = mean(vals[g == "NOA"], na.rm = TRUE) - mean(vals[g == "Control"], na.rm = TRUE),
    p_value = if (is.null(tt)) NA_real_ else tt$p.value
  )
}), fill = TRUE)
score_stats[, FDR := p.adjust(p_value, method = "BH")]
score_stats <- score_stats[order(delta_NOA_minus_Control)]
fwrite(score_stats, "results/tables/GSE216907_sc_derived_celltype_signature_stats.csv")

module_scores <- fread("results/tables/GSE216907_module_scores.csv")
bridge <- merge(
  as.data.table(score_df)[, c("sample", "Sample_title", "group", "analysis_group", "sample_short", score_cols), with = FALSE],
  module_scores,
  by = c("sample", "group", "analysis_group"),
  all.x = TRUE
)

composition_score_cols <- score_cols
biologic_module_cols <- c("Germ_cell_meiosis", "Stress_senescence", "BTB_niche", "Sertoli_support", "Mito_OXPHOS")
cor_rows <- list()
for (a in composition_score_cols) {
  for (b in biologic_module_cols) {
    if (!b %in% colnames(bridge)) next
    cc <- tryCatch(cor.test(bridge[[a]], bridge[[b]], method = "spearman", exact = FALSE), error = function(e) NULL)
    cor_rows[[paste(a, b, sep = "__")]] <- data.table(
      signature = sub("_signature_score$", "", a),
      module = b,
      spearman_rho = if (is.null(cc)) NA_real_ else unname(cc$estimate),
      p_value = if (is.null(cc)) NA_real_ else cc$p.value
    )
  }
}
cor_dt <- rbindlist(cor_rows, fill = TRUE)
cor_dt[, FDR := p.adjust(p_value, method = "BH")]
fwrite(cor_dt, "results/tables/GSE216907_signature_module_spearman_correlations.csv")

plot_dt <- melt(
  as.data.table(score_df),
  id.vars = c("sample", "Sample_title", "group", "analysis_group", "sample_short"),
  measure.vars = score_cols,
  variable.name = "signature",
  value.name = "score"
)
plot_dt[, signature := sub("_signature_score$", "", signature)]
pdf("results/figures/GSE216907_sc_derived_celltype_signature_scores.pdf", width = 11, height = 6)
print(ggplot(plot_dt, aes(x = analysis_group, y = score, color = group)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.12) +
        geom_jitter(width = 0.12, size = 2.7) +
        facet_wrap(~ signature, scales = "free_y", nrow = 2) +
        theme_bw(base_size = 10) +
        labs(x = NULL, y = "Mean z-scored log2(TPM+1)", title = "GSE216907 scored with GSE149512-derived cell-type signatures"))
dev.off()

key_pairs <- data.table(
  x = c("Spermatid_signature_score", "Spermatocyte_signature_score", "Myoid_Stromal_signature_score", "Sertoli_signature_score"),
  y = c("Germ_cell_meiosis", "Germ_cell_meiosis", "BTB_niche", "BTB_niche")
)
pdf("results/figures/GSE216907_signature_module_bridge_scatter.pdf", width = 10, height = 8)
plots <- list()
for (i in seq_len(nrow(key_pairs))) {
  x <- key_pairs$x[i]
  y <- key_pairs$y[i]
  if (!x %in% colnames(bridge) || !y %in% colnames(bridge)) next
  p <- ggplot(bridge, aes(x = .data[[x]], y = .data[[y]], color = group, label = sample_short)) +
    geom_point(size = 3) +
    geom_smooth(method = "lm", se = FALSE, color = "grey40", linewidth = 0.4) +
    geom_text(vjust = -0.8, size = 2.8, show.legend = FALSE) +
    theme_bw(base_size = 10) +
    labs(x = sub("_signature_score$", " signature", x), y = y)
  plots[[length(plots) + 1]] <- p
}
print(patchwork::wrap_plots(plots, ncol = 2))
dev.off()

message("Bulk bridge completed: ", Sys.time())
