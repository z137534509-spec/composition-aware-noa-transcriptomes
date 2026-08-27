suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(ggplot2)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/11_gse154535_descriptive_external_support.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("GSE154535 descriptive external support started: ", Sys.time())

sample_info <- data.table(
  file = c(
    "data/raw/GSE154535/GSM4673006_donor1_iNOA_counts.tsv.gz",
    "data/raw/GSE154535/GSM4673007_donor2_iNOA_counts.tsv.gz",
    "data/raw/GSE154535/GSM4673008_donor3_iNOA_counts.tsv.gz",
    "data/raw/GSE154535/GSM4673009_donorOA_counts.tsv.gz"
  ),
  sample = c("GSM4673006", "GSM4673007", "GSM4673008", "GSM4673009"),
  donor = c("donor1", "donor2", "donor3", "donorOA"),
  group = c("iNOA", "iNOA", "iNOA", "OA")
)
sample_info[, analysis_group := fifelse(group == "OA", "OA", "iNOA")]
sample_info[, sample_short := NA_character_]
sample_info[group == "iNOA", sample_short := paste0("iNOA", seq_len(.N))]
sample_info[group == "OA", sample_short := "OA"]
fwrite(sample_info, "results/tables/GSE154535_metadata.csv")

read_long_sparse_counts <- function(file, sample_name) {
  dt <- fread(file)
  required <- c("gene", "cell", "count")
  if (!all(required %in% colnames(dt))) {
    stop("Unexpected columns in ", file, ": ", paste(colnames(dt), collapse = ", "))
  }
  dt <- dt[count > 0]
  genes <- sort(unique(dt$gene))
  cells <- sort(unique(dt$cell))
  cell_names <- paste(sample_name, cells, sep = "_")
  mat <- sparseMatrix(
    i = match(dt$gene, genes),
    j = match(dt$cell, cells),
    x = as.numeric(dt$count),
    dims = c(length(genes), length(cells)),
    dimnames = list(genes, cell_names)
  )
  rm(dt)
  gc()
  mat
}

objects <- vector("list", nrow(sample_info))
for (i in seq_len(nrow(sample_info))) {
  message("Reading ", sample_info$file[i])
  counts <- read_long_sparse_counts(sample_info$file[i], sample_info$sample[i])
  obj <- CreateSeuratObject(
    counts = counts,
    project = "GSE154535",
    min.cells = 3,
    min.features = 100
  )
  obj$sample <- sample_info$sample[i]
  obj$donor <- sample_info$donor[i]
  obj$group <- sample_info$group[i]
  obj$analysis_group <- sample_info$analysis_group[i]
  obj$sample_short <- sample_info$sample_short[i]
  objects[[i]] <- obj
  rm(counts, obj)
  gc()
}

seu <- Reduce(function(x, y) merge(x, y), objects)
rm(objects)
gc()

seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT[\\.-]")

qc_before <- as.data.table(seu@meta.data, keep.rownames = "cell")
qc_summary <- qc_before[, .(
  cells_before = .N,
  median_nFeature_RNA = median(nFeature_RNA),
  median_nCount_RNA = median(nCount_RNA),
  median_percent_mt = median(percent.mt),
  p95_percent_mt = quantile(percent.mt, 0.95)
), by = .(sample, donor, group, analysis_group, sample_short)]
fwrite(qc_summary, "results/tables/GSE154535_qc_before.csv")

seu <- subset(seu, subset = nFeature_RNA >= 300 & nFeature_RNA <= 9000 & percent.mt <= 25)

qc_after <- as.data.table(seu@meta.data, keep.rownames = "cell")
qc_after_summary <- qc_after[, .(
  cells_after = .N,
  median_nFeature_RNA = median(nFeature_RNA),
  median_nCount_RNA = median(nCount_RNA),
  median_percent_mt = median(percent.mt)
), by = .(sample, donor, group, analysis_group, sample_short)]
qc_filter_summary <- merge(qc_summary, qc_after_summary,
                           by = c("sample", "donor", "group", "analysis_group", "sample_short"),
                           all.x = TRUE)
qc_filter_summary[is.na(cells_after), cells_after := 0]
qc_filter_summary[, cells_removed := cells_before - cells_after]
qc_filter_summary[, fraction_removed := cells_removed / cells_before]
fwrite(qc_filter_summary, "results/tables/GSE154535_qc_filter_summary.csv")

marker_sets <- list(
  Germ_cell = c("DDX4", "MAGEA4", "KIT", "STRA8", "DMC1", "SYCP3", "TEX101", "ACR", "TNP1", "PRM1"),
  Sertoli = c("SOX9", "AMH", "INHA", "GATA4", "WT1", "CLU", "VIM", "CITED1", "HOPX", "FSHR"),
  Leydig = c("INSL3", "STAR", "CYP17A1", "CYP11A1", "HSD17B3", "DLK1", "IGF1", "LHCGR"),
  Myoid_Stromal = c("ACTA2", "MYH11", "TAGLN", "DCN", "COL1A1", "COL1A2", "LUM", "RGS5", "PDGFRB"),
  Endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5", "EMCN", "KDR", "FLT1"),
  Macrophage = c("LYZ", "C1QA", "C1QB", "C1QC", "CD68", "MS4A7", "AIF1", "FCGR3A", "LST1"),
  T_NK = c("CD3D", "CD3E", "TRAC", "NKG7", "GZMA", "GZMB", "PRF1", "KLRD1"),
  Mast = c("TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2"),
  Proliferating = c("MKI67", "TOP2A", "UBE2C", "HMGB2", "STMN1")
)

module_sets <- list(
  Germline_depletion = c("DDX4", "MAGEA4", "KIT", "STRA8", "DMC1", "SYCP3", "SPO11", "TEX101", "TNP1", "PRM1"),
  Stromal_ECM = c("COL1A1", "COL1A2", "COL3A1", "COL6A1", "DCN", "LUM", "FN1", "FBN1", "MMP2", "TIMP1"),
  Immune_inflammation = c("LYZ", "LST1", "C1QA", "C1QB", "C1QC", "IL1B", "CCL2", "CXCL8", "TNF", "NFKBIA"),
  Senescence_DNA_damage = c("CDKN1A", "CDKN2A", "GADD45A", "GADD45B", "ATM", "TP53", "SERPINE1", "LMNB1"),
  Sertoli_support = c("SOX9", "AMH", "INHA", "GATA4", "WT1", "CLU", "CITED1", "HOPX", "FSHR"),
  Leydig_steroidogenesis = c("INSL3", "STAR", "CYP17A1", "CYP11A1", "HSD17B3", "LHCGR")
)

coverage_rows <- rbindlist(lapply(names(c(marker_sets, module_sets)), function(nm) {
  gs <- c(marker_sets, module_sets)[[nm]]
  present <- intersect(gs, rownames(seu))
  data.table(set_name = nm, n_input = length(gs), n_present = length(present), genes_present = paste(present, collapse = ";"))
}))
fwrite(coverage_rows, "results/tables/GSE154535_marker_module_coverage.csv")

seu <- NormalizeData(seu, verbose = FALSE)
for (nm in names(marker_sets)) {
  genes <- intersect(marker_sets[[nm]], rownames(seu))
  seu <- AddModuleScore(seu, features = list(genes), name = paste0(nm, "_score"), search = FALSE)
  colnames(seu@meta.data)[ncol(seu@meta.data)] <- paste0(nm, "_score")
}
for (nm in names(module_sets)) {
  genes <- intersect(module_sets[[nm]], rownames(seu))
  seu <- AddModuleScore(seu, features = list(genes), name = paste0(nm, "_module"), search = FALSE)
  colnames(seu@meta.data)[ncol(seu@meta.data)] <- paste0(nm, "_module")
}

score_cols <- paste0(names(marker_sets), "_score")
meta_dt <- as.data.table(seu@meta.data, keep.rownames = "cell")
score_mat <- as.matrix(meta_dt[, ..score_cols])
best_idx <- max.col(score_mat, ties.method = "first")
best_score <- score_mat[cbind(seq_len(nrow(score_mat)), best_idx)]
second_score <- apply(score_mat, 1, function(x) sort(x, decreasing = TRUE)[2])
meta_dt[, marker_supported_cell_type := names(marker_sets)[best_idx]]
meta_dt[, marker_score_margin := best_score - second_score]
meta_dt[best_score < 0.05 | marker_score_margin < 0.02, marker_supported_cell_type := "Low_confidence"]
seu$marker_supported_cell_type <- meta_dt$marker_supported_cell_type[match(colnames(seu), meta_dt$cell)]
seu$marker_score_margin <- meta_dt$marker_score_margin[match(colnames(seu), meta_dt$cell)]

seu <- FindVariableFeatures(seu, nfeatures = 2500, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:20, verbose = FALSE)

meta_dt <- as.data.table(seu@meta.data, keep.rownames = "cell")
umap <- as.data.table(Embeddings(seu, "umap"), keep.rownames = "cell")
setnames(umap, old = setdiff(colnames(umap), "cell")[1:2], new = c("UMAP_1", "UMAP_2"))
meta_dt <- merge(meta_dt, umap, by = "cell", all.x = TRUE)
fwrite(meta_dt, "results/tables/GSE154535_cell_metadata.csv")

composition <- meta_dt[, .N, by = .(sample, donor, group, analysis_group, sample_short, marker_supported_cell_type)]
composition[, total_cells_sample := sum(N), by = sample]
composition[, fraction := N / total_cells_sample]
fwrite(composition, "results/tables/GSE154535_celltype_composition_by_sample.csv")

composition_group <- composition[, .(
  mean_fraction = mean(fraction),
  min_fraction = min(fraction),
  max_fraction = max(fraction),
  donors = uniqueN(sample)
), by = .(analysis_group, marker_supported_cell_type)]
fwrite(composition_group, "results/tables/GSE154535_celltype_composition_by_group_descriptive.csv")

module_cols <- paste0(names(module_sets), "_module")
module_by_sample_ct <- meta_dt[, lapply(.SD, mean, na.rm = TRUE),
                               by = .(sample, donor, group, analysis_group, sample_short, marker_supported_cell_type),
                               .SDcols = module_cols]
module_by_sample_ct[, n_cells := meta_dt[.SD, on = .(sample, marker_supported_cell_type), .N, by = .EACHI]$N,
                    .SDcols = c("sample", "marker_supported_cell_type")]
fwrite(module_by_sample_ct, "results/tables/GSE154535_module_scores_by_sample_celltype.csv")

module_by_sample <- meta_dt[, lapply(.SD, mean, na.rm = TRUE),
                            by = .(sample, donor, group, analysis_group, sample_short),
                            .SDcols = module_cols]
fwrite(module_by_sample, "results/tables/GSE154535_module_scores_by_sample.csv")

pdf("results/figures/GSE154535_QC_before_filter.pdf", width = 10, height = 4)
print(ggplot(qc_before, aes(x = sample_short, y = nFeature_RNA, fill = analysis_group)) +
        geom_violin(scale = "width", linewidth = 0.2) +
        geom_boxplot(width = 0.12, outlier.shape = NA) +
        theme_bw(base_size = 10) +
        labs(x = NULL, y = "nFeature_RNA", title = "GSE154535 QC before filtering"))
dev.off()

pdf("results/figures/GSE154535_UMAP_group_celltype.pdf", width = 10, height = 4.5)
p1 <- ggplot(meta_dt, aes(x = UMAP_1, y = UMAP_2, color = analysis_group)) +
  geom_point(size = 0.18, alpha = 0.7) +
  theme_bw(base_size = 10) +
  labs(title = "Group", x = "UMAP1", y = "UMAP2")
p2 <- ggplot(meta_dt, aes(x = UMAP_1, y = UMAP_2, color = marker_supported_cell_type)) +
  geom_point(size = 0.18, alpha = 0.7) +
  theme_bw(base_size = 10) +
  labs(title = "Marker-supported cell type", x = "UMAP1", y = "UMAP2")
print(p1 + p2)
dev.off()

pdf("results/figures/GSE154535_celltype_composition_by_sample.pdf", width = 9, height = 5)
print(ggplot(composition, aes(x = sample_short, y = fraction, fill = marker_supported_cell_type)) +
        geom_col(width = 0.85) +
        theme_bw(base_size = 10) +
        labs(x = NULL, y = "Fraction of cells", fill = NULL, title = "GSE154535 marker-supported composition"))
dev.off()

module_plot_dt <- melt(
  meta_dt[, c("cell", "sample_short", "analysis_group", "marker_supported_cell_type", module_cols), with = FALSE],
  id.vars = c("cell", "sample_short", "analysis_group", "marker_supported_cell_type"),
  measure.vars = module_cols,
  variable.name = "module",
  value.name = "score"
)
module_plot_dt[, module := sub("_module$", "", module)]
pdf("results/figures/GSE154535_module_scores_by_group.pdf", width = 11, height = 7)
print(ggplot(module_plot_dt, aes(x = analysis_group, y = score, color = analysis_group)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.15) +
        facet_wrap(~ module, scales = "free_y", nrow = 2) +
        theme_bw(base_size = 10) +
        theme(legend.position = "none") +
        labs(x = NULL, y = "Module score", title = "GSE154535 module scores, descriptive OA vs iNOA"))
dev.off()

saveRDS(list(
  metadata = meta_dt,
  composition = composition,
  module_by_sample = module_by_sample,
  module_by_sample_celltype = module_by_sample_ct,
  coverage = coverage_rows
), "data/processed/GSE154535_descriptive_external_support_summary.rds")

message("GSE154535 descriptive external support completed: ", Sys.time())
