suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(data.table)
  library(patchwork)
})

set.seed(20260614)
options(future.globals.maxSize = 16 * 1024^3)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/04_gse149512_seurat_v1.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Seurat v1 started: ", Sys.time())

manifest <- fread("data/processed/GSE149512_sparse/conversion_manifest.csv")
sample_meta <- fread("data/processed/GSE149512_sparse/selected_samples.csv")
sample_meta <- as.data.frame(sample_meta)
rownames(sample_meta) <- sample_meta$sample

read_sample_object <- function(rec) {
  sample <- rec$sample
  message("Reading ", sample)
  mat <- readMM(rec$mtx)
  features <- fread(rec$features, header = FALSE)
  barcodes <- fread(rec$barcodes, header = FALSE)
  feature_names <- make.unique(features[[1]])
  rownames(mat) <- feature_names
  colnames(mat) <- paste(sample, barcodes[[1]], sep = "_")
  mat <- as(mat, "dgCMatrix")
  obj <- CreateSeuratObject(counts = mat, project = "GSE149512", min.cells = 3, min.features = 200)
  obj$sample <- sample
  obj$title <- sample_meta[sample, "title"]
  obj$group <- sample_meta[sample, "group"]
  obj$subtype <- sample_meta[sample, "subtype"]
  obj$disease_state <- sample_meta[sample, "disease_state"]
  obj$analysis_set <- sample_meta[sample, "analysis_set"]
  obj
}

objects <- lapply(seq_len(nrow(manifest)), function(i) read_sample_object(manifest[i, ]))
names(objects) <- manifest$sample
message("Merging ", length(objects), " sample objects")
obj <- Reduce(function(x, y) merge(x, y), objects)
rm(objects)
gc()

obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT[\\.-]")
obj$cell_id <- colnames(obj)

qc_before <- obj@meta.data %>%
  group_by(sample, title, group, subtype) %>%
  summarise(
    cells_before = n(),
    median_nFeature = median(nFeature_RNA),
    median_nCount = median(nCount_RNA),
    median_percent_mt = median(percent.mt),
    pct_mt_gt20 = mean(percent.mt > 20) * 100,
    .groups = "drop"
  )
fwrite(as.data.table(qc_before), "results/tables/GSE149512_seurat_qc_before.csv")

pdf("results/figures/GSE149512_QC_before_filter.pdf", width = 11, height = 6)
print(
  VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
          group.by = "sample", pt.size = 0, ncol = 3) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
)
dev.off()

qc_min_features <- 300
qc_max_features <- 9000
qc_max_mito <- 25
obj <- subset(obj, subset = nFeature_RNA >= qc_min_features &
                nFeature_RNA <= qc_max_features &
                percent.mt <= qc_max_mito)

qc_after <- obj@meta.data %>%
  group_by(sample, title, group, subtype) %>%
  summarise(
    cells_after = n(),
    median_nFeature = median(nFeature_RNA),
    median_nCount = median(nCount_RNA),
    median_percent_mt = median(percent.mt),
    .groups = "drop"
  )
qc_summary <- left_join(qc_before, qc_after, by = c("sample", "title", "group", "subtype")) %>%
  mutate(cells_removed = cells_before - cells_after,
         pct_removed = 100 * cells_removed / cells_before,
         qc_min_features = qc_min_features,
         qc_max_features = qc_max_features,
         qc_max_mito = qc_max_mito)
fwrite(as.data.table(qc_summary), "results/tables/GSE149512_seurat_qc_filter_summary.csv")

message("Cells after QC: ", ncol(obj))

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 50, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)

marker_sets <- list(
  Sertoli = c("SOX9", "AMH", "FSHR", "CLDN11", "WT1", "GATA4", "VIM", "KITLG", "GDNF"),
  Spermatogonia = c("UTF1", "ID4", "FGFR3", "GFRA1", "KIT", "DMRT1", "MAGEA4", "UCHL1"),
  Spermatocyte = c("SYCP1", "SYCP3", "SPO11", "DMC1", "REC8", "STRA8", "TEX101", "PIWIL1"),
  Spermatid = c("ACR", "PRM1", "PRM2", "TNP1", "TNP2", "SPATA16", "CATSPER1", "CATSPER4"),
  Leydig = c("STAR", "CYP17A1", "CYP11A1", "HSD3B1", "HSD17B3", "INSL3"),
  Myoid_Stromal = c("ACTA2", "MYH11", "TAGLN", "DCN", "COL1A1", "COL1A2", "LUM"),
  Endothelial = c("PECAM1", "VWF", "KDR", "CLDN5", "RAMP2"),
  Macrophage = c("LYZ", "CD68", "C1QA", "C1QB", "C1QC", "TYROBP"),
  T_NK = c("CD3D", "CD3E", "TRAC", "NKG7", "GNLY"),
  Mito_OXPHOS = c("NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFB3", "NDUFB5", "NDUFS1", "NDUFS2",
                  "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B"),
  Stress_Senescence = c("CDKN1A", "CDKN2A", "TP53", "SERPINE1", "GADD45A", "GADD45B", "DDIT3", "ATF3", "JUN", "FOS", "HMOX1", "SOD2"),
  BTB_Niche = c("CLDN11", "TJP1", "OCLN", "GJA1", "ITGA6", "ITGB1", "LAMA5", "COL4A1", "COL4A2", "KITLG", "GDNF", "DHH")
)
marker_sets <- lapply(marker_sets, function(x) intersect(x, rownames(obj)))
marker_coverage <- data.frame(
  marker_set = names(marker_sets),
  genes_available = vapply(marker_sets, length, integer(1)),
  genes = vapply(marker_sets, paste, collapse = ";", FUN.VALUE = character(1))
)
fwrite(as.data.table(marker_coverage), "results/tables/GSE149512_marker_set_coverage.csv")

for (nm in names(marker_sets)) {
  if (length(marker_sets[[nm]]) >= 2) {
    obj <- AddModuleScore(obj, features = list(marker_sets[[nm]]), name = paste0(nm, "_Score"), assay = "RNA")
  }
}

score_cols <- grep("_Score1$", colnames(obj@meta.data), value = TRUE)
lineage_score_cols <- score_cols[grepl("Sertoli|Spermatogonia|Spermatocyte|Spermatid|Leydig|Myoid_Stromal|Endothelial|Macrophage|T_NK", score_cols)]

cluster_summary <- obj@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    cells = n(),
    across(all_of(score_cols), mean, .names = "mean_{.col}"),
    .groups = "drop"
  )

assign_cluster_type <- function(row) {
  vals <- as.numeric(row[paste0("mean_", lineage_score_cols)])
  names(vals) <- sub("_Score1$", "", lineage_score_cols)
  if (all(is.na(vals))) return("Other")
  best <- names(vals)[which.max(vals)]
  best
}
cluster_summary$marker_supported_cell_type <- apply(cluster_summary, 1, assign_cluster_type)
fwrite(as.data.table(cluster_summary), "results/tables/GSE149512_cluster_module_summary.csv")

cluster_map <- setNames(cluster_summary$marker_supported_cell_type, cluster_summary$seurat_clusters)
obj$marker_supported_cell_type <- unname(cluster_map[as.character(obj$seurat_clusters)])

composition <- obj@meta.data %>%
  group_by(sample, title, group, subtype, marker_supported_cell_type) %>%
  summarise(cells = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(total_cells = sum(cells), fraction = cells / total_cells) %>%
  ungroup()
fwrite(as.data.table(composition), "results/tables/GSE149512_celltype_composition_by_sample.csv")

module_by_sample <- obj@meta.data %>%
  group_by(sample, title, group, subtype, marker_supported_cell_type) %>%
  summarise(
    cells = n(),
    across(all_of(score_cols), mean, .names = "mean_{.col}"),
    median_nFeature = median(nFeature_RNA),
    median_percent_mt = median(percent.mt),
    .groups = "drop"
  )
fwrite(as.data.table(module_by_sample), "results/tables/GSE149512_module_scores_by_sample_celltype.csv")

cell_meta <- obj@meta.data[, c("cell_id", "sample", "title", "group", "subtype", "nCount_RNA", "nFeature_RNA",
                               "percent.mt", "seurat_clusters", "marker_supported_cell_type", score_cols)]
fwrite(as.data.table(cell_meta), "results/tables/GSE149512_cell_metadata_v1.csv")

saveRDS(obj, "data/processed/GSE149512_seurat_v1_pre_markers.rds")

run_find_markers <- Sys.getenv("RUN_FIND_MARKERS", "0") == "1"
if (run_find_markers) {
  obj_for_markers <- obj
  if ("JoinLayers" %in% getNamespaceExports("SeuratObject")) {
    obj_for_markers <- SeuratObject::JoinLayers(obj_for_markers)
  } else if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
    obj_for_markers <- Seurat::JoinLayers(obj_for_markers)
  }
  markers <- tryCatch(
    FindAllMarkers(obj_for_markers, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE),
    error = function(e) {
      message("FindAllMarkers failed: ", conditionMessage(e))
      data.frame()
    }
  )
  if (nrow(markers) > 0 && "cluster" %in% colnames(markers)) {
    top_markers <- markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>% ungroup()
  } else {
    top_markers <- data.frame()
  }
  fwrite(as.data.table(markers), "results/tables/GSE149512_FindAllMarkers_all_positive.csv")
  fwrite(as.data.table(top_markers), "results/tables/GSE149512_FindAllMarkers_top10_by_cluster.csv")
} else {
  message("Skipping FindAllMarkers in v1. Set RUN_FIND_MARKERS=1 to run it explicitly.")
}

pdf("results/figures/GSE149512_UMAP_group_subtype_celltype.pdf", width = 13, height = 10)
p1 <- DimPlot(obj, group.by = "group", reduction = "umap") + ggtitle("Group")
p2 <- DimPlot(obj, group.by = "subtype", reduction = "umap") + ggtitle("Subtype")
p3 <- DimPlot(obj, group.by = "seurat_clusters", label = TRUE, reduction = "umap") + ggtitle("Clusters")
p4 <- DimPlot(obj, group.by = "marker_supported_cell_type", label = TRUE, repel = TRUE, reduction = "umap") + ggtitle("Marker-supported cell type")
print((p1 | p2) / (p3 | p4))
dev.off()

pdf("results/figures/GSE149512_marker_featureplots.pdf", width = 12, height = 10)
print(FeaturePlot(obj, features = c("SOX9", "CLDN11", "DDX4", "SYCP3", "PRM1", "STAR", "ACTA2", "PECAM1", "LYZ"), ncol = 3))
dev.off()

pdf("results/figures/GSE149512_celltype_composition_by_sample.pdf", width = 10, height = 6)
print(ggplot(composition, aes(x = sample, y = fraction, fill = marker_supported_cell_type)) +
        geom_col(width = 0.85) +
        facet_grid(~ group, scales = "free_x", space = "free_x") +
        theme_bw(base_size = 10) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(x = NULL, y = "Fraction after QC", fill = "Cell type",
             title = "GSE149512 marker-supported cell-type composition"))
dev.off()

pdf("results/figures/GSE149512_module_score_violins.pdf", width = 12, height = 8)
plot_cols <- intersect(c("Sertoli_Score1", "Spermatocyte_Score1", "Spermatid_Score1", "Mito_OXPHOS_Score1", "Stress_Senescence_Score1", "BTB_Niche_Score1"), score_cols)
plots <- lapply(plot_cols, function(f) {
  VlnPlot(obj, features = f, group.by = "group", pt.size = 0) + ggtitle(f)
})
print(wrap_plots(plots, ncol = 2))
dev.off()

saveRDS(obj, "data/processed/GSE149512_seurat_v1.rds")
message("Seurat v1 completed: ", Sys.time())
