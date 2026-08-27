suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(data.table)
  library(patchwork)
})

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/05_gse149512_finalize_v1_from_checkpoint.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Finalize Seurat v1 started: ", Sys.time())
obj <- readRDS("data/processed/GSE149512_seurat_v1_pre_markers.rds")
file.copy("data/processed/GSE149512_seurat_v1_pre_markers.rds",
          "data/processed/GSE149512_seurat_v1.rds",
          overwrite = TRUE)

composition <- fread("results/tables/GSE149512_celltype_composition_by_sample.csv")
score_cols <- grep("_Score1$", colnames(obj@meta.data), value = TRUE)

pdf("results/figures/GSE149512_UMAP_group_subtype_celltype.pdf", width = 13, height = 10)
p1 <- DimPlot(obj, group.by = "group", reduction = "umap") + ggtitle("Group")
p2 <- DimPlot(obj, group.by = "subtype", reduction = "umap") + ggtitle("Subtype")
p3 <- DimPlot(obj, group.by = "seurat_clusters", label = TRUE, reduction = "umap") + ggtitle("Clusters")
p4 <- DimPlot(obj, group.by = "marker_supported_cell_type", label = TRUE, repel = TRUE, reduction = "umap") +
  ggtitle("Marker-supported cell type")
print((p1 | p2) / (p3 | p4))
dev.off()

feature_candidates <- c("SOX9", "CLDN11", "DDX4", "SYCP3", "PRM1", "STAR", "ACTA2", "PECAM1", "LYZ")
feature_candidates <- intersect(feature_candidates, rownames(obj))
if (length(feature_candidates) > 0) {
  pdf("results/figures/GSE149512_marker_featureplots.pdf", width = 12, height = 10)
  print(FeaturePlot(obj, features = feature_candidates, ncol = 3))
  dev.off()
}

pdf("results/figures/GSE149512_celltype_composition_by_sample.pdf", width = 10, height = 6)
print(ggplot(composition, aes(x = sample, y = fraction, fill = marker_supported_cell_type)) +
        geom_col(width = 0.85) +
        facet_grid(~ group, scales = "free_x", space = "free_x") +
        theme_bw(base_size = 10) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(x = NULL, y = "Fraction after QC", fill = "Cell type",
             title = "GSE149512 marker-supported cell-type composition"))
dev.off()

plot_cols <- intersect(
  c("Sertoli_Score1", "Spermatocyte_Score1", "Spermatid_Score1",
    "Mito_OXPHOS_Score1", "Stress_Senescence_Score1", "BTB_Niche_Score1"),
  score_cols
)
if (length(plot_cols) > 0) {
  pdf("results/figures/GSE149512_module_score_violins.pdf", width = 12, height = 8)
  plots <- lapply(plot_cols, function(f) {
    VlnPlot(obj, features = f, group.by = "group", pt.size = 0) + ggtitle(f)
  })
  print(wrap_plots(plots, ncol = 2))
  dev.off()
}

cluster_summary <- fread("results/tables/GSE149512_cluster_module_summary.csv")
composition_summary <- composition[, .(
  mean_fraction = mean(fraction),
  median_fraction = median(fraction),
  samples_detected = .N
), by = .(group, marker_supported_cell_type)]
fwrite(composition_summary, "results/tables/GSE149512_celltype_composition_group_summary.csv")

message("FindAllMarkers was skipped in v1 because the full Seurat v5 joined-layer test exhausted memory.")
message("Use pseudobulk/cell-type-specific differential testing in the next formal step.")
message("Finalize Seurat v1 completed: ", Sys.time())
