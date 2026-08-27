suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(data.table)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/08_gse149512_pseudobulk_edgeR.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Pseudobulk edgeR started: ", Sys.time())

counts_df <- read.csv(gzfile("data/processed/GSE149512_pseudobulk/pseudobulk_counts_all_celltypes.csv.gz"),
                      check.names = FALSE)
genes <- counts_df$gene
counts_mat <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts_mat) <- genes
storage.mode(counts_mat) <- "numeric"
rm(counts_df)
gc()

meta <- read.csv("data/processed/GSE149512_pseudobulk/pseudobulk_metadata.csv", check.names = FALSE)
meta$group <- factor(meta$group, levels = c("Normal", "NOA"))

signature_sets <- list(
  Sertoli_support = c("SOX9", "AMH", "FSHR", "CLDN11", "WT1", "GATA4", "VIM", "KITLG", "GDNF"),
  Germ_cell_meiosis = c("DDX4", "DAZL", "SYCP1", "SYCP3", "SPO11", "STRA8", "DMC1", "REC8", "TEX101", "ACR", "PRM1", "PRM2", "TNP1", "PIWIL1"),
  Mito_OXPHOS = c("NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFB3", "NDUFB5", "NDUFS1", "NDUFS2", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B"),
  Stress_senescence = c("CDKN1A", "CDKN2A", "TP53", "SERPINE1", "GADD45A", "GADD45B", "DDIT3", "ATF3", "JUN", "FOS", "HMOX1", "SOD2"),
  BTB_niche = c("CLDN11", "TJP1", "OCLN", "GJA1", "ITGA6", "ITGB1", "LAMA5", "COL4A1", "COL4A2", "KITLG", "GDNF", "DHH")
)

module_score <- function(logcpm, geneset) {
  gs <- intersect(geneset, rownames(logcpm))
  if (length(gs) < 2) return(rep(NA_real_, ncol(logcpm)))
  colMeans(logcpm[gs, , drop = FALSE], na.rm = TRUE)
}

summary_rows <- list()
module_rows <- list()

for (ct in sort(unique(meta$cell_type))) {
  sub_meta <- meta[meta$cell_type == ct & meta$n_cells >= 50, , drop = FALSE]
  group_counts <- table(sub_meta$group)
  message("Cell type ", ct, ": ", paste(names(group_counts), group_counts, sep = "=", collapse = ", "))
  if (!all(c("Normal", "NOA") %in% names(group_counts)) ||
      any(group_counts[c("Normal", "NOA")] < 3)) {
    summary_rows[[ct]] <- data.table(
      cell_type = ct,
      status = "skipped_insufficient_samples",
      n_normal = ifelse("Normal" %in% names(group_counts), unname(group_counts["Normal"]), 0),
      n_noa = ifelse("NOA" %in% names(group_counts), unname(group_counts["NOA"]), 0)
    )
    next
  }

  mat <- counts_mat[, sub_meta$pseudo_id, drop = FALSE]
  y <- DGEList(counts = round(mat), samples = sub_meta)
  keep <- filterByExpr(y, group = sub_meta$group)
  if (sum(keep) < 100) {
    summary_rows[[ct]] <- data.table(
      cell_type = ct,
      status = "skipped_few_expressed_genes",
      n_normal = unname(group_counts["Normal"]),
      n_noa = unname(group_counts["NOA"]),
      genes_tested = sum(keep)
    )
    next
  }
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ group, data = sub_meta)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = "groupNOA")
  tt <- topTags(qlf, n = Inf)$table
  tt$gene <- rownames(tt)
  tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]
  safe <- gsub("[^A-Za-z0-9]+", "_", ct)
  fwrite(as.data.table(tt), paste0("results/tables/GSE149512_pseudobulk_DE_", safe, ".csv"))

  summary_rows[[ct]] <- data.table(
    cell_type = ct,
    status = "tested",
    n_normal = unname(group_counts["Normal"]),
    n_noa = unname(group_counts["NOA"]),
    genes_tested = nrow(tt),
    fdr05_up = sum(tt$FDR < 0.05 & tt$logFC > 0, na.rm = TRUE),
    fdr05_down = sum(tt$FDR < 0.05 & tt$logFC < 0, na.rm = TRUE),
    top_gene = tt$gene[1],
    top_logFC = tt$logFC[1],
    top_FDR = tt$FDR[1]
  )

  logcpm <- cpm(y, log = TRUE, prior.count = 1)
  for (module in names(signature_sets)) {
    score <- module_score(logcpm, signature_sets[[module]])
    if (all(is.na(score))) next
    normal <- score[sub_meta$group == "Normal"]
    noa <- score[sub_meta$group == "NOA"]
    p <- tryCatch(t.test(noa, normal)$p.value, error = function(e) NA_real_)
    module_rows[[paste(ct, module, sep = "__")]] <- data.table(
      cell_type = ct,
      module = module,
      genes_available = length(intersect(signature_sets[[module]], rownames(logcpm))),
      mean_normal = mean(normal, na.rm = TRUE),
      mean_noa = mean(noa, na.rm = TRUE),
      delta_noa_minus_normal = mean(noa, na.rm = TRUE) - mean(normal, na.rm = TRUE),
      p_value = p,
      n_normal = length(normal),
      n_noa = length(noa)
    )
  }
}

summary_dt <- rbindlist(summary_rows, fill = TRUE)
module_dt <- rbindlist(module_rows, fill = TRUE)
fwrite(summary_dt, "results/tables/GSE149512_pseudobulk_DE_summary.csv")
fwrite(module_dt, "results/tables/GSE149512_pseudobulk_module_summary.csv")

message("Pseudobulk edgeR completed: ", Sys.time())
