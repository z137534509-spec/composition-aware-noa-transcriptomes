suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(msigdbr)
  library(fgsea)
  library(ggplot2)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("docs", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/12_unbiased_gsea_bulk_spermatocyte.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("GSEA started: ", Sys.time())

collapse_rank <- function(dt, gene_col = "gene", stat_col = "t") {
  x <- copy(dt)
  x[, gene_rank_id := as.character(get(gene_col))]
  x[, rank_stat := as.numeric(get(stat_col))]
  x <- x[!is.na(gene_rank_id) & gene_rank_id != "" & !is.na(rank_stat)]
  x[, abs_rank_stat := abs(rank_stat)]
  setorder(x, gene_rank_id, -abs_rank_stat)
  x <- x[!duplicated(gene_rank_id)]
  stats <- x$rank_stat
  names(stats) <- x$gene_rank_id
  sort(stats, decreasing = TRUE)
}

msig_pathways <- function(collection, subcollection = NULL) {
  db <- if (is.null(subcollection)) {
    msigdbr(species = "Homo sapiens", collection = collection)
  } else {
    tryCatch(
      msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
      error = function(e) msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection)
    )
  }
  lapply(split(db$gene_symbol, db$gs_name), unique)
}

run_fgsea_table <- function(stats, pathways, dataset, comparison, collection_name, out_csv) {
  set.seed(20260614)
  res <- fgseaMultilevel(
    pathways = pathways,
    stats = stats,
    minSize = 15,
    maxSize = 500,
    eps = 1e-10
  )
  res <- as.data.table(res)
  if ("leadingEdge" %in% names(res)) {
    res[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ";")]
  }
  res[, dataset := dataset]
  res[, comparison := comparison]
  res[, collection := collection_name]
  setcolorder(res, c("dataset", "comparison", "collection", setdiff(names(res), c("dataset", "comparison", "collection"))))
  res[, absNES := abs(NES)]
  setorder(res, padj, -absNES)
  res[, absNES := NULL]
  fwrite(res, out_csv)
  res
}

plot_top_terms <- function(res_dt, out_pdf, title_text, top_n = 12) {
  plot_dt <- copy(res_dt)
  plot_dt <- plot_dt[!is.na(padj)]
  plot_dt[, sig_rank := fifelse(padj < 0.25, 0L, 1L)]
  plot_dt[, absNES := abs(NES)]
  setorder(plot_dt, sig_rank, padj, -absNES)
  plot_dt[, absNES := NULL]
  plot_dt <- plot_dt[seq_len(min(top_n, .N))]
  if (nrow(plot_dt) == 0) return(invisible(NULL))
  plot_dt[, direction := ifelse(NES >= 0, "Positive NES", "Negative NES")]
  plot_dt[, pathway_clean := gsub("^HALLMARK_|^GOBP_|^GO_", "", pathway)]
  plot_dt[, pathway_clean := gsub("_", " ", pathway_clean)]
  plot_dt[, pathway_clean := tools::toTitleCase(tolower(pathway_clean))]
  plot_dt[, pathway_clean := factor(pathway_clean, levels = rev(pathway_clean))]
  pdf(out_pdf, width = 7.5, height = max(4.2, 0.28 * nrow(plot_dt) + 1.6))
  print(
    ggplot(plot_dt, aes(x = NES, y = pathway_clean, fill = direction)) +
      geom_col(width = 0.75) +
      geom_vline(xintercept = 0, linewidth = 0.25, color = "grey35") +
      scale_fill_manual(values = c("Positive NES" = "#B04A3A", "Negative NES" = "#3A6EA5")) +
      theme_bw(base_size = 10) +
      theme(legend.position = "bottom") +
      labs(x = "Normalized enrichment score", y = NULL, fill = NULL, title = title_text)
  )
  dev.off()
}

hallmark <- msig_pathways("H")
gobp <- msig_pathways("C5", "GO:BP")
message("MSigDB sets: Hallmark=", length(hallmark), "; GO BP=", length(gobp))

# GSE216907: use existing donor-level limma-voom table.
de216 <- fread("results/tables/GSE216907_NOA_vs_control_limma_voom.csv")
stats216 <- collapse_rank(de216, gene_col = "gene", stat_col = "t")
gsea216_h <- run_fgsea_table(
  stats216, hallmark, "GSE216907", "NOA_vs_Control", "Hallmark",
  "results/tables/GSE216907_GSEA_Hallmark_NOA_vs_Control.csv"
)
gsea216_go <- run_fgsea_table(
  stats216, gobp, "GSE216907", "NOA_vs_Control", "GO_BP",
  "results/tables/GSE216907_GSEA_GOBP_NOA_vs_Control.csv"
)
plot_top_terms(
  gsea216_h,
  "results/figures/GSE216907_GSEA_Hallmark_top_terms.pdf",
  "GSE216907 NOA vs control: Hallmark GSEA"
)
plot_top_terms(
  gsea216_go,
  "results/figures/GSE216907_GSEA_GOBP_top_terms.pdf",
  "GSE216907 NOA vs control: GO BP GSEA"
)

# GSE238078: rebuild a patient-level matrix from the small count table.
expr238 <- fread("data/raw/GSE238078_gene_expression_matrix.csv.gz")
gene_ids <- expr238$gene.ID
expr238_mat <- as.matrix(expr238[, -1])
rownames(expr238_mat) <- gene_ids
storage.mode(expr238_mat) <- "numeric"

ens_keys <- sub("\\.[0-9]+$", "", rownames(expr238_mat))
ens_map <- suppressMessages(
  AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(ens_keys),
    keytype = "ENSEMBL",
    columns = c("SYMBOL")
  )
)
ens_map <- as.data.table(ens_map)[!is.na(SYMBOL) & SYMBOL != ""]
ens_map <- unique(ens_map)

expr238_dt <- as.data.table(expr238_mat)
expr238_dt[, ENSEMBL := ens_keys]
expr238_dt <- merge(expr238_dt, ens_map, by = "ENSEMBL", all.x = FALSE, allow.cartesian = TRUE)
sample_cols238 <- setdiff(colnames(expr238_dt), c("ENSEMBL", "SYMBOL"))
expr238_gene <- expr238_dt[, lapply(.SD, sum, na.rm = TRUE), by = SYMBOL, .SDcols = sample_cols238]
counts238_gene <- as.matrix(expr238_gene[, -1])
rownames(counts238_gene) <- expr238_gene$SYMBOL
storage.mode(counts238_gene) <- "numeric"

sample_meta238 <- data.table(sample = colnames(counts238_gene))
sample_meta238[, group := sub("^(rST_NOA|SP_NOA|OA).*", "\\1", sample)]
sample_meta238[, patient_id := sub("^(?:rST_NOA|SP_NOA|OA)([0-9]+)_rep[0-9]+$", "\\1", sample, perl = TRUE)]
sample_meta238[, replicate := sub("^.*_rep([0-9]+)$", "\\1", sample)]
sample_meta238[, patient_sample := paste(group, patient_id, sep = "_")]

patient_ids <- unique(sample_meta238$patient_sample)
counts238_patient <- sapply(patient_ids, function(pid) {
  cols <- sample_meta238[patient_sample == pid, sample]
  rowSums(counts238_gene[, cols, drop = FALSE], na.rm = TRUE)
})
counts238_patient <- as.matrix(counts238_patient)
patient_meta238 <- unique(sample_meta238[, .(patient_sample, group, patient_id)])
patient_meta238 <- patient_meta238[match(colnames(counts238_patient), patient_sample)]
fwrite(sample_meta238, "results/tables/GSE238078_sample_replicate_metadata_for_gsea.csv")
fwrite(patient_meta238, "results/tables/GSE238078_patient_metadata_for_gsea.csv")

run_patient_voom <- function(counts_mat, meta, group_a, group_b, out_csv) {
  keep_samples <- meta$group %in% c(group_a, group_b)
  counts_sub <- counts_mat[, keep_samples, drop = FALSE]
  meta_sub <- meta[keep_samples]
  meta_sub[, group_factor := factor(group, levels = c(group_b, group_a))]
  y <- DGEList(counts = counts_sub)
  keep <- filterByExpr(y, group = meta_sub$group_factor)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ 0 + group_factor, data = meta_sub)
  colnames(design) <- levels(meta_sub$group_factor)
  v <- voom(y, design, plot = FALSE)
  fit <- lmFit(v, design)
  contr <- makeContrasts(contrasts = paste0(group_a, "-", group_b), levels = design)
  fit2 <- eBayes(contrasts.fit(fit, contr))
  de <- topTable(fit2, number = Inf, sort.by = "P")
  de$gene <- rownames(de)
  de_dt <- as.data.table(de)
  fwrite(de_dt, out_csv)
  list(de = de_dt, voom = v, meta = meta_sub)
}

de238_sp <- run_patient_voom(
  counts238_patient, patient_meta238, "SP_NOA", "OA",
  "results/tables/GSE238078_SP_NOA_vs_OA_limma_voom_patientlevel.csv"
)
de238_rst <- run_patient_voom(
  counts238_patient, patient_meta238, "rST_NOA", "OA",
  "results/tables/GSE238078_rST_NOA_vs_OA_limma_voom_patientlevel.csv"
)

stats238_sp <- collapse_rank(de238_sp$de, gene_col = "gene", stat_col = "t")
stats238_rst <- collapse_rank(de238_rst$de, gene_col = "gene", stat_col = "t")

gsea238_sp_h <- run_fgsea_table(
  stats238_sp, hallmark, "GSE238078", "SP_NOA_vs_OA", "Hallmark",
  "results/tables/GSE238078_GSEA_Hallmark_SP_NOA_vs_OA.csv"
)
gsea238_sp_go <- run_fgsea_table(
  stats238_sp, gobp, "GSE238078", "SP_NOA_vs_OA", "GO_BP",
  "results/tables/GSE238078_GSEA_GOBP_SP_NOA_vs_OA.csv"
)
gsea238_rst_h <- run_fgsea_table(
  stats238_rst, hallmark, "GSE238078", "rST_NOA_vs_OA", "Hallmark",
  "results/tables/GSE238078_GSEA_Hallmark_rST_NOA_vs_OA.csv"
)
gsea238_rst_go <- run_fgsea_table(
  stats238_rst, gobp, "GSE238078", "rST_NOA_vs_OA", "GO_BP",
  "results/tables/GSE238078_GSEA_GOBP_rST_NOA_vs_OA.csv"
)

plot_top_terms(
  gsea238_sp_h,
  "results/figures/GSE238078_GSEA_Hallmark_SP_NOA_vs_OA_top_terms.pdf",
  "GSE238078 SP_NOA vs OA: Hallmark GSEA"
)
plot_top_terms(
  gsea238_sp_go,
  "results/figures/GSE238078_GSEA_GOBP_SP_NOA_vs_OA_top_terms.pdf",
  "GSE238078 SP_NOA vs OA: GO BP GSEA"
)
plot_top_terms(
  gsea238_rst_h,
  "results/figures/GSE238078_GSEA_Hallmark_rST_NOA_vs_OA_top_terms.pdf",
  "GSE238078 rST_NOA vs OA: Hallmark GSEA"
)
plot_top_terms(
  gsea238_rst_go,
  "results/figures/GSE238078_GSEA_GOBP_rST_NOA_vs_OA_top_terms.pdf",
  "GSE238078 rST_NOA vs OA: GO BP GSEA"
)

all_gsea <- rbindlist(
  list(gsea216_h, gsea216_go, gsea238_sp_h, gsea238_sp_go, gsea238_rst_h, gsea238_rst_go),
  fill = TRUE
)
fwrite(all_gsea, "results/tables/NOA_unbiased_GSEA_all_results.csv")

top_summary <- all_gsea[!is.na(padj)]
top_summary[, significance_tier := fifelse(padj < 0.05, "FDR<0.05",
                                           fifelse(padj < 0.25, "FDR<0.25", "not_significant"))]
top_summary[, absNES := abs(NES)]
setorder(top_summary, dataset, comparison, collection, significance_tier, padj, -absNES)
top_summary[, absNES := NULL]
top_summary <- top_summary[, head(.SD, 12), by = .(dataset, comparison, collection)]
fwrite(top_summary, "results/tables/NOA_unbiased_GSEA_top_terms_summary.csv")

message("GSEA completed: ", Sys.time())
