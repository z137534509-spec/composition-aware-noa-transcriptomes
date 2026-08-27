suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(limma)
  library(edgeR)
  library(biomaRt)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/01_bulk_and_spermatocyte_pilot.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("Pilot started: ", Sys.time())

strip_quotes <- function(x) {
  gsub('^"|"$', "", x)
}

parse_series_matrix <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  sample_lines <- lines[grepl("^!Sample_", lines)]
  parsed <- list()
  duplicate_counter <- list()
  for (ln in sample_lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    key <- sub("^!", "", parts[1])
    vals <- strip_quotes(parts[-1])
    if (key %in% names(parsed)) {
      duplicate_counter[[key]] <- duplicate_counter[[key]] + 1
      key <- paste0(key, "_", duplicate_counter[[sub("_[0-9]+$", "", key)]])
    } else {
      duplicate_counter[[key]] <- 1
    }
    parsed[[key]] <- vals
  }
  n <- length(parsed[["Sample_geo_accession"]])
  out <- data.frame(sample = parsed[["Sample_geo_accession"]], stringsAsFactors = FALSE)
  for (nm in names(parsed)) {
    vals <- parsed[[nm]]
    if (length(vals) == n) out[[nm]] <- vals
  }
  out
}

clean_key_value <- function(x, prefix) {
  out <- ifelse(grepl(prefix, x, ignore.case = TRUE),
                sub(paste0(".*", prefix, "\\s*"), "", x, ignore.case = TRUE),
                NA_character_)
  trimws(out)
}

metadata_216 <- parse_series_matrix("data/raw/GSE216907_series_matrix.txt.gz")
metadata_216$diagnosis <- NA_character_
metadata_216$age <- NA_character_
for (nm in grep("^Sample_characteristics", names(metadata_216), value = TRUE)) {
  vals <- metadata_216[[nm]]
  metadata_216$diagnosis <- ifelse(is.na(metadata_216$diagnosis),
                                   clean_key_value(vals, "diagnosis:"), metadata_216$diagnosis)
  metadata_216$age <- ifelse(is.na(metadata_216$age),
                             clean_key_value(vals, "age:"), metadata_216$age)
}
metadata_216$sample_short <- sub(".*\\[(.*)\\].*", "\\1", metadata_216$Sample_title)
metadata_216$group <- ifelse(grepl("Non-Obstructive", metadata_216$diagnosis), "NOA",
                             ifelse(grepl("Obstructive", metadata_216$diagnosis), "OA",
                                    ifelse(grepl("Varicocele", metadata_216$diagnosis), "VA", "Normal")))
metadata_216$analysis_group <- ifelse(metadata_216$group == "NOA", "NOA", "Control")
fwrite(metadata_216, "results/tables/GSE216907_metadata.csv")

message("GSE216907 samples: ", paste(table(metadata_216$group), collapse = "; "))

abundance_files <- list.files("data/raw/GSE216907", pattern = "_abundance.tsv.gz$", full.names = TRUE)
sample_from_file <- sub("_.*", "", basename(abundance_files))
names(abundance_files) <- sample_from_file
abundance_files <- abundance_files[metadata_216$sample]

first_dt <- fread(abundance_files[[1]], select = c("target_id"))
tx_ids_version <- first_dt$target_id
tx_ids <- sub("\\.[0-9]+$", "", tx_ids_version)

map_path <- "data/processed/ensembl_transcript_to_symbol_GSE216907.csv"
if (file.exists(map_path)) {
  tx_map <- fread(map_path)
} else {
  message("Querying Ensembl BioMart for ", length(unique(tx_ids)), " transcript IDs")
  mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", mirror = "useast")
  chunks <- split(unique(tx_ids), ceiling(seq_along(unique(tx_ids)) / 5000))
  tx_map <- rbindlist(lapply(seq_along(chunks), function(i) {
    message("  BioMart chunk ", i, "/", length(chunks))
    res <- getBM(
      attributes = c("ensembl_transcript_id", "ensembl_gene_id", "hgnc_symbol"),
      filters = "ensembl_transcript_id",
      values = chunks[[i]],
      mart = mart
    )
    as.data.table(res)
  }), fill = TRUE)
  tx_map <- unique(tx_map[!is.na(hgnc_symbol) & hgnc_symbol != ""])
  fwrite(tx_map, map_path)
}

read_abundance_gene <- function(path, tx_map) {
  dt <- fread(path, select = c("target_id", "est_counts", "tpm"))
  dt[, ensembl_transcript_id := sub("\\.[0-9]+$", "", target_id)]
  dt <- merge(dt, tx_map, by = "ensembl_transcript_id", all.x = FALSE, all.y = FALSE)
  dt <- dt[!is.na(hgnc_symbol) & hgnc_symbol != ""]
  dt[, .(counts = sum(est_counts, na.rm = TRUE), tpm = sum(tpm, na.rm = TRUE)), by = hgnc_symbol]
}

gene_tables <- lapply(names(abundance_files), function(s) {
  dt <- read_abundance_gene(abundance_files[[s]], tx_map)
  dt[, sample := s]
  dt
})
gene_long <- rbindlist(gene_tables)

counts <- dcast(gene_long, hgnc_symbol ~ sample, value.var = "counts", fill = 0)
tpm <- dcast(gene_long, hgnc_symbol ~ sample, value.var = "tpm", fill = 0)
counts_mat <- as.matrix(counts[, -1])
rownames(counts_mat) <- counts$hgnc_symbol
tpm_mat <- as.matrix(tpm[, -1])
rownames(tpm_mat) <- tpm$hgnc_symbol
counts_mat <- counts_mat[, metadata_216$sample, drop = FALSE]
tpm_mat <- tpm_mat[, metadata_216$sample, drop = FALSE]

saveRDS(list(counts = counts_mat, tpm = tpm_mat, metadata = metadata_216),
        "data/processed/GSE216907_gene_matrices.rds")

signature_sets <- list(
  Sertoli_support = c("SOX9", "AMH", "FSHR", "CLDN11", "WT1", "GATA4", "VIM", "FATE1", "GJA1", "KITLG", "GDNF", "CYP26B1"),
  Germ_cell_meiosis = c("DDX4", "DAZL", "SYCP1", "SYCP3", "SPO11", "STRA8", "DMC1", "REC8", "TEX101", "ACR", "PRM1", "PRM2", "TNP1", "PIWIL1", "PIWIL2"),
  Mito_OXPHOS = c("NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFB3", "NDUFB5", "NDUFS1", "NDUFS2", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5MC2"),
  Stress_senescence = c("CDKN1A", "CDKN2A", "TP53", "SERPINE1", "GADD45A", "GADD45B", "DDIT3", "ATF3", "JUN", "FOS", "HMOX1", "SOD2"),
  BTB_niche = c("CLDN11", "TJP1", "OCLN", "GJA1", "ITGA6", "ITGB1", "LAMA5", "COL4A1", "COL4A2", "KITLG", "GDNF", "DHH")
)

module_score <- function(expr_log, genes) {
  genes <- intersect(genes, rownames(expr_log))
  if (length(genes) < 2) return(rep(NA_real_, ncol(expr_log)))
  z <- t(scale(t(expr_log[genes, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

log_tpm <- log2(tpm_mat + 1)
module_df <- metadata_216[, c("sample", "Sample_title", "group", "analysis_group", "age")]
for (nm in names(signature_sets)) {
  module_df[[nm]] <- module_score(log_tpm, signature_sets[[nm]])
  module_df[[paste0(nm, "_genes_available")]] <- length(intersect(signature_sets[[nm]], rownames(log_tpm)))
}
fwrite(module_df, "results/tables/GSE216907_module_scores.csv")

module_stats <- rbindlist(lapply(names(signature_sets), function(nm) {
  vals <- module_df[[nm]]
  g <- module_df$analysis_group
  if (all(is.na(vals)) || length(unique(g)) < 2) return(NULL)
  tt <- try(t.test(vals ~ g), silent = TRUE)
  data.table(
    dataset = "GSE216907",
    module = nm,
    genes_available = module_df[[paste0(nm, "_genes_available")]][1],
    mean_NOA = mean(vals[g == "NOA"], na.rm = TRUE),
    mean_Control = mean(vals[g == "Control"], na.rm = TRUE),
    delta_NOA_minus_Control = mean(vals[g == "NOA"], na.rm = TRUE) - mean(vals[g == "Control"], na.rm = TRUE),
    p_value = if (inherits(tt, "try-error")) NA_real_ else tt$p.value
  )
}), fill = TRUE)
fwrite(module_stats, "results/tables/GSE216907_module_stats.csv")

y <- DGEList(counts = counts_mat)
keep <- filterByExpr(y, group = metadata_216$analysis_group)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
design <- model.matrix(~ 0 + factor(metadata_216$analysis_group, levels = c("Control", "NOA")))
colnames(design) <- c("Control", "NOA")
v <- voom(y, design, plot = FALSE)
fit <- lmFit(v, design)
contr <- makeContrasts(NOA_vs_Control = NOA - Control, levels = design)
fit2 <- eBayes(contrasts.fit(fit, contr))
de <- topTable(fit2, number = Inf, sort.by = "P")
de$gene <- rownames(de)
fwrite(as.data.table(de), "results/tables/GSE216907_NOA_vs_control_limma_voom.csv")

pca_input <- t(v$E[head(order(apply(v$E, 1, var), decreasing = TRUE), 3000), ])
pca <- prcomp(pca_input, scale. = TRUE)
pca_df <- cbind(metadata_216, as.data.frame(pca$x[, 1:3]))
fwrite(pca_df, "results/tables/GSE216907_PCA_coordinates.csv")

pdf("results/figures/GSE216907_module_scores.pdf", width = 9, height = 5)
module_melt <- melt(as.data.table(module_df),
                    id.vars = c("sample", "Sample_title", "group", "analysis_group"),
                    measure.vars = names(signature_sets),
                    variable.name = "module", value.name = "score")
print(ggplot(module_melt, aes(x = analysis_group, y = score, color = group)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.15) +
        geom_jitter(width = 0.12, size = 2.8) +
        facet_wrap(~ module, scales = "free_y", nrow = 1) +
        theme_bw(base_size = 10) +
        labs(x = NULL, y = "Mean z-scored log2(TPM+1)", title = "GSE216907 pilot module scores"))
dev.off()

pdf("results/figures/GSE216907_PCA.pdf", width = 6, height = 5)
print(ggplot(pca_df, aes(PC1, PC2, color = group, label = sample_short)) +
        geom_point(size = 3) +
        geom_text(vjust = -0.8, size = 3) +
        theme_bw(base_size = 11) +
        labs(title = "GSE216907 limma-voom PCA", x = "PC1", y = "PC2"))
dev.off()

metadata_238 <- parse_series_matrix("data/raw/GSE238078_series_matrix.txt.gz")
metadata_238$group <- NA_character_
metadata_238$patient_id <- NA_character_
for (nm in grep("^Sample_characteristics", names(metadata_238), value = TRUE)) {
  vals <- metadata_238[[nm]]
  metadata_238$group <- ifelse(is.na(metadata_238$group), clean_key_value(vals, "group:"), metadata_238$group)
  metadata_238$patient_id <- ifelse(is.na(metadata_238$patient_id), clean_key_value(vals, "patient id:"), metadata_238$patient_id)
}
metadata_238$sample_label <- gsub("Spermatocytes, ", "", metadata_238$Sample_title)
fwrite(metadata_238, "results/tables/GSE238078_metadata.csv")

expr238 <- fread("data/raw/GSE238078_gene_expression_matrix.csv.gz")
gene_ids <- expr238$gene.ID
expr238_mat <- as.matrix(expr238[, -1])
rownames(expr238_mat) <- gene_ids
storage.mode(expr238_mat) <- "numeric"

ens_keys <- sub("\\.[0-9]+$", "", rownames(expr238_mat))
ens_map <- suppressMessages(select(org.Hs.eg.db, keys = unique(ens_keys),
                                   keytype = "ENSEMBL", columns = c("SYMBOL")))
ens_map <- as.data.table(ens_map)[!is.na(SYMBOL) & SYMBOL != ""]
ens_map <- unique(ens_map)
expr238_dt <- as.data.table(expr238_mat)
expr238_dt[, ENSEMBL := ens_keys]
expr238_dt <- merge(expr238_dt, ens_map, by = "ENSEMBL", all.x = FALSE, allow.cartesian = TRUE)
sample_cols238 <- setdiff(colnames(expr238_dt), c("ENSEMBL", "SYMBOL"))
expr238_gene <- expr238_dt[, lapply(.SD, sum, na.rm = TRUE), by = SYMBOL, .SDcols = sample_cols238]
expr238_gene_mat <- as.matrix(expr238_gene[, -1])
rownames(expr238_gene_mat) <- expr238_gene$SYMBOL

matrix_cols238 <- colnames(expr238_gene_mat)
metadata_238_matrix <- data.frame(
  matrix_col = matrix_cols238,
  stringsAsFactors = FALSE
)
metadata_238_matrix$group <- sub("^(rST_NOA|SP_NOA|OA).*", "\\1", metadata_238_matrix$matrix_col)
metadata_238_matrix$patient_id <- sub("^(?:rST_NOA|SP_NOA|OA)([0-9]+)_rep[0-9]+$", "\\1", metadata_238_matrix$matrix_col, perl = TRUE)
metadata_238_matrix$replicate <- sub("^.*_rep([0-9]+)$", "\\1", metadata_238_matrix$matrix_col)
metadata_238_matrix$sample <- metadata_238_matrix$matrix_col
metadata_238_matrix$Sample_title <- metadata_238_matrix$matrix_col
metadata_238 <- metadata_238_matrix

log_cpm238 <- cpm(expr238_gene_mat, log = TRUE, prior.count = 1)
module238 <- metadata_238[, c("sample", "Sample_title", "group", "patient_id", "matrix_col")]
for (nm in names(signature_sets)) {
  module238[[nm]] <- module_score(log_cpm238, signature_sets[[nm]])
  module238[[paste0(nm, "_genes_available")]] <- length(intersect(signature_sets[[nm]], rownames(log_cpm238)))
}
fwrite(module238, "results/tables/GSE238078_module_scores.csv")

module_stats238 <- rbindlist(lapply(names(signature_sets), function(nm) {
  vals <- module238[[nm]]
  out <- data.table(
    dataset = "GSE238078",
    module = nm,
    genes_available = module238[[paste0(nm, "_genes_available")]][1],
    mean_OA = mean(vals[module238$group == "OA"], na.rm = TRUE),
    mean_rST_NOA = mean(vals[module238$group == "rST_NOA"], na.rm = TRUE),
    mean_SP_NOA = mean(vals[module238$group == "SP_NOA"], na.rm = TRUE)
  )
  out[, delta_rST_minus_OA := mean_rST_NOA - mean_OA]
  out[, delta_SP_minus_OA := mean_SP_NOA - mean_OA]
  out
}), fill = TRUE)
fwrite(module_stats238, "results/tables/GSE238078_module_stats.csv")

pdf("results/figures/GSE238078_module_scores.pdf", width = 9, height = 5)
module238_melt <- melt(as.data.table(module238),
                       id.vars = c("sample", "Sample_title", "group", "patient_id", "matrix_col"),
                       measure.vars = names(signature_sets),
                       variable.name = "module", value.name = "score")
print(ggplot(module238_melt, aes(x = group, y = score, color = group)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.15) +
        geom_jitter(width = 0.12, size = 2.5) +
        facet_wrap(~ module, scales = "free_y", nrow = 1) +
        theme_bw(base_size = 10) +
        labs(x = NULL, y = "Mean z-scored logCPM", title = "GSE238078 spermatocyte module scores"))
dev.off()

message("Pilot completed: ", Sys.time())
