suppressPackageStartupMessages({
  library(data.table)
  library(GEOquery)
  library(limma)
  library(ggplot2)
  library(patchwork)
  library(ragg)
  library(svglite)
})

# External evaluation of fixed GSE149512-derived signatures.
# Each cohort is processed and tested separately; no cross-platform expression matrix is merged.
set.seed(20260827)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

log_file <- file("logs/26_external_oa_signature_validation.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_file)
}, add = TRUE)

message("External OA validation started: ", Sys.time())

marker_file <- "processed_results/GSE149512_data_derived_celltype_markers.csv"
if (!file.exists(marker_file)) stop("Missing fixed signature source: ", marker_file)
markers <- fread(marker_file)
required_cell_types <- c("Myoid_Stromal", "Macrophage")
if (!all(required_cell_types %in% markers$cell_type)) {
  stop("Required cell-type signatures are absent from the locked marker table.")
}
top_markers_per_celltype <- 15L

fixed_sets <- list(
  Germline = c("DDX4", "DAZL", "SYCP1", "SYCP3", "SPO11", "STRA8", "DMC1", "REC8", "TEX101", "ACR", "PRM1", "PRM2", "TNP1", "PIWIL1", "PIWIL2"),
  Somatic_stromal_immune = unique(markers[cell_type %in% c("Myoid_Stromal", "Macrophage") & rank <= top_markers_per_celltype, gene])
)
fixed_sets <- lapply(fixed_sets, toupper)

extract_gene_symbol <- function(feature_data) {
  candidates <- c("Gene Symbol", "Gene symbol", "GENE_SYMBOL", "GeneSymbol", "Symbol", "gene_assignment")
  hit <- candidates[candidates %in% colnames(feature_data)]
  if (length(hit) == 0) {
    hit <- colnames(feature_data)[grepl("gene.?symbol|symbol|gene.?assignment", colnames(feature_data), ignore.case = TRUE)]
  }
  if (length(hit) == 0) stop("No gene-symbol column found in GEO feature annotation.")
  symbol <- as.character(feature_data[[hit[1]]])
  symbol <- sub("\\s*///.*$", "", symbol)
  symbol <- sub("\\s*//.*$", "", symbol)
  symbol <- sub("\\s*;.*$", "", symbol)
  symbol <- toupper(trimws(symbol))
  symbol[symbol %in% c("", "NA", "---")] <- NA_character_
  symbol
}

collapse_to_genes <- function(eset) {
  mat <- exprs(eset)
  symbols <- extract_gene_symbol(fData(eset))
  keep <- !is.na(symbols) & is.finite(rowMeans(mat, na.rm = TRUE))
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]
  limma::avereps(mat, ID = symbols)
}

rank_score <- function(gene_mat, gene_set) {
  present <- intersect(gene_set, rownames(gene_mat))
  if (length(present) < 10) return(rep(NA_real_, ncol(gene_mat)))
  apply(gene_mat, 2, function(x) {
    r <- rank(x, na.last = "keep", ties.method = "average")
    mean(r[match(present, rownames(gene_mat))] / sum(is.finite(x)), na.rm = TRUE)
  })
}

hedges_g <- function(x_noa, x_oa) {
  n1 <- length(x_noa); n0 <- length(x_oa)
  sp <- sqrt(((n1 - 1) * var(x_noa) + (n0 - 1) * var(x_oa)) / (n1 + n0 - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  j <- 1 - 3 / (4 * (n1 + n0) - 9)
  j * (mean(x_noa) - mean(x_oa)) / sp
}

permutation_p <- function(x, group, n_perm = 100000L) {
  observed <- abs(mean(x[group == "NOA"]) - mean(x[group == "OA"]))
  n <- length(x); n_noa <- sum(group == "NOA")
  combinations <- choose(n, n_noa)
  if (is.finite(combinations) && combinations <= 250000) {
    comb <- combn(seq_len(n), n_noa)
    perm <- apply(comb, 2, function(idx) abs(mean(x[idx]) - mean(x[-idx])))
    return(list(p_value = mean(perm >= observed), method = "exact label permutation"))
  }
  perm <- replicate(n_perm, {
    idx <- sample.int(n, n_noa)
    abs(mean(x[idx]) - mean(x[-idx]))
  })
  list(p_value = (sum(perm >= observed) + 1) / (n_perm + 1), method = paste0(n_perm, "-draw label permutation"))
}

bootstrap_g_ci <- function(x_noa, x_oa, b = 10000L) {
  vals <- replicate(b, hedges_g(sample(x_noa, replace = TRUE), sample(x_oa, replace = TRUE)))
  quantile(vals[is.finite(vals)], c(0.025, 0.975), names = FALSE, na.rm = TRUE)
}

group_gse145467 <- function(pd) {
  txt <- tolower(apply(pd, 1, paste, collapse = " | "))
  out <- ifelse(grepl("impaired spermatogen", txt), "NOA",
                ifelse(grepl("normal spermatogen", txt), "OA", NA_character_))
  if (sum(out == "NOA") != 10 || sum(out == "OA") != 10) {
    stop("GSE145467 phenotype mapping did not recover the expected 10 NOA and 10 OA samples.")
  }
  out
}

group_gse9210 <- function(pd) {
  txt <- tolower(apply(pd, 1, paste, collapse = " | "))
  out <- ifelse(grepl("non.?obstructive|noa", txt), "NOA",
                ifelse(grepl("obstructive|\\boa\\b", txt), "OA", NA_character_))
  if (sum(out == "NOA") != 47 || sum(out == "OA") != 11) {
    stop("GSE9210 phenotype mapping did not recover the expected 47 NOA and 11 OA samples. Inspect exported metadata before continuing.")
  }
  out
}

get_eset <- function(accession) {
  x <- GEOquery::getGEO(accession, GSEMatrix = TRUE, AnnotGPL = TRUE)
  if (length(x) != 1) stop(accession, " returned ", length(x), " expression sets.")
  x[[1]]
}

score_cohort <- function(accession, group_fun) {
  eset <- get_eset(accession)
  mat <- collapse_to_genes(eset)
  signature_gene_map <- rbindlist(lapply(names(fixed_sets), function(nm) {
    data.table(
      accession = accession,
      top_markers_per_celltype = top_markers_per_celltype,
      signature = nm,
      gene = fixed_sets[[nm]],
      present_on_platform = fixed_sets[[nm]] %in% rownames(mat)
    )
  }))
  fwrite(signature_gene_map, file.path("results/tables", paste0(accession, "_signature_gene_mapping_preflight.csv")))
  group <- group_fun(pData(eset))
  if (anyNA(group)) stop(accession, " contains unmapped phenotype labels.")
  metadata <- as.data.table(pData(eset), keep.rownames = "sample")
  metadata[, group := factor(group, levels = c("OA", "NOA"))]
  metadata[, accession := accession]
  metadata[, raw_group_mapping := as.character(group)]

  germline <- rank_score(mat, fixed_sets$Germline)
  somatic <- rank_score(mat, fixed_sets$Somatic_stromal_immune)
  scores <- metadata[, .(sample, accession, group, title)]
  scores[, Germline_rank_score := germline]
  scores[, Somatic_stromal_immune_rank_score := somatic]
  scores[, Remodeling_rank_score := Somatic_stromal_immune_rank_score - Germline_rank_score]

  coverage <- rbindlist(lapply(names(fixed_sets), function(nm) {
    data.table(
      accession = accession,
      top_markers_per_celltype = top_markers_per_celltype,
      signature = nm,
      n_fixed_genes = length(fixed_sets[[nm]]),
      n_genes_present = length(intersect(fixed_sets[[nm]], rownames(mat))),
      coverage = length(intersect(fixed_sets[[nm]], rownames(mat))) / length(fixed_sets[[nm]])
    )
  }))
  list(metadata = metadata, scores = scores, coverage = coverage)
}

cohorts <- list(
  GSE145467 = score_cohort("GSE145467", group_gse145467),
  GSE9210 = score_cohort("GSE9210", group_gse9210)
)

metadata_all <- rbindlist(lapply(cohorts, `[[`, "metadata"), fill = TRUE)
scores_all <- rbindlist(lapply(cohorts, `[[`, "scores"), fill = TRUE)
coverage_all <- rbindlist(lapply(cohorts, `[[`, "coverage"), fill = TRUE)
fwrite(coverage_all, "results/tables/GSE145467_GSE9210_signature_coverage_preflight.csv")
message(paste(capture.output(print(coverage_all)), collapse = "\n"))
if (any(coverage_all$coverage < 0.80)) stop("A prespecified signature has <80% gene coverage in an external cohort.")

score_cols <- c("Germline_rank_score", "Somatic_stromal_immune_rank_score", "Remodeling_rank_score")
effects <- rbindlist(lapply(unique(scores_all$accession), function(acc) {
  dt <- scores_all[accession == acc]
  rbindlist(lapply(score_cols, function(score) {
    x_noa <- dt[group == "NOA", get(score)]
    x_oa <- dt[group == "OA", get(score)]
    pp <- permutation_p(dt[[score]], as.character(dt$group))
    ci <- bootstrap_g_ci(x_noa, x_oa)
    data.table(
      accession = acc,
      score = score,
      n_NOA = length(x_noa),
      n_OA = length(x_oa),
      mean_NOA = mean(x_noa),
      mean_OA = mean(x_oa),
      delta_NOA_minus_OA = mean(x_noa) - mean(x_oa),
      hedges_g_NOA_minus_OA = hedges_g(x_noa, x_oa),
      g_ci_low = ci[1],
      g_ci_high = ci[2],
      permutation_p = pp$p_value,
      permutation_method = pp$method
    )
  }))
}))
effects[, FDR_within_cohort := p.adjust(permutation_p, method = "BH"), by = accession]

fwrite(metadata_all, "results/tables/GSE145467_GSE9210_sample_metadata.csv")
fwrite(scores_all, "results/tables/GSE145467_GSE9210_fixed_signature_scores.csv")
fwrite(coverage_all, "results/tables/GSE145467_GSE9210_signature_coverage.csv")
fwrite(effects, "results/tables/GSE145467_GSE9210_external_signature_effects.csv")

figure_scores <- copy(scores_all)
figure_scores[, cohort_label := fifelse(accession == "GSE145467", "GSE145467 (10 OA, 10 NOA)", "GSE9210 (11 OA, 47 NOA)")]
figure_long <- melt(
  figure_scores,
  id.vars = c("sample", "accession", "cohort_label", "group"),
  measure.vars = score_cols,
  variable.name = "score",
  value.name = "value"
)
figure_long[, score := factor(score,
  levels = score_cols,
  labels = c("Germline", "Stromal/macrophage", "Tissue-state")
)]

palette <- c(OA = "#6E6E6E", NOA = "#2C7FB8")
figure_plot <- ggplot(figure_long, aes(x = group, y = value, colour = group)) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, alpha = 0.10, linewidth = 0.38, width = 0.48) +
  geom_jitter(width = 0.08, height = 0, size = 1.55, alpha = 0.82) +
  facet_grid(score ~ cohort_label, scales = "free_y", switch = "y") +
  scale_colour_manual(values = palette) +
  scale_fill_manual(values = palette) +
  labs(x = NULL, y = "Rank-based score") +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.x = element_text(face = "bold", size = 6.5, margin = margin(b = 2.5)),
    strip.text.y.left = element_text(face = "bold", size = 5.9, angle = 0, margin = margin(r = 1.5)),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    axis.text = element_text(size = 6),
    axis.title = element_text(size = 6.5),
    panel.spacing = unit(6, "pt"),
    panel.spacing.x = unit(4, "pt")
  )

save_figure <- function(plot, base, width_mm = 183, height_mm = 125) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  svglite::svglite(paste0(base, ".svg"), width = w, height = h)
  print(plot); dev.off()
  grDevices::cairo_pdf(paste0(base, ".pdf"), width = w, height = h, family = "Arial")
  print(plot); dev.off()
  ragg::agg_tiff(paste0(base, ".tiff"), width = w, height = h, units = "in", res = 600, compression = "lzw")
  print(plot); dev.off()
}
save_figure(figure_plot, "results/figures/Figure_external_OA_validation", height_mm = 118)

message("External OA validation completed: ", Sys.time())
