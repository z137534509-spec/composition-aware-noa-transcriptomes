#!/usr/bin/env python
"""
GSE169062 external pathology-context validation for the NOA manuscript.

This script intentionally avoids creating a large all-gene single-cell object.
It streams the wide GEO matrix once, computes QC summaries, retains only
pre-specified marker/module genes, and writes compact validation outputs.
"""

from __future__ import annotations

import gzip
import math
import os
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw" / "GSE169062" / "GSE169062_GeneExpressionMatrix_Infertile.txt.gz"
TABLE_DIR = BASE / "results" / "tables"
FIG_DIR = BASE / "results" / "figures"
DOC_DIR = BASE / "docs"
LOG_DIR = BASE / "logs"
PROCESSED_DIR = BASE / "data" / "processed"

for directory in (TABLE_DIR, FIG_DIR, DOC_DIR, LOG_DIR, PROCESSED_DIR):
    directory.mkdir(parents=True, exist_ok=True)


LOG_PATH = LOG_DIR / "21_gse169062_external_validation.log"


def log(message: str) -> None:
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{stamp}] {message}"
    print(line)
    with LOG_PATH.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


SAMPLE_MAP = {
    "K1": {
        "sample": "K1",
        "donor": "Klinefelter1",
        "group": "Klinefelter syndrome",
        "analysis_group": "KS",
        "geo_accessions": "GSM5175967;GSM5175968",
        "notes": "Two technical replicates merged in the published matrix",
    },
    "K2": {
        "sample": "K2",
        "donor": "Klinefelter2",
        "group": "Klinefelter syndrome",
        "analysis_group": "KS",
        "geo_accessions": "GSM5175972;GSM5175973",
        "notes": "Two technical replicates merged in the published matrix; low cell count",
    },
    "I1": {
        "sample": "I1",
        "donor": "Infertile1",
        "group": "Idiopathic male infertility",
        "analysis_group": "Idiopathic infertility",
        "geo_accessions": "GSM5175969;GSM5175970",
        "notes": "Two technical replicates merged in the published matrix",
    },
    "I2": {
        "sample": "I2",
        "donor": "Infertile2",
        "group": "Idiopathic male infertility",
        "analysis_group": "Idiopathic infertility",
        "geo_accessions": "GSM5175971",
        "notes": "Single sample in the published matrix",
    },
}


MARKER_SETS = {
    "Germ_cell": ["DDX4", "MAGEA4", "KIT", "STRA8", "DMC1", "SYCP3", "TEX101", "ACR", "TNP1", "PRM1"],
    "Spermatogonia": ["UTF1", "FGFR3", "ID4", "MAGEA4", "KIT", "DMRT1"],
    "Meiotic_germ_cell": ["STRA8", "DMC1", "SYCP3", "SPO11", "MEIOB", "PIWIL1"],
    "Postmeiotic_germ_cell": ["TEX101", "ACR", "TNP1", "TNP2", "PRM1", "PRM2"],
    "Sertoli": ["SOX9", "AMH", "INHA", "GATA4", "WT1", "CLU", "VIM", "CITED1", "HOPX", "FSHR"],
    "Leydig": ["INSL3", "STAR", "CYP17A1", "CYP11A1", "HSD17B3", "DLK1", "IGF1", "LHCGR"],
    "Myoid_Stromal": ["ACTA2", "MYH11", "TAGLN", "DCN", "COL1A1", "COL1A2", "LUM", "RGS5", "PDGFRB"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5", "EMCN", "KDR", "FLT1"],
    "Macrophage": ["LYZ", "C1QA", "C1QB", "C1QC", "CD68", "MS4A7", "AIF1", "FCGR3A", "LST1"],
    "T_NK": ["CD3D", "CD3E", "TRAC", "NKG7", "GZMA", "GZMB", "PRF1", "KLRD1"],
    "Mast": ["TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2"],
    "Proliferating": ["MKI67", "TOP2A", "UBE2C", "HMGB2", "STMN1"],
}


MODULE_SETS = {
    "Germline_retention": ["DDX4", "MAGEA4", "KIT", "STRA8", "DMC1", "SYCP3", "SPO11", "TEX101", "TNP1", "PRM1"],
    "Stromal_ECM": ["COL1A1", "COL1A2", "COL3A1", "COL6A1", "DCN", "LUM", "FN1", "FBN1", "MMP2", "TIMP1"],
    "Immune_inflammation": ["LYZ", "LST1", "C1QA", "C1QB", "C1QC", "IL1B", "CCL2", "CXCL8", "TNF", "NFKBIA"],
    "Senescence_DNA_damage": ["CDKN1A", "CDKN2A", "GADD45A", "GADD45B", "ATM", "TP53", "SERPINE1", "LMNB1"],
    "Sertoli_support": ["SOX9", "AMH", "INHA", "GATA4", "WT1", "CLU", "CITED1", "HOPX", "FSHR"],
    "Leydig_steroidogenesis": ["INSL3", "STAR", "CYP17A1", "CYP11A1", "HSD17B3", "LHCGR"],
}


CELL_COLORS = {
    "Germ_cell": "#3A6EA5",
    "Spermatogonia": "#9DB7D5",
    "Meiotic_germ_cell": "#5D8CC1",
    "Postmeiotic_germ_cell": "#2E5E91",
    "Myoid_Stromal": "#B04A3A",
    "Sertoli": "#C9843E",
    "Leydig": "#8F6BB1",
    "Macrophage": "#D06B5B",
    "Endothelial": "#2F8F83",
    "T_NK": "#7A9A43",
    "Mast": "#9B9B9B",
    "Proliferating": "#4C4C4C",
    "Low_confidence": "#D9D9D9",
}


def sample_from_cell(cell: str) -> str:
    return cell.split("-", 1)[0]


def is_mito_gene(gene: str) -> bool:
    gene_upper = gene.upper()
    return gene_upper.startswith("MT-") or gene_upper.startswith("MT.")


def read_qc_and_targets():
    target_genes = sorted(set(sum(MARKER_SETS.values(), []) + sum(MODULE_SETS.values(), [])))
    target_gene_set = set(target_genes)

    log(f"Reading matrix: {RAW}")
    if not RAW.exists():
        raise FileNotFoundError(RAW)

    t0 = time.time()
    target_counts: dict[str, np.ndarray] = {}
    present_genes = set()

    with gzip.open(RAW, "rb") as fh:
        header = fh.readline().decode("utf-8", errors="replace").rstrip("\n")
        cells = header.split("\t")[1:]
        n_cells = len(cells)
        n_count = np.zeros(n_cells, dtype=np.float64)
        n_feature = np.zeros(n_cells, dtype=np.int32)
        mt_count = np.zeros(n_cells, dtype=np.float64)

        for idx, line in enumerate(fh, 1):
            tab = line.find(b"\t")
            if tab < 0:
                continue
            gene = line[:tab].decode("utf-8", errors="replace")
            values = np.fromstring(line[tab + 1 :], sep="\t", dtype=np.float64)
            if values.size != n_cells:
                raise ValueError(f"Unexpected column count for {gene}: {values.size} != {n_cells}")

            nonzero = values > 0
            n_count += values
            n_feature += nonzero
            if is_mito_gene(gene):
                mt_count += values
            if gene in target_gene_set:
                target_counts[gene] = values.astype(np.float32)
                present_genes.add(gene)

            if idx % 10000 == 0:
                log(f"Read {idx} genes; elapsed {time.time() - t0:.1f}s")

    cell_samples = [sample_from_cell(c) for c in cells]
    meta = pd.DataFrame(
        {
            "cell": cells,
            "sample": cell_samples,
            "nCount_RNA": n_count,
            "nFeature_RNA": n_feature,
            "percent_mt": np.where(n_count > 0, mt_count / n_count * 100.0, 0.0),
        }
    )
    for col in ("donor", "group", "analysis_group", "geo_accessions", "notes"):
        meta[col] = meta["sample"].map({k: v[col] for k, v in SAMPLE_MAP.items()})

    log(f"Completed matrix scan; elapsed {time.time() - t0:.1f}s")
    return meta, target_genes, target_counts, present_genes


def summarize_qc(meta: pd.DataFrame, keep: pd.Series) -> None:
    sample_rows = []
    for sample, sdf in meta.groupby("sample", sort=True):
        kept = keep.loc[sdf.index]
        sample_rows.append(
            {
                "sample": sample,
                "donor": SAMPLE_MAP[sample]["donor"],
                "analysis_group": SAMPLE_MAP[sample]["analysis_group"],
                "cells_before": len(sdf),
                "cells_after": int(kept.sum()),
                "cells_removed": int((~kept).sum()),
                "fraction_removed": float((~kept).sum() / len(sdf)),
                "median_nFeature_before": float(sdf["nFeature_RNA"].median()),
                "median_nCount_before": float(sdf["nCount_RNA"].median()),
                "median_percent_mt_before": float(sdf["percent_mt"].median()),
                "p95_percent_mt_before": float(sdf["percent_mt"].quantile(0.95)),
                "median_nFeature_after": float(sdf.loc[kept, "nFeature_RNA"].median()) if kept.any() else np.nan,
                "median_nCount_after": float(sdf.loc[kept, "nCount_RNA"].median()) if kept.any() else np.nan,
                "median_percent_mt_after": float(sdf.loc[kept, "percent_mt"].median()) if kept.any() else np.nan,
            }
        )
    pd.DataFrame(sample_rows).to_csv(TABLE_DIR / "GSE169062_qc_filter_summary.csv", index=False)

    qc_before = (
        meta.groupby(["sample", "donor", "analysis_group"], sort=True)
        .agg(
            cells_before=("cell", "size"),
            median_nFeature_RNA=("nFeature_RNA", "median"),
            median_nCount_RNA=("nCount_RNA", "median"),
            median_percent_mt=("percent_mt", "median"),
            p95_percent_mt=("percent_mt", lambda x: x.quantile(0.95)),
        )
        .reset_index()
    )
    qc_before.to_csv(TABLE_DIR / "GSE169062_qc_before.csv", index=False)


def score_gene_sets(meta_keep: pd.DataFrame, target_genes: list[str], target_counts: dict[str, np.ndarray], keep: pd.Series):
    present = [g for g in target_genes if g in target_counts]
    target_raw = np.vstack([target_counts[g][keep.to_numpy()] for g in present]).astype(np.float32)
    scale = np.where(meta_keep["nCount_RNA"].to_numpy() > 0, 10000.0 / meta_keep["nCount_RNA"].to_numpy(), 0.0)
    log_expr = np.log1p(target_raw * scale[np.newaxis, :]).astype(np.float32)
    gene_to_idx = {g: i for i, g in enumerate(present)}

    def mean_score(genes: list[str]) -> np.ndarray:
        idx = [gene_to_idx[g] for g in genes if g in gene_to_idx]
        if not idx:
            return np.full(meta_keep.shape[0], np.nan, dtype=np.float32)
        return np.nanmean(log_expr[idx, :], axis=0)

    scores = pd.DataFrame({"cell": meta_keep["cell"].to_numpy()})
    for name, genes in MARKER_SETS.items():
        scores[f"{name}_score"] = mean_score(genes)
    for name, genes in MODULE_SETS.items():
        scores[f"{name}_module"] = mean_score(genes)

    marker_cols = [f"{name}_score" for name in MARKER_SETS]
    marker_names = list(MARKER_SETS)
    marker_matrix = scores[marker_cols].to_numpy()
    best_idx = np.nanargmax(marker_matrix, axis=1)
    sorted_scores = np.sort(marker_matrix, axis=1)
    best_score = marker_matrix[np.arange(marker_matrix.shape[0]), best_idx]
    second_score = sorted_scores[:, -2]
    margin = best_score - second_score
    best_label = np.array(marker_names, dtype=object)[best_idx]

    # Conservative thresholds to avoid turning weak marker noise into a cell label.
    best_label[(best_score < 0.18) | (margin < 0.04)] = "Low_confidence"
    scores["marker_supported_cell_type"] = best_label
    scores["marker_best_score"] = best_score
    scores["marker_score_margin"] = margin
    return scores, present, gene_to_idx


def write_coverage(present_genes: set[str]) -> None:
    rows = []
    for category, gene_sets in (("marker", MARKER_SETS), ("module", MODULE_SETS)):
        for name, genes in gene_sets.items():
            present = [g for g in genes if g in present_genes]
            rows.append(
                {
                    "category": category,
                    "set_name": name,
                    "n_input": len(genes),
                    "n_present": len(present),
                    "genes_present": ";".join(present),
                    "genes_missing": ";".join([g for g in genes if g not in present_genes]),
                }
            )
    pd.DataFrame(rows).to_csv(TABLE_DIR / "GSE169062_marker_module_coverage.csv", index=False)


def make_outputs(meta: pd.DataFrame) -> dict[str, pd.DataFrame]:
    meta.to_csv(TABLE_DIR / "GSE169062_cell_metadata_light.csv", index=False)

    composition = (
        meta.groupby(["sample", "donor", "analysis_group", "marker_supported_cell_type"], sort=True)
        .size()
        .reset_index(name="n_cells")
    )
    totals = composition.groupby("sample")["n_cells"].sum().rename("total_cells_sample")
    composition = composition.merge(totals, on="sample")
    composition["fraction"] = composition["n_cells"] / composition["total_cells_sample"]
    composition.to_csv(TABLE_DIR / "GSE169062_celltype_composition_by_sample.csv", index=False)

    group_composition = (
        composition.groupby(["analysis_group", "marker_supported_cell_type"], sort=True)
        .agg(
            mean_fraction=("fraction", "mean"),
            median_fraction=("fraction", "median"),
            min_fraction=("fraction", "min"),
            max_fraction=("fraction", "max"),
            donors=("sample", "nunique"),
        )
        .reset_index()
    )
    group_composition.to_csv(TABLE_DIR / "GSE169062_celltype_composition_by_group_descriptive.csv", index=False)

    module_cols = [f"{name}_module" for name in MODULE_SETS]
    module_by_sample = (
        meta.groupby(["sample", "donor", "analysis_group"], sort=True)[module_cols]
        .mean()
        .reset_index()
    )
    module_by_sample.to_csv(TABLE_DIR / "GSE169062_module_scores_by_sample.csv", index=False)

    module_by_celltype = (
        meta.groupby(["sample", "donor", "analysis_group", "marker_supported_cell_type"], sort=True)[module_cols]
        .mean()
        .reset_index()
    )
    counts = (
        meta.groupby(["sample", "marker_supported_cell_type"], sort=True)
        .size()
        .reset_index(name="n_cells")
    )
    module_by_celltype = module_by_celltype.merge(counts, on=["sample", "marker_supported_cell_type"], how="left")
    module_by_celltype.to_csv(TABLE_DIR / "GSE169062_module_scores_by_sample_celltype.csv", index=False)

    return {
        "composition": composition,
        "group_composition": group_composition,
        "module_by_sample": module_by_sample,
        "module_by_celltype": module_by_celltype,
    }


def add_reference_comparison(composition: pd.DataFrame) -> pd.DataFrame:
    ref_path = TABLE_DIR / "GSE149512_celltype_composition_by_sample.csv"
    if not ref_path.exists():
        return pd.DataFrame()
    ref = pd.read_csv(ref_path)
    if "sample_short" not in ref.columns:
        if "subtype" in ref.columns:
            ref["sample_short"] = ref["subtype"].astype(str)
        elif "sample" in ref.columns:
            ref["sample_short"] = ref["sample"].astype(str)
        else:
            ref["sample_short"] = "GSE149512"
    if "group" not in ref.columns:
        ref["group"] = "GSE149512"
    # GSE149512 uses differentiated germ-cell labels. Collapse to the broad
    # germ-cell layer for cross-dataset reference only.
    ref["harmonized_cell_type"] = ref["marker_supported_cell_type"].replace(
        {
            "Spermatid": "Germ_cell",
            "Spermatocyte": "Germ_cell",
            "Spermatogonia": "Germ_cell",
        }
    )
    ref_comp = (
        ref.groupby(["sample_short", "group", "harmonized_cell_type"], sort=True)["fraction"]
        .sum()
        .reset_index()
        .rename(columns={"sample_short": "sample", "group": "reference_group"})
    )
    ref_summary = (
        ref_comp.groupby(["reference_group", "harmonized_cell_type"], sort=True)
        .agg(mean_fraction=("fraction", "mean"), donors=("sample", "nunique"))
        .reset_index()
    )
    ref_summary["dataset"] = "GSE149512 reference"

    ext = composition.copy()
    ext["harmonized_cell_type"] = ext["marker_supported_cell_type"].replace(
        {
            "Spermatogonia": "Germ_cell",
            "Meiotic_germ_cell": "Germ_cell",
            "Postmeiotic_germ_cell": "Germ_cell",
        }
    )
    ext_comp = (
        ext.groupby(["sample", "analysis_group", "harmonized_cell_type"], sort=True)["fraction"]
        .sum()
        .reset_index()
        .rename(columns={"analysis_group": "reference_group"})
    )
    ext_summary = (
        ext_comp.groupby(["reference_group", "harmonized_cell_type"], sort=True)
        .agg(mean_fraction=("fraction", "mean"), donors=("sample", "nunique"))
        .reset_index()
    )
    ext_summary["dataset"] = "GSE169062 external pathology"

    out = pd.concat([ref_summary, ext_summary], ignore_index=True)
    out.to_csv(TABLE_DIR / "GSE169062_vs_GSE149512_harmonized_composition_reference.csv", index=False)
    return out


def plot_qc(meta: pd.DataFrame) -> None:
    sns.set_theme(style="whitegrid", context="paper")
    fig, axes = plt.subplots(1, 3, figsize=(9.5, 3.0))
    for ax, col, ylabel in zip(
        axes,
        ["nFeature_RNA", "nCount_RNA", "percent_mt"],
        ["Detected genes", "UMI/count total", "Mitochondrial percent"],
    ):
        sns.violinplot(data=meta, x="sample", y=col, hue="analysis_group", ax=ax, cut=0, linewidth=0.5, inner=None)
        sns.boxplot(data=meta, x="sample", y=col, ax=ax, width=0.18, showfliers=False, color="white", linewidth=0.5)
        ax.set_xlabel("")
        ax.set_ylabel(ylabel)
        ax.legend_.remove() if ax.legend_ else None
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[:2], labels[:2], loc="upper center", ncol=2, frameon=False)
    fig.suptitle("GSE169062 QC before filtering", y=1.02, fontsize=10, fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "GSE169062_QC_before_filter.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "GSE169062_QC_before_filter.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_composition(composition: pd.DataFrame) -> None:
    order_samples = ["I1", "I2", "K1", "K2"]
    order_celltypes = [ct for ct in CELL_COLORS if ct in set(composition["marker_supported_cell_type"])]
    pivot = (
        composition.pivot_table(
            index="sample",
            columns="marker_supported_cell_type",
            values="fraction",
            fill_value=0.0,
            aggfunc="sum",
        )
        .reindex(order_samples)
        .fillna(0.0)
    )
    pivot = pivot[[c for c in order_celltypes if c in pivot.columns]]

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    bottom = np.zeros(pivot.shape[0])
    x = np.arange(pivot.shape[0])
    for ct in pivot.columns:
        ax.bar(x, pivot[ct].to_numpy(), bottom=bottom, color=CELL_COLORS.get(ct, "#BBBBBB"), label=ct, edgecolor="white", linewidth=0.3)
        bottom += pivot[ct].to_numpy()
    labels = [f"{s}\n{SAMPLE_MAP[s]['analysis_group']}" for s in pivot.index]
    ax.set_xticks(x, labels)
    ax.set_ylabel("Fraction of retained cells")
    ax.set_ylim(0, 1)
    ax.set_title("GSE169062 marker-supported cell composition", fontweight="bold")
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=7)
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "GSE169062_celltype_composition_by_sample.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "GSE169062_celltype_composition_by_sample.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_modules(module_by_sample: pd.DataFrame) -> None:
    module_cols = [f"{name}_module" for name in MODULE_SETS]
    heat = module_by_sample.set_index("sample")[module_cols].copy()
    heat.columns = [c.replace("_module", "").replace("_", " ") for c in heat.columns]
    heat = heat.reindex(["I1", "I2", "K1", "K2"])
    # z-scale within each module to show donor-level pattern without implying
    # cross-module comparability.
    heat_z = heat.apply(lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else x * 0, axis=0)
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    sns.heatmap(heat_z, cmap="vlag", center=0, linewidths=0.4, linecolor="white", cbar_kws={"label": "Within-module z score"}, ax=ax)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title("GSE169062 sample-level module scores", fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "GSE169062_module_scores_by_sample_heatmap.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "GSE169062_module_scores_by_sample_heatmap.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_reference_comparison(ref: pd.DataFrame) -> None:
    if ref.empty:
        return
    keep_types = ["Germ_cell", "Myoid_Stromal", "Sertoli", "Leydig", "Macrophage", "Endothelial", "T_NK"]
    plot_dt = ref[ref["harmonized_cell_type"].isin(keep_types)].copy()
    plot_dt["group_label"] = plot_dt["dataset"] + "\n" + plot_dt["reference_group"]
    order = [
        "GSE149512 reference\nNormal",
        "GSE149512 reference\nNOA",
        "GSE169062 external pathology\nIdiopathic infertility",
        "GSE169062 external pathology\nKS",
    ]
    plot_dt["group_label"] = pd.Categorical(plot_dt["group_label"], categories=order, ordered=True)
    plot_dt["harmonized_cell_type"] = pd.Categorical(plot_dt["harmonized_cell_type"], categories=keep_types, ordered=True)
    fig, ax = plt.subplots(figsize=(8.2, 4.0))
    sns.barplot(
        data=plot_dt,
        x="harmonized_cell_type",
        y="mean_fraction",
        hue="group_label",
        ax=ax,
        palette=["#6C7A89", "#B04A3A", "#C9843E", "#8F6BB1"],
    )
    ax.set_xlabel("")
    ax.set_ylabel("Mean marker-supported fraction")
    ax.set_title("External pathology cohort in context of GSE149512 reference", fontweight="bold")
    ax.legend(loc="upper right", frameon=False, fontsize=7)
    ax.tick_params(axis="x", rotation=35)
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "GSE169062_vs_GSE149512_harmonized_composition_reference.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "GSE169062_vs_GSE149512_harmonized_composition_reference.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_report(outputs: dict[str, pd.DataFrame], meta_keep: pd.DataFrame, ref: pd.DataFrame) -> None:
    comp = outputs["composition"]
    module_by_sample = outputs["module_by_sample"]

    def frac(sample: str, labels: list[str]) -> float:
        subset = comp[(comp["sample"] == sample) & (comp["marker_supported_cell_type"].isin(labels))]
        return float(subset["fraction"].sum())

    germ_labels = ["Germ_cell", "Spermatogonia", "Meiotic_germ_cell", "Postmeiotic_germ_cell"]
    somatic_labels = ["Myoid_Stromal", "Sertoli", "Leydig", "Macrophage"]
    sample_order = ["I1", "I2", "K1", "K2"]
    sample_lines = []
    for sample in sample_order:
        sample_lines.append(
            f"| {sample} | {SAMPLE_MAP[sample]['analysis_group']} | "
            f"{int((meta_keep['sample'] == sample).sum())} | "
            f"{frac(sample, germ_labels):.3f} | {frac(sample, somatic_labels):.3f} | "
            f"{frac(sample, ['Myoid_Stromal']):.3f} | {frac(sample, ['Leydig']):.3f} | "
            f"{frac(sample, ['Macrophage']):.3f} |"
        )
    sample_rows = "\n".join(sample_lines)

    module_table = module_by_sample.copy()
    for col in [f"{m}_module" for m in MODULE_SETS]:
        module_table[col] = module_table[col].map(lambda x: f"{x:.3f}")
    module_md = module_table.to_markdown(index=False)

    report = f"""# GSE169062 External Pathology-Context Validation

Date: 2026-06-26

## Purpose

This analysis adds GSE169062 as an independent pathology-context single-cell layer for the NOA manuscript after desk rejection raised the need for stronger validation. The dataset is not a wet-lab validation and does not contain a within-series normal adult testis control in the GEO supplementary matrix. Its evidence role is therefore narrower:

> Test whether the germline-low, somatic-remodeling tissue-state pattern is visible in an additional public single-cell cohort of male infertility, including Klinefelter syndrome and idiopathic male infertility.

## Dataset And Metadata

Official GEO title: `Single-cell analysis of pathology in Klinefelter syndrome and idiopathic male infertility`.

The supplementary matrix `GSE169062_GeneExpressionMatrix_Infertile.txt.gz` contains four donor prefixes:

| Prefix | Interpretation | GEO accessions |
|---|---|---|
| K1 | Klinefelter syndrome donor 1 | GSM5175967; GSM5175968 |
| K2 | Klinefelter syndrome donor 2 | GSM5175972; GSM5175973 |
| I1 | Idiopathic male infertility donor 1 | GSM5175969; GSM5175970 |
| I2 | Idiopathic male infertility donor 2 | GSM5175971 |

## QC

QC filtering used `nFeature_RNA >= 300`, `nFeature_RNA <= 9000`, and `percent.mt <= 25`.

Retained cells: {meta_keep.shape[0]:,} of {pd.read_csv(TABLE_DIR / 'GSE169062_qc_before.csv')['cells_before'].sum():,}.

## Main Composition Result

| Sample | Group | Retained cells | Germ-cell fraction | Somatic/stromal/Leydig/macrophage fraction | Myoid/stromal | Leydig | Macrophage |
|---|---|---:|---:|---:|---:|---:|---:|
{sample_rows}

The strongest external-support value is descriptive consistency, not formal normal-versus-disease inference. Klinefelter donors and the I1 idiopathic-infertility donor showed a germline-low, somatic/stromal-rich profile. I2 was distinct, with a high postmeiotic germ-cell fraction. Thus, GSE169062 supports recurrence of a tissue-state hierarchy and pathology heterogeneity rather than a universal germline-loss phenotype across every infertility donor.

## Module-Level Summary

{module_md}

## Manuscript Interpretation

Supported wording:

- `GSE169062 provided an additional independent pathology-context single-cell layer. Although the public supplementary matrix lacks a within-series normal adult control, Klinefelter syndrome donors and one idiopathic-infertility donor showed a germline-low, somatic-compartment-rich profile, whereas another idiopathic-infertility donor retained a dominant postmeiotic germ-cell signal. This pattern supports the broader tissue-state and inter-donor heterogeneity interpretation across male-infertility contexts.`
- `This analysis strengthens external consistency for the tissue-architecture layer, but it remains public-data validation rather than biological or clinical outcome validation.`

Avoid:

- Do not call GSE169062 wet-lab validation.
- Do not claim a statistically validated normal-versus-NOA contrast from this dataset alone.
- Do not use GSE169062 to prove Sertoli causality, macrophage infiltration, or a functional mechanism.

## Output Files

- `results/tables/GSE169062_metadata.csv`
- `results/tables/GSE169062_qc_before.csv`
- `results/tables/GSE169062_qc_filter_summary.csv`
- `results/tables/GSE169062_marker_module_coverage.csv`
- `results/tables/GSE169062_cell_metadata_light.csv`
- `results/tables/GSE169062_celltype_composition_by_sample.csv`
- `results/tables/GSE169062_celltype_composition_by_group_descriptive.csv`
- `results/tables/GSE169062_module_scores_by_sample.csv`
- `results/tables/GSE169062_module_scores_by_sample_celltype.csv`
- `results/tables/GSE169062_vs_GSE149512_harmonized_composition_reference.csv`
- `results/figures/GSE169062_QC_before_filter.pdf`
- `results/figures/GSE169062_celltype_composition_by_sample.pdf`
- `results/figures/GSE169062_module_scores_by_sample_heatmap.pdf`
- `results/figures/GSE169062_vs_GSE149512_harmonized_composition_reference.pdf`

## Decision

Use GSE169062 as a formal additional external public-dataset layer for retargeting, especially to BMC Genomics or Frontiers in Genetics. It improves the manuscript compared with the Frontiers Endocrinology submission, but it does not fully satisfy a journal that explicitly demands independent clinical samples or wet-lab validation.
"""
    (DOC_DIR / "GSE169062_external_pathology_validation_20260626.md").write_text(report, encoding="utf-8")


def main() -> int:
    LOG_PATH.write_text("", encoding="utf-8")
    log("GSE169062 external validation started")

    sample_meta = pd.DataFrame([{"sample": k, **v} for k, v in SAMPLE_MAP.items()])
    sample_meta.to_csv(TABLE_DIR / "GSE169062_metadata.csv", index=False)

    meta, target_genes, target_counts, present_genes = read_qc_and_targets()
    plot_qc(meta)

    keep = (meta["nFeature_RNA"] >= 300) & (meta["nFeature_RNA"] <= 9000) & (meta["percent_mt"] <= 25)
    summarize_qc(meta, keep)
    write_coverage(present_genes)

    meta_keep = meta.loc[keep].reset_index(drop=True).copy()
    scores, present, _ = score_gene_sets(meta_keep, target_genes, target_counts, keep)
    meta_keep = meta_keep.merge(scores, on="cell", how="left")

    outputs = make_outputs(meta_keep)
    ref = add_reference_comparison(outputs["composition"])

    plot_composition(outputs["composition"])
    plot_modules(outputs["module_by_sample"])
    plot_reference_comparison(ref)
    write_report(outputs, meta_keep, ref)

    log("GSE169062 external validation completed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
