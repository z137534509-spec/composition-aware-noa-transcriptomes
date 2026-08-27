import csv
import gzip
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd


RAW_DIR = Path("data/raw/GSE149512")
OUT_DIR = Path("results/tables")
LOG_DIR = Path("logs")
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)
FULL_QC = os.getenv("FULL_QC", "0") == "1"


SIGNATURES = {
    "Sertoli_support": ["SOX9", "AMH", "FSHR", "CLDN11", "WT1", "GATA4", "VIM", "FATE1", "GJA1", "KITLG", "GDNF", "CYP26B1"],
    "Germ_cell_meiosis": ["DDX4", "DAZL", "SYCP1", "SYCP3", "SPO11", "STRA8", "DMC1", "REC8", "TEX101", "ACR", "PRM1", "PRM2", "TNP1", "PIWIL1", "PIWIL2"],
    "Mito_OXPHOS": ["NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFB3", "NDUFB5", "NDUFS1", "NDUFS2", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5MC2"],
    "Stress_senescence": ["CDKN1A", "CDKN2A", "TP53", "SERPINE1", "GADD45A", "GADD45B", "DDIT3", "ATF3", "JUN", "FOS", "HMOX1", "SOD2"],
    "BTB_niche": ["CLDN11", "TJP1", "OCLN", "GJA1", "ITGA6", "ITGB1", "LAMA5", "COL4A1", "COL4A2", "KITLG", "GDNF", "DHH"],
}


def parse_geo_metadata(paths):
    records = []
    for path in paths:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            rows = [line.rstrip("\n").split("\t") for line in fh if line.startswith("!Sample_")]
        buckets = {}
        for row in rows:
            key = row[0].lstrip("!")
            vals = [x.strip('"') for x in row[1:]]
            buckets.setdefault(key, []).append(vals)
        if "Sample_geo_accession" not in buckets:
            continue
        accessions = buckets["Sample_geo_accession"][0]
        titles = buckets.get("Sample_title", [[""] * len(accessions)])[0]
        char_rows = buckets.get("Sample_characteristics_ch1", [])
        for i, acc in enumerate(accessions):
            rec = {"sample": acc, "title": titles[i]}
            for j, vals in enumerate(char_rows, start=1):
                if i < len(vals):
                    rec[f"characteristics_{j}"] = vals[i]
            records.append(rec)
    meta = pd.DataFrame(records).drop_duplicates("sample")
    if meta.empty:
        return meta
    meta["lz_id"] = meta["title"].str.extract(r"^(LZ\d+)")
    meta["subtype"] = meta["title"].str.extract(r"\((.*?)\)")
    meta["disease_state"] = ""
    for col in [c for c in meta.columns if c.startswith("characteristics_")]:
        meta["disease_state"] = np.where(
            meta[col].str.contains("disease state:", case=False, na=False),
            meta[col].str.replace(r".*disease state:\s*", "", case=False, regex=True),
            meta["disease_state"],
        )
    meta["subtype"] = meta["subtype"].fillna(meta["title"].str.replace(r"^LZ\d+\s*", "", regex=True))
    normal_by_title = meta["subtype"].str.contains(r"Adult|yo", case=False, na=False)
    noa_by_title = meta["subtype"].str.contains(r"KS|iNOA|AZFa", case=False, na=False)
    meta["group"] = np.select(
        [normal_by_title, noa_by_title, meta["disease_state"].str.contains("normal", case=False, na=False)],
        ["Normal", "NOA", "Normal"],
        default="NOA",
    )
    return meta


def quantile_summary(values):
    return {
        "median": float(np.nanmedian(values)),
        "q25": float(np.nanpercentile(values, 25)),
        "q75": float(np.nanpercentile(values, 75)),
    }


def scan_matrix(path, meta_row):
    sample = path.name.split("_")[0]
    log_lines = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        cells = header[1:]
        n_cells = len(cells)
        total_counts = np.zeros(n_cells, dtype=np.float64)
        detected_genes = np.zeros(n_cells, dtype=np.int32)
        mito_counts = np.zeros(n_cells, dtype=np.float64)
        module_counts = {name: np.zeros(n_cells, dtype=np.float64) for name in SIGNATURES}
        module_genes_found = {name: set() for name in SIGNATURES}
        n_genes = 0
        for row in reader:
            if not row:
                continue
            gene = row[0].strip().strip('"')
            n_genes += 1
            is_marker = any(gene in genes for genes in SIGNATURES.values())
            is_mito = gene.upper().startswith("MT-")
            if FULL_QC or is_marker or is_mito:
                vals = np.fromiter((float(x) if x else 0.0 for x in row[1:]), dtype=np.float64, count=n_cells)
                if FULL_QC:
                    total_counts += vals
                    detected_genes += vals > 0
                if is_mito:
                    mito_counts += vals
                if is_marker:
                    for module, genes in SIGNATURES.items():
                        if gene in genes:
                            module_counts[module] += vals
                            module_genes_found[module].add(gene)
        pct_mito = np.divide(mito_counts, total_counts, out=np.zeros_like(mito_counts), where=total_counts > 0) * 100
    rec = {
        "sample": sample,
        "file": path.name,
        "title": meta_row.get("title", ""),
        "group": meta_row.get("group", ""),
        "subtype": meta_row.get("subtype", ""),
        "disease_state": meta_row.get("disease_state", ""),
        "n_cells": n_cells,
        "n_genes_rows": n_genes,
        "scan_mode": "full_qc" if FULL_QC else "fast_marker",
        "median_umi": quantile_summary(total_counts)["median"] if FULL_QC else np.nan,
        "q25_umi": quantile_summary(total_counts)["q25"] if FULL_QC else np.nan,
        "q75_umi": quantile_summary(total_counts)["q75"] if FULL_QC else np.nan,
        "median_detected_genes": quantile_summary(detected_genes)["median"] if FULL_QC else np.nan,
        "q25_detected_genes": quantile_summary(detected_genes)["q25"] if FULL_QC else np.nan,
        "q75_detected_genes": quantile_summary(detected_genes)["q75"] if FULL_QC else np.nan,
        "median_pct_mito": quantile_summary(pct_mito)["median"] if FULL_QC else np.nan,
        "pct_cells_mito_gt20": float(np.mean(pct_mito > 20) * 100) if FULL_QC else np.nan,
    }
    for module, counts in module_counts.items():
        rec[f"{module}_genes_found"] = len(module_genes_found[module])
        rec[f"{module}_positive_pct"] = float(np.mean(counts > 0) * 100)
        rec[f"{module}_mean_counts_per_cell"] = float(np.mean(counts))
        rec[f"{module}_mean_counts_per_10k_umi"] = float(np.mean(np.divide(counts, total_counts, out=np.zeros_like(counts), where=total_counts > 0) * 10000)) if FULL_QC else np.nan
    return rec


def main():
    meta = parse_geo_metadata([
        Path("data/raw/GSE149512-GPL24676_series_matrix.txt.gz"),
        Path("data/raw/GSE149512-GPL27644_series_matrix.txt.gz"),
    ])
    meta.to_csv(OUT_DIR / "GSE149512_metadata.csv", index=False)
    meta_by_sample = meta.set_index("sample").to_dict(orient="index") if not meta.empty else {}
    files = sorted(RAW_DIR.glob("GSM*_LZ*matrix.csv.gz"))
    rows = []
    checkpoint = OUT_DIR / "GSE149512_scrna_feasibility_summary.partial.csv"
    done = set()
    if checkpoint.exists():
        old = pd.read_csv(checkpoint)
        rows.extend(old.to_dict(orient="records"))
        done = set(old["sample"].astype(str))
    with open(LOG_DIR / "02_scrna_feasibility_scan.log", "w", encoding="utf-8") as log:
        log.write(f"Found {len(files)} GSE149512 sample matrices; mode={'full_qc' if FULL_QC else 'fast_marker'}\n")
        for path in files:
            sample = path.name.split("_")[0]
            if sample in done:
                log.write(f"Skipping completed {path.name}\n")
                continue
            log.write(f"Scanning {path.name}\n")
            log.flush()
            rows.append(scan_matrix(path, meta_by_sample.get(sample, {})))
            pd.DataFrame(rows).to_csv(checkpoint, index=False)
    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "GSE149512_scrna_feasibility_summary.csv", index=False)
    group_summary = out.groupby(["group", "subtype"], dropna=False).agg(
        samples=("sample", "count"),
        cells=("n_cells", "sum"),
        median_umi=("median_umi", "median"),
        median_detected_genes=("median_detected_genes", "median"),
        median_pct_mito=("median_pct_mito", "median"),
        sertoli_positive_pct=("Sertoli_support_positive_pct", "median"),
        germ_positive_pct=("Germ_cell_meiosis_positive_pct", "median"),
        stress_positive_pct=("Stress_senescence_positive_pct", "median"),
    ).reset_index()
    group_summary.to_csv(OUT_DIR / "GSE149512_scrna_group_summary.csv", index=False)


if __name__ == "__main__":
    main()
