import csv
import gzip
import shutil
from pathlib import Path

import pandas as pd


RAW_DIR = Path("data/raw/GSE149512")
META_PATH = Path("results/tables/GSE149512_metadata.csv")
OUT_DIR = Path("data/processed/GSE149512_sparse")
LOG_PATH = Path("logs/03_convert_gse149512_to_sparse.log")


def make_unique(values):
    seen = {}
    out = []
    for value in values:
        value = str(value)
        if value not in seen:
            seen[value] = 0
            out.append(value)
        else:
            seen[value] += 1
            out.append(f"{value}.{seen[value]}")
    return out


def selected_samples(meta):
    # Primary disease contrast: adult normal spermatogenesis versus NOA.
    adult_normal = (meta["group"] == "Normal") & meta["subtype"].str.contains("Adult", case=False, na=False)
    noa = meta["group"] == "NOA"
    selected = meta[adult_normal | noa].copy()
    selected["analysis_set"] = "adult_normal_vs_noa"
    return selected


def convert_one(path, out_dir, log):
    sample = path.name.split("_")[0]
    sample_dir = out_dir / sample
    sample_dir.mkdir(parents=True, exist_ok=True)
    mtx_path = sample_dir / "matrix.mtx"
    features_path = sample_dir / "features.tsv"
    barcodes_path = sample_dir / "barcodes.tsv"
    complete_flag = sample_dir / ".complete"
    if complete_flag.exists() and mtx_path.exists() and features_path.exists() and barcodes_path.exists():
        log.write(f"Skipping completed {sample}\n")
        return {
            "sample": sample,
            "mtx": str(mtx_path),
            "features": str(features_path),
            "barcodes": str(barcodes_path),
            "status": "skipped_existing",
        }

    body_path = sample_dir / "matrix_body.tmp"
    genes = []
    nnz = 0
    n_cells = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as fh, open(body_path, "w", encoding="utf-8", newline="\n") as body:
        reader = csv.reader(fh)
        header = next(reader)
        barcodes = [x.strip().strip('"') for x in header[1:]]
        n_cells = len(barcodes)
        with open(barcodes_path, "w", encoding="utf-8", newline="\n") as bf:
            for bc in barcodes:
                bf.write(f"{bc}\n")
        for gene_idx, row in enumerate(reader, start=1):
            if not row:
                continue
            gene = row[0].strip().strip('"')
            genes.append(gene)
            for cell_idx, raw in enumerate(row[1:], start=1):
                if raw and raw != "0":
                    try:
                        val = float(raw)
                    except ValueError:
                        continue
                    if val != 0:
                        if val.is_integer():
                            body.write(f"{gene_idx} {cell_idx} {int(val)}\n")
                        else:
                            body.write(f"{gene_idx} {cell_idx} {val:g}\n")
                        nnz += 1
            if gene_idx % 5000 == 0:
                log.write(f"  {sample}: {gene_idx} genes, {nnz} nonzero entries\n")
                log.flush()

    unique_genes = make_unique(genes)
    with open(features_path, "w", encoding="utf-8", newline="\n") as ff:
        for gene, unique_gene in zip(genes, unique_genes):
            ff.write(f"{unique_gene}\t{gene}\n")

    with open(mtx_path, "w", encoding="utf-8", newline="\n") as mf:
        mf.write("%%MatrixMarket matrix coordinate integer general\n")
        mf.write(f"{len(genes)} {n_cells} {nnz}\n")
        with open(body_path, "r", encoding="utf-8") as body:
            shutil.copyfileobj(body, mf)
    body_path.unlink(missing_ok=True)
    complete_flag.write_text("ok\n", encoding="utf-8")
    log.write(f"Completed {sample}: genes={len(genes)}, cells={n_cells}, nnz={nnz}\n")
    log.flush()
    return {
        "sample": sample,
        "mtx": str(mtx_path),
        "features": str(features_path),
        "barcodes": str(barcodes_path),
        "status": "converted",
        "genes": len(genes),
        "cells": n_cells,
        "nnz": nnz,
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(META_PATH)
    sel = selected_samples(meta)
    sel.to_csv(OUT_DIR / "selected_samples.csv", index=False)
    raw_by_sample = {p.name.split("_")[0]: p for p in RAW_DIR.glob("GSM*_LZ*matrix.csv.gz")}
    rows = []
    with open(LOG_PATH, "w", encoding="utf-8") as log:
        log.write(f"Selected {len(sel)} samples for adult-normal-vs-NOA scRNA analysis\n")
        for _, rec in sel.iterrows():
            sample = rec["sample"]
            path = raw_by_sample.get(sample)
            if path is None:
                log.write(f"Missing raw matrix for {sample}\n")
                rows.append({"sample": sample, "status": "missing_raw"})
                continue
            log.write(f"Converting {sample}: {rec['title']} ({rec['group']}, {rec['subtype']})\n")
            log.flush()
            rows.append(convert_one(path, OUT_DIR, log))
            pd.DataFrame(rows).to_csv(OUT_DIR / "conversion_manifest.partial.csv", index=False)
    manifest = pd.DataFrame(rows)
    manifest.to_csv(OUT_DIR / "conversion_manifest.csv", index=False)


if __name__ == "__main__":
    main()
