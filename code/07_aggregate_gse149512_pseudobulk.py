from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse


SPARSE_DIR = Path("data/processed/GSE149512_sparse")
OUT_DIR = Path("data/processed/GSE149512_pseudobulk")
TABLE_DIR = Path("results/tables")
LOG = Path("logs/07_aggregate_gse149512_pseudobulk.log")


def read_lines(path):
    return [line.rstrip("\n").split("\t")[0] for line in open(path, encoding="utf-8")]


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(SPARSE_DIR / "conversion_manifest.csv")
    meta = pd.read_csv(TABLE_DIR / "GSE149512_cell_metadata_v1.csv")
    meta["cell_id"] = meta["cell_id"].astype(str)
    groups = []
    all_counts = {}
    feature_ref = None

    with open(LOG, "w", encoding="utf-8") as log:
        for _, rec in manifest.iterrows():
            sample = rec["sample"]
            sample_dir = SPARSE_DIR / sample
            log.write(f"Reading {sample}\n")
            log.flush()
            genes = read_lines(sample_dir / "features.tsv")
            barcodes = read_lines(sample_dir / "barcodes.tsv")
            cell_ids = [f"{sample}_{bc}" for bc in barcodes]
            if feature_ref is None:
                feature_ref = genes
                pd.Series(feature_ref).to_csv(OUT_DIR / "features.csv", index=False, header=["gene"])
            elif genes != feature_ref:
                raise RuntimeError(f"Feature order differs for {sample}")

            mat = mmread(sample_dir / "matrix.mtx").tocsc()
            smeta = meta.loc[meta["sample"] == sample].copy()
            cell_to_col = {cid: i for i, cid in enumerate(cell_ids)}
            smeta["col_index"] = smeta["cell_id"].map(cell_to_col)
            smeta = smeta.dropna(subset=["col_index"])
            smeta["col_index"] = smeta["col_index"].astype(int)

            for cell_type, sub in smeta.groupby("marker_supported_cell_type"):
                cols = sub["col_index"].to_numpy()
                if len(cols) == 0:
                    continue
                vec = np.asarray(mat[:, cols].sum(axis=1)).ravel().astype(np.float64)
                pseudo_id = f"{sample}__{cell_type}"
                all_counts[pseudo_id] = vec
                groups.append(
                    {
                        "pseudo_id": pseudo_id,
                        "sample": sample,
                        "group": sub["group"].iloc[0],
                        "subtype": sub["subtype"].iloc[0],
                        "cell_type": cell_type,
                        "n_cells": len(cols),
                        "total_counts": float(vec.sum()),
                    }
                )
            log.write(f"Completed {sample}: {len(smeta)} QC cells aggregated\n")
            log.flush()

    counts = pd.DataFrame(all_counts, index=feature_ref)
    counts.index.name = "gene"
    counts.to_csv(OUT_DIR / "pseudobulk_counts_all_celltypes.csv.gz", compression="gzip")
    pdata = pd.DataFrame(groups)
    pdata.to_csv(OUT_DIR / "pseudobulk_metadata.csv", index=False)
    pdata.to_csv(TABLE_DIR / "GSE149512_pseudobulk_metadata.csv", index=False)

    for cell_type, sub in pdata.groupby("cell_type"):
        cols = sub["pseudo_id"].tolist()
        safe = cell_type.replace("/", "_").replace(" ", "_")
        counts[cols].to_csv(OUT_DIR / f"counts_{safe}.csv.gz", compression="gzip")
        sub.to_csv(OUT_DIR / f"metadata_{safe}.csv", index=False)


if __name__ == "__main__":
    main()
