from pathlib import Path

import pandas as pd
from scipy.stats import mannwhitneyu


OUT = Path("results/tables")
comp = pd.read_csv(OUT / "GSE149512_celltype_composition_by_sample.csv")

piv = comp.pivot_table(
    index=["sample", "title", "group", "subtype"],
    columns="marker_supported_cell_type",
    values="fraction",
    fill_value=0,
).reset_index()
piv.to_csv(OUT / "GSE149512_celltype_composition_wide_by_sample.csv", index=False)

cell_types = [c for c in piv.columns if c not in ["sample", "title", "group", "subtype"]]
rows = []
for ct in cell_types:
    normal = piv.loc[piv["group"] == "Normal", ct]
    noa = piv.loc[piv["group"] == "NOA", ct]
    try:
        p = mannwhitneyu(noa, normal, alternative="two-sided").pvalue
    except ValueError:
        p = float("nan")
    rows.append(
        {
            "cell_type": ct,
            "mean_fraction_normal": normal.mean(),
            "mean_fraction_noa": noa.mean(),
            "median_fraction_normal": normal.median(),
            "median_fraction_noa": noa.median(),
            "delta_noa_minus_normal": noa.mean() - normal.mean(),
            "mannwhitney_p": p,
            "n_normal_samples": len(normal),
            "n_noa_samples": len(noa),
        }
    )

summary = pd.DataFrame(rows).sort_values("delta_noa_minus_normal")
summary.to_csv(OUT / "GSE149512_celltype_composition_group_comparison.csv", index=False)

major = summary.loc[
    summary["cell_type"].isin(["Spermatid", "Spermatocyte", "Spermatogonia", "Sertoli", "Myoid_Stromal", "Macrophage", "Endothelial"])
].copy()
major.to_csv(OUT / "GSE149512_major_celltype_composition_group_comparison.csv", index=False)

