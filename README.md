# Reproducibility materials for the R1 revision

This repository supports the revised manuscript, **“Composition-aware analysis of public testis transcriptomes identifies reproducible tissue-state signatures in nonobstructive azoospermia.”** It contains the analysis code, fixed gene sets, sample maps, processed result tables, and figure source data used for the R1 revision.

## Archived release

The R1 release is permanently archived in Zenodo: **DOI: [10.5281/zenodo.22131656](https://doi.org/10.5281/zenodo.22131656)** (version `v1.0.1-r1`).

## Revision analyses included

- `code/26_external_oa_signature_validation.R`: independent, within-cohort rank-based evaluation of fixed germline and stromal/macrophage-associated signatures, and their tissue-state score, in OA comparator cohorts GSE145467 and GSE9210.
- `code/27_revision_sensitivity_statistics.R`: GSE216907 axis-versus-disease-label collinearity analysis and patient-level GSE238078 statistics.
- `code/28_make_R1_main_figures.R`: R source for revised Figures 1, 3, and 4.
- `results/` and `figure_source_data/`: numerical outputs, fixed signatures, sample maps, and source data for the revised figures.

## Data provenance

The analyses use public GEO series GSE149512, GSE216907, GSE238078, GSE154535, GSE169062, GSE145467, and GSE9210. Publicly obtained source expression files are not redistributed here; they are retrieved from GEO by the scripts or identified by accession number. GSE202647 was removed from the revised manuscript and is intentionally excluded from this release.

## Reproduction notes

Install the package versions documented in `package_versions_R1.csv`; `session_info_R1.txt` records the R build used for this release. The revision scripts are numbered by analysis step. The independent-cohort evaluation ranks genes within each sample and does not merge raw expression matrices across platforms. Scripts, fixed signature lists, sample maps, processed results, and figure source data are provided to permit inspection and reproduction of the reported calculations.
