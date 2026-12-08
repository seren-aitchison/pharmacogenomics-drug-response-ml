# Pharmacogenomics & Drug Response Modeling

Reproducible R pipeline for ingesting public cancer pharmacogenomics/omics data, auditing sample and feature quality, and evaluating cross-validated drug-response or biomarker models.

## Planned Pipeline

* `scripts/00_fetch_and_qc.R` — Downloads/verifies external public pharmacogenomics or transcriptomic tables, logs dimensions and missingness, and writes QC summaries to `results/`.
* `scripts/01_sensitivity_and_eda.R` — Summarizes drug potency/sensitivity distributions and lineage/subtype structure.
* `scripts/02_biomarker_cv_model.R` — Evaluates regularized regression/classification models with fold-isolated preprocessing and cross-validation.
