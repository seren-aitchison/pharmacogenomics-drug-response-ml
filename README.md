# Pharmacogenomics & Cohort Risk Modeling in R

Reproducible R pipeline for cohort quality control, exploratory outcome analysis, and leakage-aware cross-validated risk modeling.

## Repository Structure

* `scripts/00_fetch_and_qc.R` — Snapshots the NCCTG lung cohort (`survival::lung`), audits column missingness and data types, and exports `results/qc_column_audit.csv`, `results/qc_cohort_overview.csv`, and `results/qc_missingness_audit.png`.
* `scripts/01_eda_and_cv_risk_model.R` — Summarizes cohort survival/event distributions and evaluates 5-fold cross-validated Ridge and Lasso logistic models against a prevalence baseline using fold-isolated imputation and standardization, exporting `results/eda_summary_by_status.csv`, `results/eda_time_by_status_sex.png`, `results/cv_risk_model_metrics.csv`, and `results/cv_risk_model_accuracy.png`.

## Key Figures

### Missingness Audit
![Missingness Audit](results/qc_missingness_audit.png)

### Follow-Up Time by Status & Sex
![Follow-Up Time](results/eda_time_by_status_sex.png)

### 5-Fold Cross-Validation Benchmark
![CV Benchmark](results/cv_risk_model_accuracy.png)

## How to Run Locally

    Rscript scripts/00_fetch_and_qc.R
    Rscript scripts/01_eda_and_cv_risk_model.R
