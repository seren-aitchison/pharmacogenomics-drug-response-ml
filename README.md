# Pharmacogenomics & Cohort Risk Modeling in R

Reproducible R pipeline for cohort quality control, exploratory outcome analysis, leakage-aware cross-validated risk modeling, Cox proportional hazards concordance, bootstrap feature stability, Kaplan-Meier survival analysis, probability calibration checks, empirical permutation testing, and pharmacogenomic `pIC50` biomarker modeling.

## Repository Structure

* `scripts/run_all.R` — Executes all pipeline scripts sequentially with timing and failure checks.
* `scripts/00_fetch_and_qc.R` — Snapshots the NCCTG lung cohort (`survival::lung`), audits column missingness and data types, and exports `results/qc_column_audit.csv`, `results/qc_cohort_overview.csv`, and `results/qc_missingness_audit.png`.
* `scripts/01_eda_and_cv_risk_model.R` — Summarizes cohort survival/event distributions and evaluates 5-fold cross-validated Ridge and Lasso logistic models against a prevalence baseline using fold-isolated imputation and standardization, exporting `results/eda_summary_by_status.csv`, `results/eda_time_by_status_sex.png`, `results/cv_risk_model_metrics.csv`, and `results/cv_risk_model_accuracy.png`.
* `scripts/02_survival_cox_benchmark.R` — Fits univariable and multivariable Cox proportional hazards models inside 5-fold cross-validation and evaluates out-of-fold Harrell's C-index, exporting `results/cv_survival_concordance.csv` and `results/cv_survival_concordance.png`.
* `scripts/03_calibration_and_bootstrap.R` — Evaluates bootstrap selection stability across 100 resamples for regularized Lasso logistic covariates, exporting `results/bootstrap_lasso_stability.csv` and `results/bootstrap_lasso_stability.png`.
* `scripts/04_kaplan_meier_and_logrank.R` — Computes Kaplan-Meier survival curves and log-rank test statistics stratified by baseline ECOG performance group, exporting `results/km_ecog_median_survival.csv`, `results/km_ecog_logrank_test.csv`, and `results/km_survival_by_ecog.png`.
* `scripts/05_calibration_and_brier.R` — Assesses out-of-fold predicted probability calibration across risk quartiles for Ridge and Lasso logistic models, exporting `results/calibration_quartiles.csv`, `results/calibration_summary.csv`, and `results/calibration_quartiles_plot.png`.
* `scripts/06_permutation_null_benchmark.R` — Runs label-permutation testing across 5-fold cross-validation to compare observed Lasso accuracy against an empirical null distribution, exporting `results/permutation_null_summary.csv`, `results/permutation_null_distribution.csv`, and `results/permutation_null_histogram.png`.
* `scripts/07_drug_response_biomarker_model.R` — Simulates multi-concentration dose-response curves and benchmarks 5-fold cross-validated Ridge and Lasso regression predicting `pIC50` potency from biomarker and clinical covariates, exporting `results/drug_response_sample_curves.csv`, `results/drug_response_sample_curves.png`, `results/drug_response_cv_metrics.csv`, and `results/drug_response_cv_rmse.png`.

## Key Figures

### Missingness Audit
![Missingness Audit](results/qc_missingness_audit.png)

### Follow-Up Time by Status & Sex
![Follow-Up Time](results/eda_time_by_status_sex.png)

### 5-Fold Cross-Validation Benchmark
![CV Benchmark](results/cv_risk_model_accuracy.png)

### Out-of-Fold Cox Survival Concordance
![Cox Concordance](results/cv_survival_concordance.png)

### Bootstrap Lasso Predictor Stability
![Bootstrap Stability](results/bootstrap_lasso_stability.png)

### Kaplan-Meier Survival by ECOG Status
![Kaplan-Meier ECOG](results/km_survival_by_ecog.png)

### Out-of-Fold Probability Calibration
![Probability Calibration](results/calibration_quartiles_plot.png)

### Permutation Null Distribution
![Permutation Null](results/permutation_null_histogram.png)

### Dose-Response Curves & pIC50 Biomarker Benchmark
![Dose-Response Curves](results/drug_response_sample_curves.png)
![pIC50 CV RMSE](results/drug_response_cv_rmse.png)

## How to Run Locally

    Rscript scripts/run_all.R
