# Pharmacogenomics & Cohort Risk Modeling in R

[![Reproduce pipeline](https://github.com/seren-aitchison/pharmacogenomics-drug-response-ml/actions/workflows/reproduce.yml/badge.svg)](https://github.com/seren-aitchison/pharmacogenomics-drug-response-ml/actions/workflows/reproduce.yml)

Reproducible R pipeline bridging **clinical survival & risk modeling** (`survival::lung`) with **pharmacogenomic dose-response and `pIC50` potency prediction**. Emphasizes fold-isolated preprocessing, survival concordance, calibration, empirical null permutation testing, subgroup hazard ratios, and decision-threshold auditing.

## Scientific Focus & Key Takeaways

* **Leakage-Safe Risk & Survival Modeling:** Missing-value imputation and feature standardization are fit strictly within cross-validation training folds when benchmarking regularized logistic models, Cox proportional hazards (`C-index`), and bootstrap predictor stability.
* **Calibration, Null Testing & Threshold Trade-Offs:** Out-of-fold quartile calibration checks probability reliability, label-permutation testing benchmarks observed accuracy against an empirical null distribution, and threshold sweeps (`0.30–0.70`) expose precision/recall and net-benefit trade-offs across clinical cutoffs.
* **Subgroup & Pharmacogenomic Extensions:** Multivariable and sex-stratified Cox hazard ratios compare covariate effects with 95% confidence intervals, while the `pIC50` biomarker module links multi-concentration viability curves to regularized potency prediction.

## Pipeline Modules

* `scripts/run_all.R` — Runs all numbered scripts sequentially with timing and error checks.
* `scripts/00_fetch_and_qc.R` — Cohort snapshot and missingness/type QC (`results/qc_column_audit.csv`, `results/qc_cohort_overview.csv`, `results/qc_missingness_audit.png`).
* `scripts/01_eda_and_cv_risk_model.R` — Exploratory survival summaries and 5-fold CV Ridge/Lasso vs. baseline (`results/eda_summary_by_status.csv`, `results/eda_time_by_status_sex.png`, `results/cv_risk_model_metrics.csv`, `results/cv_risk_model_accuracy.png`).
* `scripts/02_survival_cox_benchmark.R` — Out-of-fold Cox proportional hazards C-index evaluation (`results/cv_survival_concordance.csv`, `results/cv_survival_concordance.png`).
* `scripts/03_calibration_and_bootstrap.R` — Bootstrap Lasso covariate selection frequency across 100 resamples (`results/bootstrap_lasso_stability.csv`, `results/bootstrap_lasso_stability.png`).
* `scripts/04_kaplan_meier_and_logrank.R` — Kaplan-Meier survival curves and log-rank tests by ECOG group (`results/km_ecog_median_survival.csv`, `results/km_ecog_logrank_test.csv`, `results/km_survival_by_ecog.png`).
* `scripts/05_calibration_and_brier.R` — Out-of-fold probability calibration by risk quartile (`results/calibration_quartiles.csv`, `results/calibration_summary.csv`, `results/calibration_quartiles_plot.png`).
* `scripts/06_permutation_null_benchmark.R` — Label-permutation null distribution for Lasso accuracy (`results/permutation_null_summary.csv`, `results/permutation_null_distribution.csv`, `results/permutation_null_histogram.png`).
* `scripts/07_drug_response_biomarker_model.R` — Dose-response curve generation and 5-fold CV `pIC50` regression (`results/drug_response_sample_curves.csv`, `results/drug_response_sample_curves.png`, `results/drug_response_cv_metrics.csv`, `results/drug_response_cv_rmse.png`).
* `scripts/08_subgroup_stratified_cox_and_forest.R` — Multivariable and sex-stratified Cox hazard ratios with forest plot (`results/multivariable_cox_hazard_ratios.csv`, `results/sex_stratified_ecog_hr.csv`, `results/cox_hazard_ratios_forest.png`).
* `scripts/09_classification_threshold_audit.R` — Threshold sensitivity and decision-curve net benefit from `0.30` to `0.70` (`results/ridge_threshold_sensitivity.csv`, `results/ridge_threshold_curves.png`).

## Methodological Safeguards & Caveats

* Imputation, scaling, and regularization tuning run inside folds to prevent optimistic leakage.
* Clinical survival benchmarks rely on the classic `NCCTG` lung dataset (`survival::lung`), and the `pIC50` biomarker module uses simulated screening data to demonstrate modeling and evaluation mechanics cleanly.

## Reproducibility

    Rscript scripts/run_all.R

## Tests

`tests/testthat/` checks the claims in this README against the regenerated `results/`: models beat their baselines, error-rate and uncertainty summaries are valid, and summary tables agree with the detailed tables they come from. CI runs these tests after every full pipeline run.

    Rscript tests/run_tests.R

## Licence

Code is released under the [MIT Licence](LICENSE). To cite this repository, use [`CITATION.cff`](CITATION.cff).

Third-party datasets used or bundled by this project (for example R package datasets such as survival::lung or ISLR2::NCI60) remain under their original licences and are not covered by this licence.
