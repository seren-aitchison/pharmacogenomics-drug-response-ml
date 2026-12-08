pipeline_scripts <- c(
  "scripts/00_fetch_and_qc.R",
  "scripts/01_eda_and_cv_risk_model.R",
  "scripts/02_survival_cox_benchmark.R",
  "scripts/03_calibration_and_bootstrap.R",
  "scripts/04_kaplan_meier_and_logrank.R",
  "scripts/05_calibration_and_brier.R",
  "scripts/06_permutation_null_benchmark.R",
  "scripts/07_drug_response_biomarker_model.R",
  "scripts/08_subgroup_stratified_cox_and_forest.R",
  "scripts/09_classification_threshold_audit.R"
)

for (scr in pipeline_scripts) {
  message("=== Running: ", scr, " ===")
  t0 <- proc.time()
  status <- system2("Rscript", args = scr)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  if (!identical(status, 0L)) {
    stop("Pipeline failed on script: ", scr, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("Completed %s in %.2fs\n", scr, elapsed))
}

message("All pharmacogenomics/clinical pipeline scripts completed successfully.")
