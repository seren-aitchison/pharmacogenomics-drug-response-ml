test_that("out-of-fold Cox concordance is better than random", {
  # Regression test: a reversed risk score previously produced C < 0.5.
  d <- read_result("cv_survival_concordance.csv")
  expect_unit_interval(d$oof_concordance)
  expect_true(all(d$oof_concordance > 0.5))
})

test_that("ECOG 0-1 patients survive longer and the log-rank test is significant", {
  km <- read_result("km_ecog_median_survival.csv")
  expect_gt(row_where(km, "group", "ECOG 0-1")$median, row_where(km, "group", "ECOG 2+")$median)
  expect_lt(read_result("km_ecog_logrank_test.csv")$p_value, 0.05)
})

test_that("permutation test is internally consistent and significant", {
  s <- read_result("permutation_null_summary.csv")
  null <- read_result("permutation_null_distribution.csv")
  expect_equal(nrow(null), s$n_permutations)
  expect_equal(mean(null$null_accuracy), s$null_mean_accuracy, tolerance = 1e-3)
  expect_equal(max(null$null_accuracy), s$max_null_accuracy, tolerance = 1e-3)
  expect_gte(s$empirical_perm_p, 1 / (s$n_permutations + 1) - 1e-4)
  expect_gt(s$observed_oof_accuracy, s$null_mean_accuracy)
  expect_lt(s$empirical_perm_p, 0.05)
})

test_that("Cox hazard-ratio intervals contain the estimate and agree with p-values", {
  d <- read_result("multivariable_cox_hazard_ratios.csv")
  expect_true(all(d$ci_lower <= d$hr & d$hr <= d$ci_upper))
  clear <- d$p_value < 0.04 | d$p_value > 0.06
  excludes_one <- d$ci_lower > 1 | d$ci_upper < 1
  expect_identical(excludes_one[clear], (d$p_value < 0.05)[clear])
})

test_that("risk and drug-response models beat their baselines", {
  r <- read_result("cv_risk_model_metrics.csv")
  base <- row_where(r, "model", "Baseline")
  expect_true(all(r$brier_score[!grepl("Baseline", r$model)] < base$brier_score))
  d <- read_result("drug_response_cv_metrics.csv")
  base_d <- row_where(d, "model", "Baseline")
  expect_true(all(d$oof_rmse_pic50[!grepl("Baseline", d$model)] < base_d$oof_rmse_pic50))
})

test_that("calibration and bootstrap summaries match their detailed tables", {
  q <- read_result("calibration_quartiles.csv")
  s <- read_result("calibration_summary.csv")
  for (m in s$model) {
    expect_equal(round(mean(q$abs_cal_error[q$model == m]), 4),
                 s$mean_abs_calibration_error[s$model == m], tolerance = 1e-3, label = m)
  }
  b <- read_result("bootstrap_lasso_stability.csv")
  expect_equal(b$bootstrap_selection_rate, b$n_selected_out_of_100 / 100)
})
