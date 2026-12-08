library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Simulate a pharmacogenomic screening panel linking molecular/clinical biomarkers to Hill pIC50 potency
n_lines <- 180
n_markers <- 60

X_markers <- matrix(rnorm(n_lines * n_markers, mean = 0, sd = 1), nrow = n_lines, ncol = n_markers)
colnames(X_markers) <- sprintf("BIOMARKER_%02d", seq_len(n_markers))

# True sparse pharmacogenomic drivers + clinical/metabolic covariates
clinical_covs <- tibble(
  log_efflux_activity = rnorm(n_lines, mean = 0, sd = 1),
  target_copy_number  = rnorm(n_lines, mean = 2, sd = 0.8),
  baseline_viability  = runif(n_lines, min = 0.85, max = 1.0)
)

# True pIC50 (higher pIC50 = greater drug potency / lower IC50 in molar units)
true_pic50 <- 6.2 +
  0.55 * X_markers[, 1] -
  0.48 * X_markers[, 2] +
  0.35 * X_markers[, 3] -
  0.40 * clinical_covs$log_efflux_activity +
  0.25 * (clinical_covs$target_copy_number - 2) +
  rnorm(n_lines, mean = 0, sd = 0.45)

# Generate synthetic 7-point dose-response curves for 4 representative cell lines
doses_nM <- c(0.1, 1, 10, 100, 1000, 10000, 100000)
sample_lines <- c(1, 2, 3, 4)

curve_df <- map_dfr(sample_lines, function(idx) {
  ic50_nM <- 10^(9 - true_pic50[idx])
  hill_h <- 1.15
  top_resp <- clinical_covs$baseline_viability[idx] * 100

  tibble(
    cell_line = sprintf("LINE_%03d", idx),
    pic50 = round(true_pic50[idx], 2),
    dose_nM = doses_nM,
    log10_dose_nM = log10(doses_nM),
    viability_pct = top_resp / (1 + (doses_nM / ic50_nM)^hill_h) + rnorm(length(doses_nM), sd = 2.0)
  )
})

write_csv(curve_df, "results/drug_response_sample_curves.csv")

p_curves <- ggplot(curve_df, aes(x = log10_dose_nM, y = viability_pct, color = cell_line)) +
  geom_point(size = 2.2) +
  geom_line(linewidth = 0.9) +
  labs(
    title = "Representative Pharmacogenomic Dose-Response Curves",
    subtitle = "Cell-line viability across log10 compound concentrations (nM)",
    x = "log10 Concentration (nM)",
    y = "Cell Viability (%)",
    color = "Cell Line"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("results/drug_response_sample_curves.png", plot = p_curves, width = 8, height = 5, dpi = 300)

# 5-fold cross-validation predicting continuous pIC50 from biomarker + clinical feature matrix
X_full <- cbind(X_markers, as.matrix(clinical_covs))
y_pic50 <- true_pic50
k_folds <- 5
folds <- sample(rep(seq_len(k_folds), length.out = n_lines))

oof_mean  <- numeric(n_lines)
oof_ridge <- numeric(n_lines)
oof_lasso <- numeric(n_lines)

for (f in seq_len(k_folds)) {
  tr <- which(folds != f)
  te <- which(folds == f)

  X_tr <- X_full[tr, , drop = FALSE]
  y_tr <- y_pic50[tr]
  X_te <- X_full[te, , drop = FALSE]

  tr_means <- colMeans(X_tr)
  tr_sds   <- apply(X_tr, 2, sd)
  tr_sds[tr_sds == 0 | is.na(tr_sds)] <- 1

  X_tr_sc <- scale(X_tr, center = tr_means, scale = tr_sds)
  X_te_sc <- scale(X_te, center = tr_means, scale = tr_sds)

  oof_mean[te] <- rep(mean(y_tr), length(te))

  cv_r <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "gaussian", alpha = 0, nfolds = 5)
  cv_l <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "gaussian", alpha = 1, nfolds = 5)

  oof_ridge[te] <- as.numeric(predict(cv_r, newx = X_te_sc, s = "lambda.min"))
  oof_lasso[te] <- as.numeric(predict(cv_l, newx = X_te_sc, s = "lambda.min"))
}

calc_rmse <- function(pred) sqrt(mean((pred - y_pic50)^2))
calc_r2   <- function(pred) 1 - sum((y_pic50 - pred)^2) / sum((y_pic50 - mean(y_pic50))^2)

biomarker_metrics <- tibble(
  model = c("Mean Baseline", "Ridge Regression (alpha = 0)", "Lasso Regression (alpha = 1)"),
  n_cell_lines = n_lines,
  n_features = ncol(X_full),
  oof_rmse_pic50 = round(c(calc_rmse(oof_mean), calc_rmse(oof_ridge), calc_rmse(oof_lasso)), 4),
  oof_r2 = round(c(calc_r2(oof_mean), calc_r2(oof_ridge), calc_r2(oof_lasso)), 4)
)

write_csv(biomarker_metrics, "results/drug_response_cv_metrics.csv")
print(biomarker_metrics)

p_rmse <- ggplot(biomarker_metrics, aes(x = reorder(model, -oof_rmse_pic50), y = oof_rmse_pic50, fill = model)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", oof_rmse_pic50)), hjust = -0.15, size = 3.6) +
  coord_flip(ylim = c(0, max(biomarker_metrics$oof_rmse_pic50) * 1.25)) +
  labs(
    title = "Out-of-Fold pIC50 Potency Prediction Error (5-Fold CV)",
    subtitle = "Lower RMSE indicates stronger out-of-fold drug-sensitivity prediction",
    x = NULL,
    y = "Out-of-Fold RMSE (pIC50 units)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/drug_response_cv_rmse.png", plot = p_rmse, width = 8, height = 4.6, dpi = 300)
