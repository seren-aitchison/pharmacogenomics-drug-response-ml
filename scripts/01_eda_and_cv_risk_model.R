library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

raw_df <- read_csv("data/ncctg_lung_raw.csv", show_col_types = FALSE)

# Exploratory summary by event status (1 = censored, 2 = dead in survival::lung)
eda_by_status <- raw_df %>%
  mutate(event_label = if_else(status == 2, "Event (Observed)", "Censored")) %>%
  group_by(event_label) %>%
  summarise(
    n = n(),
    median_time = median(time, na.rm = TRUE),
    iqr_time = IQR(time, na.rm = TRUE),
    mean_age = round(mean(age, na.rm = TRUE), 1),
    sd_age = round(sd(age, na.rm = TRUE), 1),
    median_ph_ecog = median(ph.ecog, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(eda_by_status, "results/eda_summary_by_status.csv")
print(eda_by_status)

# Plot survival time distribution by event status and sex
plot_df <- raw_df %>%
  filter(!is.na(time), !is.na(status), !is.na(sex)) %>%
  mutate(
    event_label = if_else(status == 2, "Event (Observed)", "Censored"),
    sex_label = if_else(sex == 1, "Male", "Female")
  )

p_eda <- ggplot(plot_df, aes(x = event_label, y = time, fill = sex_label)) +
  geom_boxplot(alpha = 0.75, outlier.alpha = 0.35) +
  labs(
    title = "Follow-Up / Survival Time by Event Status and Sex",
    subtitle = "NCCTG Lung Cancer cohort (exploratory distribution prior to risk modeling)",
    x = "Outcome Status",
    y = "Time (days)",
    fill = "Sex"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("results/eda_time_by_status_sex.png", plot = p_eda, width = 8, height = 5, dpi = 300)

# Leakage-aware 5-fold cross-validation predicting event status (binary: 1 vs 0)
model_df <- raw_df %>%
  filter(!is.na(status)) %>%
  mutate(y_bin = if_else(status == 2, 1L, 0L)) %>%
  select(y_bin, age, sex, ph.ecog, ph.karno, pat.karno, meal.cal, wt.loss)

X_raw <- as.matrix(model_df %>% select(-y_bin))
y_bin <- model_df$y_bin
n_obs <- length(y_bin)
k_folds <- 5

folds <- integer(n_obs)
for (cls in c(0L, 1L)) {
  idx_cls <- which(y_bin == cls)
  folds[idx_cls] <- rep(seq_len(k_folds), length.out = length(idx_cls))[sample(length(idx_cls))]
}

oof_prob_ridge <- numeric(n_obs)
oof_prob_lasso <- numeric(n_obs)
oof_prob_maj   <- numeric(n_obs)

for (f in seq_len(k_folds)) {
  tr_idx <- which(folds != f)
  te_idx <- which(folds == f)

  X_tr <- X_raw[tr_idx, , drop = FALSE]
  y_tr <- y_bin[tr_idx]
  X_te <- X_raw[te_idx, , drop = FALSE]

  # Impute missing predictor values using training-fold medians only
  for (col_j in seq_len(ncol(X_tr))) {
    med_val <- median(X_tr[, col_j], na.rm = TRUE)
    if (is.na(med_val)) med_val <- 0
    X_tr[is.na(X_tr[, col_j]), col_j] <- med_val
    X_te[is.na(X_te[, col_j]), col_j] <- med_val
  }

  # Standardize using training-fold mean & SD only
  tr_means <- colMeans(X_tr)
  tr_sds   <- apply(X_tr, 2, sd)
  tr_sds[tr_sds == 0 | is.na(tr_sds)] <- 1

  X_tr_sc <- scale(X_tr, center = tr_means, scale = tr_sds)
  X_te_sc <- scale(X_te, center = tr_means, scale = tr_sds)

  oof_prob_maj[te_idx] <- rep(mean(y_tr), length(te_idx))

  cv_ridge <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "binomial", alpha = 0, nfolds = 5)
  cv_lasso <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "binomial", alpha = 1, nfolds = 5)

  oof_prob_ridge[te_idx] <- as.numeric(predict(cv_ridge, newx = X_te_sc, s = "lambda.min", type = "response"))
  oof_prob_lasso[te_idx] <- as.numeric(predict(cv_lasso, newx = X_te_sc, s = "lambda.min", type = "response"))
}

calc_acc <- function(prob) mean(if_else(prob >= 0.5, 1L, 0L) == y_bin)
calc_brier <- function(prob) mean((prob - y_bin)^2)

cv_metrics <- tibble(
  model = c("Prevalence Baseline", "Ridge Logistic (alpha = 0)", "Lasso Logistic (alpha = 1)"),
  n_subjects = n_obs,
  cv_folds = k_folds,
  oof_accuracy = round(c(calc_acc(oof_prob_maj), calc_acc(oof_prob_ridge), calc_acc(oof_prob_lasso)), 4),
  brier_score = round(c(calc_brier(oof_prob_maj), calc_brier(oof_prob_ridge), calc_brier(oof_prob_lasso)), 4)
)

write_csv(cv_metrics, "results/cv_risk_model_metrics.csv")
print(cv_metrics)

p_cv <- ggplot(cv_metrics, aes(x = reorder(model, oof_accuracy), y = oof_accuracy * 100, fill = model)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", oof_accuracy * 100)), hjust = -0.15, size = 3.8) +
  coord_flip(ylim = c(0, 100)) +
  labs(
    title = "Out-of-Fold Event Classification Benchmark (5-Fold CV)",
    subtitle = "Median imputation, scaling, and lambda tuning fit strictly inside each fold",
    x = NULL,
    y = "Out-of-Fold Accuracy (%)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/cv_risk_model_accuracy.png", plot = p_cv, width = 8, height = 4.6, dpi = 300)
