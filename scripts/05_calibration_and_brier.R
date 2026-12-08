library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

raw_df <- read_csv("data/ncctg_lung_raw.csv", show_col_types = FALSE)

df <- raw_df %>%
  filter(!is.na(status)) %>%
  mutate(y = if_else(status == 2, 1L, 0L)) %>%
  select(y, age, sex, ph.ecog, ph.karno, pat.karno, meal.cal, wt.loss)

X_raw <- as.matrix(df %>% select(-y))
y_vec <- df$y
n_obs <- length(y_vec)
k_folds <- 5

folds <- integer(n_obs)
for (cls in c(0L, 1L)) {
  idx_cls <- which(y_vec == cls)
  folds[idx_cls] <- rep(seq_len(k_folds), length.out = length(idx_cls))[sample(length(idx_cls))]
}

oof_ridge <- numeric(n_obs)
oof_lasso <- numeric(n_obs)

for (f in seq_len(k_folds)) {
  tr_idx <- which(folds != f)
  te_idx <- which(folds == f)

  X_tr <- X_raw[tr_idx, , drop = FALSE]
  y_tr <- y_vec[tr_idx]
  X_te <- X_raw[te_idx, , drop = FALSE]

  for (j in seq_len(ncol(X_tr))) {
    med_j <- median(X_tr[, j], na.rm = TRUE)
    if (is.na(med_j)) med_j <- 0
    X_tr[is.na(X_tr[, j]), j] <- med_j
    X_te[is.na(X_te[, j]), j] <- med_j
  }

  tr_means <- colMeans(X_tr)
  tr_sds   <- apply(X_tr, 2, sd)
  tr_sds[tr_sds == 0 | is.na(tr_sds)] <- 1

  X_tr_sc <- scale(X_tr, center = tr_means, scale = tr_sds)
  X_te_sc <- scale(X_te, center = tr_means, scale = tr_sds)

  cv_r <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "binomial", alpha = 0, nfolds = 5)
  cv_l <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "binomial", alpha = 1, nfolds = 5)

  oof_ridge[te_idx] <- as.numeric(predict(cv_r, newx = X_te_sc, s = "lambda.min", type = "response"))
  oof_lasso[te_idx] <- as.numeric(predict(cv_l, newx = X_te_sc, s = "lambda.min", type = "response"))
}

# Bin out-of-fold probabilities into quartiles for calibration assessment
cal_df <- tibble(
  obs = y_vec,
  Ridge = oof_ridge,
  Lasso = oof_lasso
) %>%
  pivot_longer(cols = c(Ridge, Lasso), names_to = "model", values_to = "pred_prob") %>%
  group_by(model) %>%
  mutate(risk_bin = ntile(pred_prob, 4)) %>%
  group_by(model, risk_bin) %>%
  summarise(
    n = n(),
    mean_pred_prob = mean(pred_prob),
    observed_rate = mean(obs),
    abs_cal_error = abs(mean(pred_prob) - mean(obs)),
    .groups = "drop"
  )

write_csv(cal_df, "results/calibration_quartiles.csv")

cal_summary <- cal_df %>%
  group_by(model) %>%
  summarise(
    mean_abs_calibration_error = round(mean(abs_cal_error), 4),
    max_abs_calibration_error = round(max(abs_cal_error), 4),
    .groups = "drop"
  )

write_csv(cal_summary, "results/calibration_summary.csv")
print(cal_summary)

p_cal <- ggplot(cal_df, aes(x = mean_pred_prob, y = observed_rate, color = model, group = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
  geom_line(linewidth = 0.9) +
  geom_point(size = 3) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  labs(
    title = "Out-of-Fold Probability Calibration Across Risk Quartiles",
    subtitle = "Predicted risk vs. observed event rate (dashed diagonal = ideal calibration)",
    x = "Mean Predicted Risk (Out-of-Fold)",
    y = "Observed Event Rate",
    color = "Model"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("results/calibration_quartiles_plot.png", plot = p_cal, width = 7.5, height = 5.2, dpi = 300)
