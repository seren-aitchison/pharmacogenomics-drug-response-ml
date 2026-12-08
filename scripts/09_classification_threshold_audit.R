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

oof_prob_ridge <- numeric(n_obs)

for (f in seq_len(k_folds)) {
  tr <- which(folds != f)
  te <- which(folds == f)

  X_tr <- X_raw[tr, , drop = FALSE]
  y_tr <- y_vec[tr]
  X_te <- X_raw[te, , drop = FALSE]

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
  oof_prob_ridge[te] <- as.numeric(predict(cv_r, newx = X_te_sc, s = "lambda.min", type = "response"))
}

thresholds <- seq(0.30, 0.70, by = 0.05)

thresh_tbl <- map_dfr(thresholds, function(pt) {
  pred_cls <- if_else(oof_prob_ridge >= pt, 1L, 0L)
  tp <- sum(pred_cls == 1L & y_vec == 1L)
  fp <- sum(pred_cls == 1L & y_vec == 0L)
  tn <- sum(pred_cls == 0L & y_vec == 0L)
  fn <- sum(pred_cls == 0L & y_vec == 1L)

  sens <- if ((tp + fn) > 0) tp / (tp + fn) else 0
  spec <- if ((tn + fp) > 0) tn / (tn + fp) else 0
  prec <- if ((tp + fp) > 0) tp / (tp + fp) else 0
  f1   <- if ((prec + sens) > 0) 2 * prec * sens / (prec + sens) else 0
  acc  <- (tp + tn) / n_obs
  # Decision-curve net benefit at threshold pt: (TP - FP * (pt / (1 - pt))) / N
  net_benefit <- (tp - fp * (pt / (1 - pt))) / n_obs

  tibble(
    threshold = pt,
    accuracy = round(acc, 3),
    sensitivity = round(sens, 3),
    specificity = round(spec, 3),
    f1 = round(f1, 3),
    net_benefit = round(net_benefit, 4)
  )
})

write_csv(thresh_tbl, "results/ridge_threshold_sensitivity.csv")
print(thresh_tbl)

plot_long <- thresh_tbl %>%
  select(threshold, accuracy, sensitivity, specificity, f1) %>%
  pivot_longer(cols = -threshold, names_to = "metric", values_to = "value")

p_thresh <- ggplot(plot_long, aes(x = threshold, y = value, color = metric)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.2) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  labs(
    title = "Out-of-Fold Classification Metrics Across Probability Thresholds",
    subtitle = "Ridge logistic risk predictions (5-fold CV) evaluated from 0.30 to 0.70 cutoffs",
    x = "Classification Probability Threshold",
    y = "Metric Score",
    color = "Metric"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("results/ridge_threshold_curves.png", plot = p_thresh, width = 8.0, height = 5.0, dpi = 300)
