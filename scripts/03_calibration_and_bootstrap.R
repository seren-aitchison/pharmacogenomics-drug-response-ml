library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

raw_df <- read_csv("data/ncctg_lung_raw.csv", show_col_types = FALSE)

df <- raw_df %>%
  filter(!is.na(status)) %>%
  mutate(y = if_else(status == 2, 1L, 0L)) %>%
  select(y, age, sex, ph.ecog, ph.karno, pat.karno, meal.cal, wt.loss)

X_base <- as.matrix(df %>% select(-y))
y_vec <- df$y
n_obs <- nrow(df)

# Bootstrap stability of Lasso (alpha = 1) predictors across 100 resamples
n_boot <- 100
pred_names <- colnames(X_base)
sel_counts <- setNames(integer(length(pred_names)), pred_names)

for (b in seq_len(n_boot)) {
  idx_b <- sample(seq_len(n_obs), size = n_obs, replace = TRUE)
  Xb <- X_base[idx_b, , drop = FALSE]
  yb <- y_vec[idx_b]

  for (j in seq_len(ncol(Xb))) {
    med_j <- median(Xb[, j], na.rm = TRUE)
    if (is.na(med_j)) med_j <- 0
    Xb[is.na(Xb[, j]), j] <- med_j
  }

  sd_j <- apply(Xb, 2, sd)
  sd_j[sd_j == 0 | is.na(sd_j)] <- 1
  Xb_sc <- scale(Xb, center = colMeans(Xb), scale = sd_j)

  cv_fit <- cv.glmnet(x = Xb_sc, y = yb, family = "binomial", alpha = 1, nfolds = 5)
  coefs <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]
  nz <- which(abs(coefs) > 0)
  if (length(nz) > 0) {
    sel_counts[nz] <- sel_counts[nz] + 1L
  }
}

boot_tbl <- tibble(
  predictor = pred_names,
  bootstrap_selection_rate = round(sel_counts / n_boot, 3),
  n_selected_out_of_100 = as.integer(sel_counts)
) %>%
  arrange(desc(bootstrap_selection_rate), predictor)

write_csv(boot_tbl, "results/bootstrap_lasso_stability.csv")
print(boot_tbl)

p_boot <- ggplot(boot_tbl, aes(x = reorder(predictor, bootstrap_selection_rate), y = bootstrap_selection_rate * 100)) +
  geom_col(fill = "#2b5c8f", width = 0.6) +
  geom_text(aes(label = sprintf("%.0f%%", bootstrap_selection_rate * 100)), hjust = -0.15, size = 3.5) +
  coord_flip(ylim = c(0, 110)) +
  labs(
    title = "Bootstrap Predictor Selection Stability (Lasso Logistic)",
    subtitle = sprintf("Proportion of %d bootstrap resamples retaining each clinical covariate at lambda.min", n_boot),
    x = "Clinical / Performance Predictor",
    y = "Selection Frequency (% of Resamples)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/bootstrap_lasso_stability.png", plot = p_boot, width = 8, height = 4.8, dpi = 300)
