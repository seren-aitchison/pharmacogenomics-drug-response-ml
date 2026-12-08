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

make_folds <- function(y_target, k = 5) {
  f_vec <- integer(length(y_target))
  for (cls in unique(y_target)) {
    idx_cls <- which(y_target == cls)
    f_vec[idx_cls] <- rep(seq_len(k), length.out = length(idx_cls))[sample(length(idx_cls))]
  }
  f_vec
}

eval_oof_lasso_acc <- function(X_mat, y_target, f_vec) {
  oof_prob <- numeric(length(y_target))
  for (f in seq_len(max(f_vec))) {
    tr_idx <- which(f_vec != f)
    te_idx <- which(f_vec == f)

    X_tr <- X_mat[tr_idx, , drop = FALSE]
    y_tr <- y_target[tr_idx]
    X_te <- X_mat[te_idx, , drop = FALSE]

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

    cv_fit <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "binomial", alpha = 1, nfolds = 5)
    oof_prob[te_idx] <- as.numeric(predict(cv_fit, newx = X_te_sc, s = "lambda.min", type = "response"))
  }
  mean(if_else(oof_prob >= 0.5, 1L, 0L) == y_target)
}

obs_folds <- make_folds(y_vec, k = k_folds)
obs_acc <- eval_oof_lasso_acc(X_raw, y_vec, obs_folds)

# Empirical null across label permutations
n_perm <- 50L
perm_accs <- numeric(n_perm)

for (p_i in seq_len(n_perm)) {
  y_perm <- sample(y_vec)
  perm_folds <- make_folds(y_perm, k = k_folds)
  perm_accs[p_i] <- eval_oof_lasso_acc(X_raw, y_perm, perm_folds)
}

# Plus-one empirical permutation p-value (Phipson & Smyth)
perm_pval <- (sum(perm_accs >= obs_acc) + 1L) / (n_perm + 1L)

perm_summary <- tibble(
  n_subjects = n_obs,
  n_permutations = n_perm,
  observed_oof_accuracy = round(obs_acc, 4),
  null_mean_accuracy = round(mean(perm_accs), 4),
  null_sd_accuracy = round(sd(perm_accs), 4),
  max_null_accuracy = round(max(perm_accs), 4),
  empirical_perm_p = round(perm_pval, 4)
)

write_csv(perm_summary, "results/permutation_null_summary.csv")
print(perm_summary)

perm_dist_df <- tibble(perm_id = seq_len(n_perm), null_accuracy = perm_accs)
write_csv(perm_dist_df, "results/permutation_null_distribution.csv")

p_perm <- ggplot(perm_dist_df, aes(x = null_accuracy * 100)) +
  geom_histogram(bins = 15, fill = "#7b9eb8", color = "white", alpha = 0.9) +
  geom_vline(xintercept = obs_acc * 100, color = "#d95f02", linewidth = 1.1, linetype = "dashed") +
  annotate(
    "text",
    x = obs_acc * 100,
    y = Inf,
    label = sprintf("Observed: %.1f%% (p = %.3f)", obs_acc * 100, perm_pval),
    vjust = 1.6,
    hjust = -0.08,
    color = "#d95f02",
    fontface = "bold",
    size = 3.5
  ) +
  labs(
    title = "Empirical Null Distribution via Label Permutation (Lasso Logistic)",
    subtitle = sprintf("5-fold CV accuracy across %d label permutations vs. observed cohort signal", n_perm),
    x = "Out-of-Fold Accuracy (%)",
    y = "Permutation Count"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/permutation_null_histogram.png", plot = p_perm, width = 8, height = 5, dpi = 300)
