library(tidyverse)
library(survival)

dir.create("results", showWarnings = FALSE)
set.seed(42)

raw_df <- read_csv("data/ncctg_lung_raw.csv", show_col_types = FALSE)

surv_df <- raw_df %>%
  filter(!is.na(time), time > 0, !is.na(status)) %>%
  mutate(event = if_else(status == 2, 1L, 0L)) %>%
  select(time, event, age, sex, ph.ecog, ph.karno, pat.karno, meal.cal, wt.loss)

n_obs <- nrow(surv_df)
k_folds <- 5
folds <- sample(rep(seq_len(k_folds), length.out = n_obs))

oof_risk_univar <- numeric(n_obs)
oof_risk_multivar <- numeric(n_obs)

for (f in seq_len(k_folds)) {
  tr <- surv_df[folds != f, , drop = FALSE]
  te <- surv_df[folds == f, , drop = FALSE]

  # Median imputation fit strictly inside training fold
  pred_cols <- c("age", "sex", "ph.ecog", "ph.karno", "pat.karno", "meal.cal", "wt.loss")
  for (col_nm in pred_cols) {
    med_v <- median(tr[[col_nm]], na.rm = TRUE)
    if (is.na(med_v)) med_v <- 0
    tr[[col_nm]][is.na(tr[[col_nm]])] <- med_v
    te[[col_nm]][is.na(te[[col_nm]])] <- med_v
  }

  fit_uni <- coxph(Surv(time, event) ~ ph.ecog, data = tr)
  fit_multi <- coxph(Surv(time, event) ~ age + sex + ph.ecog + ph.karno + meal.cal + wt.loss, data = tr)

  oof_risk_univar[folds == f] <- as.numeric(predict(fit_uni, newdata = te, type = "lp"))
  oof_risk_multivar[folds == f] <- as.numeric(predict(fit_multi, newdata = te, type = "lp"))
}

c_uni <- concordance(Surv(surv_df$time, surv_df$event) ~ oof_risk_univar, reverse = TRUE)$concordance
c_multi <- concordance(Surv(surv_df$time, surv_df$event) ~ oof_risk_multivar, reverse = TRUE)$concordance

cox_tbl <- tibble(
  model = c("Univariable Cox (ECOG Performance)", "Multivariable Cox (Clinical + Performance)"),
  n_subjects = n_obs,
  cv_folds = k_folds,
  oof_concordance = round(c(c_uni, c_multi), 4)
)

write_csv(cox_tbl, "results/cv_survival_concordance.csv")
print(cox_tbl)

p_cox <- ggplot(cox_tbl, aes(x = reorder(model, oof_concordance), y = oof_concordance, fill = model)) +
  geom_col(width = 0.5, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", oof_concordance)), hjust = -0.15, size = 3.8) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey45") +
  coord_flip(ylim = c(0, 1.0)) +
  labs(
    title = "Out-of-Fold Survival Concordance (5-Fold CV)",
    subtitle = "Cox proportional hazards risk scores evaluated on held-out folds (0.50 = random)",
    x = NULL,
    y = "Harrell's C-Index (Out-of-Fold)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/cv_survival_concordance.png", plot = p_cox, width = 8, height = 4.6, dpi = 300)
