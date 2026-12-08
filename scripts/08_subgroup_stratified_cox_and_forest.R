library(tidyverse)
library(survival)

dir.create("results", showWarnings = FALSE)

raw_df <- read_csv("data/ncctg_lung_raw.csv", show_col_types = FALSE)

cox_df <- raw_df %>%
  filter(!is.na(time), time > 0, !is.na(status)) %>%
  mutate(
    event = if_else(status == 2, 1L, 0L),
    sex_label = if_else(sex == 1, "Male", "Female"),
    age_group = if_else(age >= 65, "Age >= 65", "Age < 65")
  )

# Fit multivariable Cox model across full available cohort covariates
fit_multi <- coxph(
  Surv(time, event) ~ age + factor(sex_label) + ph.ecog + ph.karno + meal.cal + wt.loss,
  data = cox_df
)

s_multi <- summary(fit_multi)
conf_mat <- s_multi$conf.int
coef_mat <- s_multi$coefficients

hr_tbl <- tibble(
  term = rownames(coef_mat),
  hr = round(conf_mat[, "exp(coef)"], 3),
  ci_lower = round(conf_mat[, "lower .95"], 3),
  ci_upper = round(conf_mat[, "upper .95"], 3),
  p_value = signif(coef_mat[, "Pr(>|z|)"], 4)
) %>%
  mutate(
    clean_term = case_when(
      term == "age" ~ "Age (per year)",
      grepl("sex_label", term) ~ "Sex (Male vs. Female)",
      term == "ph.ecog" ~ "ECOG Performance (per unit)",
      term == "ph.karno" ~ "Karnofsky Physician (per unit)",
      term == "meal.cal" ~ "Meal Calories (per kcal)",
      term == "wt.loss" ~ "Weight Loss (per lb)",
      TRUE ~ term
    )
  )

write_csv(hr_tbl, "results/multivariable_cox_hazard_ratios.csv")
print(hr_tbl)

# Stratified ECOG hazard ratios across sex subgroups
strata_hr <- map_dfr(unique(na.omit(cox_df$sex_label)), function(grp) {
  sub_d <- cox_df %>% filter(sex_label == grp, !is.na(ph.ecog))
  fit_s <- coxph(Surv(time, event) ~ ph.ecog + age, data = sub_d)
  ci_s <- summary(fit_s)$conf.int["ph.ecog", ]
  p_s  <- summary(fit_s)$coefficients["ph.ecog", "Pr(>|z|)"]

  tibble(
    subgroup = paste0("ECOG HR (", grp, ", n=", nrow(sub_d), ")"),
    hr = round(ci_s[["exp(coef)"]], 3),
    ci_lower = round(ci_s[["lower .95"]], 3),
    ci_upper = round(ci_s[["upper .95"]], 3),
    p_value = signif(p_s, 4)
  )
})

write_csv(strata_hr, "results/sex_stratified_ecog_hr.csv")

forest_df <- bind_rows(
  hr_tbl %>% select(label = clean_term, hr, ci_lower, ci_upper, p_value),
  strata_hr %>% select(label = subgroup, hr, ci_lower, ci_upper, p_value)
)

p_forest <- ggplot(forest_df, aes(x = reorder(label, hr), y = hr)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.2, color = "#2b5c8f", linewidth = 0.8) +
  geom_point(size = 2.8, color = "#d95f02") +
  coord_flip() +
  labs(
    title = "Multivariable & Sex-Stratified Cox Hazard Ratios (95% CI)",
    subtitle = "Hazard Ratio > 1 indicates higher event hazard; dashed line = null HR (1.0)",
    x = NULL,
    y = "Hazard Ratio (95% Confidence Interval)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/cox_hazard_ratios_forest.png", plot = p_forest, width = 8.5, height = 5.5, dpi = 300)
