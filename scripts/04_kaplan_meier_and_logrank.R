library(tidyverse)
library(survival)

dir.create("results", showWarnings = FALSE)

raw_df <- read_csv("data/ncctg_lung_raw.csv", show_col_types = FALSE)

# Group ECOG performance status into 0-1 (better functional status) vs 2+ (more impaired)
km_df <- raw_df %>%
  filter(!is.na(time), time > 0, !is.na(status), !is.na(ph.ecog)) %>%
  mutate(
    event = if_else(status == 2, 1L, 0L),
    ecog_group = if_else(ph.ecog <= 1, "ECOG 0-1 (Higher Function)", "ECOG 2+ (Lower Function)")
  )

surv_obj <- Surv(time = km_df$time, event = km_df$event)
fit_km <- survfit(surv_obj ~ ecog_group, data = km_df)

# Log-rank test comparing survival curves across ECOG groups
lr_test <- survdiff(surv_obj ~ ecog_group, data = km_df)
chisq_val <- unname(lr_test$chisq)
df_val <- length(lr_test$n) - 1
p_logrank <- pchisq(chisq_val, df = df_val, lower.tail = FALSE)

# Extract step-function survival probabilities for clean ggplot2 rendering
km_summary <- summary(fit_km)
km_plot_df <- tibble(
  time = km_summary$time,
  surv = km_summary$surv,
  lower = km_summary$lower,
  upper = km_summary$upper,
  strata = gsub("^ecog_group=", "", km_summary$strata)
)

# Median survival time by group
med_surv_tbl <- as_tibble(summary(fit_km)$table, rownames = "strata_raw") %>%
  mutate(group = gsub("^ecog_group=", "", strata_raw)) %>%
  select(group, records, events, median, `0.95LCL`, `0.95UCL`)

write_csv(med_surv_tbl, "results/km_ecog_median_survival.csv")

logrank_tbl <- tibble(
  comparison = "ECOG 0-1 vs ECOG 2+",
  n_subjects = nrow(km_df),
  n_events = sum(km_df$event),
  chisq = round(chisq_val, 4),
  df = df_val,
  p_value = signif(p_logrank, 4)
)

write_csv(logrank_tbl, "results/km_ecog_logrank_test.csv")
print(logrank_tbl)
print(med_surv_tbl)

p_km <- ggplot(km_plot_df, aes(x = time, y = surv, color = strata, fill = strata)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.16, color = NA) +
  geom_step(linewidth = 1.0) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  labs(
    title = "Kaplan-Meier Survival by Baseline ECOG Performance Status",
    subtitle = sprintf("NCCTG Lung cohort (n = %d; log-rank p = %s)", nrow(km_df), format.pval(p_logrank, digits = 3)),
    x = "Follow-Up Time (days)",
    y = "Estimated Survival Probability",
    color = "Functional Group",
    fill = "Functional Group"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("results/km_survival_by_ecog.png", plot = p_km, width = 8.2, height = 5.2, dpi = 300)
