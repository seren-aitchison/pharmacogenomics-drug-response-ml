library(tidyverse)
library(survival)

dir.create("data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Load NCCTG Lung Cancer cohort (clinical & performance status features)
raw_df <- as_tibble(survival::lung)

# Save a local snapshot inside data/ (gitignored) so downstream scripts read a static input
write_csv(raw_df, "data/ncctg_lung_raw.csv")

# Audit dimensions, data types, and missingness per column
qc_summary <- tibble(
  column = names(raw_df),
  data_type = map_chr(raw_df, ~ paste(class(.x), collapse = ",")),
  n_total = nrow(raw_df),
  n_missing = map_int(raw_df, ~ sum(is.na(.x))),
  pct_missing = round(map_dbl(raw_df, ~ mean(is.na(.x)) * 100), 2),
  n_unique_non_na = map_int(raw_df, ~ dplyr::n_distinct(.x[!is.na(.x)]))
)

write_csv(qc_summary, "results/qc_column_audit.csv")
print(qc_summary)

# Cohort-level QC metrics
cohort_qc <- tibble(
  n_subjects = nrow(raw_df),
  n_features = ncol(raw_df),
  complete_rows = sum(complete.cases(raw_df)),
  pct_complete_rows = round(mean(complete.cases(raw_df)) * 100, 2),
  median_survival_time = median(raw_df$time, na.rm = TRUE),
  event_rate_pct = round(mean(raw_df$status == 2, na.rm = TRUE) * 100, 2)
)

write_csv(cohort_qc, "results/qc_cohort_overview.csv")

# Plot missingness across variables
p_qc <- ggplot(qc_summary, aes(x = reorder(column, pct_missing), y = pct_missing)) +
  geom_col(fill = "#2b5c8f", width = 0.65) +
  geom_text(aes(label = sprintf("%.1f%%", pct_missing)), hjust = -0.1, size = 3.2) +
  coord_flip(ylim = c(0, max(qc_summary$pct_missing, na.rm = TRUE) + 8)) +
  labs(
    title = "Cohort Feature Missingness Audit (NCCTG Lung Dataset)",
    subtitle = sprintf("N = %d subjects across %d variables prior to imputation/filtering", nrow(raw_df), ncol(raw_df)),
    x = "Variable",
    y = "Missing Values (%)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/qc_missingness_audit.png", plot = p_qc, width = 8, height = 4.8, dpi = 300)
