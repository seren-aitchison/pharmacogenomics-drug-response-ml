results_dir <- Sys.getenv("RESULTS_DIR", unset = file.path("..", "..", "results"))

read_result <- function(name) {
  path <- file.path(results_dir, name)
  if (!file.exists(path)) stop("Missing result file: ", path, call. = FALSE)
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

# Exactly one row whose `col` contains `pattern` (fixed string).
row_where <- function(df, col, pattern) {
  hit <- df[grepl(pattern, df[[col]], fixed = TRUE), , drop = FALSE]
  if (nrow(hit) != 1L) {
    stop(sprintf("Expected one row matching '%s' in '%s', found %d", pattern, col, nrow(hit)), call. = FALSE)
  }
  hit
}

expect_unit_interval <- function(x) {
  testthat::expect_true(all(is.finite(x) & x >= 0 & x <= 1))
}
