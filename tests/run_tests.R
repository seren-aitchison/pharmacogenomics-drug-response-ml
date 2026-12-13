# Run from the repository root: Rscript tests/run_tests.R
if (!requireNamespace("testthat", quietly = TRUE)) {
  stop("Install testthat first: install.packages(\"testthat\")", call. = FALSE)
}
Sys.setenv(RESULTS_DIR = normalizePath("results", mustWork = TRUE))
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
