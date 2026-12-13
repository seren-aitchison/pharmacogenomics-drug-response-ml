test_that("every results CSV is readable, non-empty and has no all-NA column", {
  csvs <- list.files(results_dir, pattern = "\\.csv$", full.names = TRUE)
  expect_gt(length(csvs), 0)
  for (f in csvs) {
    df <- utils::read.csv(f, check.names = FALSE)
    expect_gt(nrow(df), 0, label = basename(f))
    all_na <- vapply(df, function(col) all(is.na(col)), logical(1))
    expect_false(any(all_na), label = paste(basename(f), "has an all-NA column"))
  }
})

test_that("every results figure is a valid PNG", {
  png_sig <- as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a))
  for (f in list.files(results_dir, pattern = "\\.png$", full.names = TRUE)) {
    expect_identical(readBin(f, "raw", n = 8), png_sig, label = basename(f))
  }
})
