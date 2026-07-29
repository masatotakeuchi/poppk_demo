if (!requireNamespace("testthat", quietly = TRUE)) {
  stop("Package 'testthat' is required to run the tests. It is not installed automatically.", call. = FALSE)
}

testthat::test_dir(file.path("tests", "testthat"), reporter = "summary")

