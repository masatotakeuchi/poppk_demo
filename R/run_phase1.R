root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
                      winslash = "/", mustWork = TRUE)

scripts <- file.path(root, "R", c(
  "00_check_environment.R",
  "01_simulate_covariates.R",
  "02_simulate_pk_data.R",
  "03_prepare_analysis_data.R",
  "04_eda.R"
))

rscript <- file.path(R.home("bin"), "Rscript")
for (script in scripts) {
  cat(sprintf("\n==> %s\n", basename(script)))
  status <- system2(rscript, script)
  if (!identical(status, 0L)) {
    stop(sprintf("Phase 1 stopped because %s returned status %s", basename(script), status), call. = FALSE)
  }
}

cat("\nPhase 1 completed successfully.\n")

