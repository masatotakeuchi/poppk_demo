root <- normalizePath(
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/", mustWork = TRUE
)
args <- commandArgs(trailingOnly = TRUE)
scripts <- file.path(root, "R", c(
  "05_fit_1c_base.R",
  "06_fit_2c_base.R",
  "07_compare_structural_models.R",
  "08_evaluate_residual_iiv_models.R",
  "09_compile_phase2_comparison.R"
))

rscript <- file.path(R.home("bin"), "Rscript")
for (script in scripts) {
  cat(sprintf("\n==> %s\n", basename(script)))
  status <- system2(rscript, c(script, args))
  if (!identical(status, 0L)) {
    stop(sprintf("Phase 2 stopped because %s returned status %s", basename(script), status), call. = FALSE)
  }
}
cat("\nPhase 2 completed successfully.\n")
