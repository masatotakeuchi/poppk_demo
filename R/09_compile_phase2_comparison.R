root <- normalizePath(
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/", mustWork = TRUE
)
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "phase2_utils.R"))
set_project_root(root)
ensure_directories()

flags <- phase2_flags()
suffix <- phase2_suffix(flags$debug)
table_paths <- project_path(
  "output", "tables",
  paste0(c(
    "structural_model_comparison",
    "residual_error_model_comparison",
    "iiv_model_comparison"
  ), suffix, ".csv")
)
assert_that(all(file.exists(table_paths)), "One or more Phase 2 comparison tables are missing.")

tables <- lapply(table_paths, function(path) {
  as.data.frame(readr::read_csv(path, show_col_types = FALSE))
})
tables[[1]]$comparison_stage <- "structural"
tables[[2]]$comparison_stage <- "residual error"
tables[[3]]$comparison_stage <- "IIV structure"
comparison <- do.call(rbind, tables)
comparison <- comparison[c(
  "comparison_stage", setdiff(names(comparison), "comparison_stage")
)]
write_csv_safe(
  comparison,
  file.path("output", "tables", paste0("phase2_model_comparison", suffix, ".csv"))
)

high_shrinkage <- is.finite(comparison$max_eta_shrinkage_pct) &
  comparison$max_eta_shrinkage_pct > 30
high_rse <- is.finite(comparison$max_RSE_pct) & comparison$max_RSE_pct > 50
poor_condition <- is.finite(comparison$condition_number) &
  comparison$condition_number > 1000

review <- c(
  "Phase 2 integrated review flags",
  "===============================",
  "",
  "These are review flags, not automatic rejection rules.",
  sprintf("Models with eta shrinkage >30%%: %s",
          paste(comparison$model_name[high_shrinkage], collapse = ", ")),
  sprintf("Models with maximum RSE >50%%: %s",
          paste(comparison$model_name[high_rse], collapse = ", ")),
  sprintf("Models with condition number >1000: %s",
          paste(comparison$model_name[poor_condition], collapse = ", ")),
  "",
  "Selection requires review of residual trends, individual fits, RSE, shrinkage,",
  "covariance/gradient warnings, parameter correlations, and pharmacological",
  "plausibility in addition to OFV/AIC/BIC."
)
writeLines(
  review,
  project_path("output", "tables", paste0("phase2_integrated_review", suffix, ".txt"))
)
log_message("09_compile_phase2_comparison", "Integrated Phase 2 comparison completed.")
