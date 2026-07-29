root <- normalizePath(
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/", mustWork = TRUE
)
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "phase2_utils.R"))
set_project_root(root)
ensure_directories()
check_phase2_packages()

flags <- phase2_flags()
suffix <- phase2_suffix(flags$debug)
analysis_data <- prepare_phase2_data(flags$debug)

fit_1c <- readRDS(phase2_fit_path("model_1c_base", flags$debug))
fit_2c <- readRDS(phase2_fit_path("model_2c_base", flags$debug))

comparison <- rbind(
  model_comparison_row(
    fit_1c, "S1_1C_combined_full_IIV", "1-compartment",
    "combined2", "CL, V, KA",
    "Structural candidate S1"
  ),
  model_comparison_row(
    fit_2c, "S2_2C_combined_full_IIV", "2-compartment",
    "combined2", "CL, Vc, KA",
    "Structural candidate S2"
  )
)
comparison <- add_delta_ofv(comparison)
write_csv_safe(
  comparison,
  file.path("output", "tables", paste0("structural_model_comparison", suffix, ".csv"))
)

diagnostic_metrics <- rbind(
  fit_diagnostic_metrics(fit_1c, analysis_data, "S1_1C_combined_full_IIV"),
  fit_diagnostic_metrics(fit_2c, analysis_data, "S2_2C_combined_full_IIV")
)
write_csv_safe(
  diagnostic_metrics,
  file.path("output", "tables", paste0("structural_diagnostic_metrics", suffix, ".csv"))
)

create_phase2_diagnostic_plots(fit_1c, analysis_data, paste0("model_1c_base", suffix))
create_phase2_diagnostic_plots(fit_2c, analysis_data, paste0("model_2c_base", suffix))

assessment <- c(
  "Structural model assessment",
  "===========================",
  "",
  "The decision must integrate likelihood, residual patterns, individual fits,",
  "parameter precision, eta shrinkage, covariance/gradient diagnostics, and",
  "pharmacological plausibility. OFV alone is not a selection rule.",
  "",
  sprintf(
    "S1 status: %s; OFV %.3f; max RSE %.1f%%; max eta shrinkage %.1f%%.",
    comparison$convergence[1], comparison$OFV[1], comparison$max_RSE_pct[1],
    comparison$max_eta_shrinkage_pct[1]
  ),
  sprintf(
    "S2 status: %s; OFV %.3f; max RSE %.1f%%; max eta shrinkage %.1f%%.",
    comparison$convergence[2], comparison$OFV[2], comparison$max_RSE_pct[2],
    comparison$max_eta_shrinkage_pct[2]
  ),
  "",
  "Review the saved residual and representative-individual plots before adopting",
  "the 2-compartment model. A lower OFV supports but does not establish 2C behavior."
)
writeLines(
  assessment,
  project_path("output", "tables", paste0("structural_model_assessment", suffix, ".txt"))
)
log_message("07_compare_structural_models", "Structural comparison and diagnostics completed.")
