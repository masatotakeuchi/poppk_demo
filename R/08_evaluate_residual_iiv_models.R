root <- normalizePath(
  file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/", mustWork = TRUE
)
source(file.path(root, "R", "utils.R"))
source(file.path(root, "R", "phase2_utils.R"))
set_project_root(root)
ensure_directories()
configure_rxode_build()
check_phase2_packages()

flags <- phase2_flags()
suffix <- phase2_suffix(flags$debug)
data <- prepare_phase2_data(flags$debug)

source(project_path("models", "model_2c_residual_additive.R"))
source(project_path("models", "model_2c_residual_proportional.R"))
source(project_path("models", "model_2c_iiv_cl.R"))
source(project_path("models", "model_2c_iiv_cl_vc.R"))
source(project_path("models", "model_2c_iiv_cl_vc_ka.R"))
source(project_path("models", "model_2c_iiv_correlated.R"))

fit_combined <- readRDS(phase2_fit_path("model_2c_base", flags$debug))
fit_additive <- fit_phase2_model(
  model_2c_residual_additive, data, "model_2c_residual_additive",
  debug = flags$debug, force = flags$force
)
fit_proportional <- fit_phase2_model(
  model_2c_residual_proportional, data, "model_2c_residual_proportional",
  debug = flags$debug, force = flags$force
)

residual_comparison <- rbind(
  model_comparison_row(
    fit_additive, "R1_2C_additive", "2-compartment",
    "additive", "CL, Vc, KA", "Residual error candidate"
  ),
  model_comparison_row(
    fit_proportional, "R2_2C_proportional", "2-compartment",
    "proportional", "CL, Vc, KA", "Residual error candidate"
  ),
  model_comparison_row(
    fit_combined, "R3_2C_combined", "2-compartment",
    "combined2", "CL, Vc, KA", "Residual error candidate; same fit as structural S2"
  )
)
residual_comparison <- add_delta_ofv(residual_comparison)
write_csv_safe(
  residual_comparison,
  file.path("output", "tables", paste0("residual_error_model_comparison", suffix, ".csv"))
)

fit_iiv_cl <- fit_phase2_model(
  model_2c_iiv_cl, data, "model_2c_iiv_cl",
  debug = flags$debug, force = flags$force
)
fit_iiv_cl_vc <- fit_phase2_model(
  model_2c_iiv_cl_vc, data, "model_2c_iiv_cl_vc",
  debug = flags$debug, force = flags$force
)
fit_iiv_correlated <- fit_phase2_model(
  model_2c_iiv_correlated, data, "model_2c_iiv_correlated",
  debug = flags$debug, force = flags$force
)

iiv_comparison <- rbind(
  model_comparison_row(
    fit_iiv_cl, "I1_2C_IIV_CL", "2-compartment",
    "combined2", "CL", "IIV candidate"
  ),
  model_comparison_row(
    fit_iiv_cl_vc, "I2_2C_IIV_CL_Vc", "2-compartment",
    "combined2", "CL, Vc", "IIV candidate"
  ),
  model_comparison_row(
    fit_combined, "I3_2C_IIV_CL_Vc_KA", "2-compartment",
    "combined2", "CL, Vc, KA",
    "IIV candidate; model_2c_iiv_cl_vc_ka.R is the explicit matching definition"
  ),
  model_comparison_row(
    fit_iiv_correlated, "I4_2C_IIV_CL_Vc_corr_KA", "2-compartment",
    "combined2", "CL, Vc, KA; corr(CL,Vc)", "Correlated IIV sensitivity candidate"
  )
)
iiv_comparison <- add_delta_ofv(iiv_comparison)
write_csv_safe(
  iiv_comparison,
  file.path("output", "tables", paste0("iiv_model_comparison", suffix, ".csv"))
)

all_new_fits <- list(
  model_2c_residual_additive = fit_additive,
  model_2c_residual_proportional = fit_proportional,
  model_2c_iiv_cl = fit_iiv_cl,
  model_2c_iiv_cl_vc = fit_iiv_cl_vc,
  model_2c_iiv_correlated = fit_iiv_correlated
)
for (name in names(all_new_fits)) {
  write_fit_component_tables(all_new_fits[[name]], name, flags$debug)
  create_phase2_diagnostic_plots(
    all_new_fits[[name]], data, paste0(name, suffix)
  )
}

diagnostic_metrics <- do.call(rbind, lapply(names(all_new_fits), function(name) {
  fit_diagnostic_metrics(all_new_fits[[name]], data, name)
}))
diagnostic_metrics <- rbind(
  diagnostic_metrics,
  fit_diagnostic_metrics(fit_combined, data, "model_2c_base")
)
write_csv_safe(
  diagnostic_metrics,
  file.path("output", "tables", paste0("residual_iiv_diagnostic_metrics", suffix, ".csv"))
)
log_message("08_evaluate_residual_iiv_models", "Residual-error and IIV comparisons completed.")
