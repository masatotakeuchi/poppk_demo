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
data <- prepare_phase2_data(flags$debug)
source(project_path("models", "model_2c_base.R"))

fit <- fit_phase2_model(
  model_2c_base, data, "model_2c_base",
  debug = flags$debug, force = flags$force
)
write_fit_component_tables(fit, "model_2c_base", flags$debug)
log_message("06_fit_2c_base", "Completed model_2c_base.")
