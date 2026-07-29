PK_TEST_APP_DIR <- normalizePath(testthat::test_path("..", ".."), winslash = "/", mustWork = TRUE)

source(file.path(PK_TEST_APP_DIR, "R", "model_definitions.R"))
source(file.path(PK_TEST_APP_DIR, "R", "input_validation.R"))
source(file.path(PK_TEST_APP_DIR, "R", "load_models.R"))
source(file.path(PK_TEST_APP_DIR, "R", "run_simulation.R"))
source(file.path(PK_TEST_APP_DIR, "R", "calculate_metrics.R"))
source(file.path(PK_TEST_APP_DIR, "R", "scenario_comparison.R"))

PK_TEST_MODELS <- NULL
if (requireNamespace("mrgsolve", quietly = TRUE)) {
  PK_TEST_MODELS <- load_pk_models(PK_TEST_APP_DIR, quiet = TRUE)
}

skip_without_mrgsolve <- function() {
  testthat::skip_if_not_installed("mrgsolve")
  testthat::skip_if(is.null(PK_TEST_MODELS), "mrgsolve models were not compiled")
}

simulate_default <- function(model_id, overrides = list()) {
  values <- utils::modifyList(pk_default_values(model_id), overrides)
  run_pk_simulation(PK_TEST_MODELS, model_id, values)
}
