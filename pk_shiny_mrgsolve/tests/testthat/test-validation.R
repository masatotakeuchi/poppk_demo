testthat::test_that("invalid inputs are rejected with understandable messages", {
  base <- pk_default_values("pk_2c_linear")

  invalid_cases <- list(
    list(field = "dose", value = 0, pattern = "Dose"),
    list(field = "f", value = 0, pattern = "F"),
    list(field = "f", value = 1.1, pattern = "F"),
    list(field = "KA", value = 0, pattern = "KA"),
    list(field = "CL", value = -1, pattern = "CL"),
    list(field = "VC", value = 0, pattern = "VC"),
    list(field = "Q", value = -0.1, pattern = "Q"),
    list(field = "VP", value = 0, pattern = "VP"),
    list(field = "end_time", value = 0, pattern = "end time"),
    list(field = "delta", value = 0, pattern = "output interval"),
    list(field = "delta", value = base$end_time, pattern = "output interval"),
    list(field = "dose", value = NA_real_, pattern = "Dose"),
    list(field = "dose", value = "one hundred", pattern = "数値")
  )

  for (case in invalid_cases) {
    values <- base
    values[[case$field]] <- case$value
    testthat::expect_error(
      validate_simulation_inputs("pk_2c_linear", values),
      case$pattern
    )
  }

  mm_elim <- pk_default_values("pk_1c_mm_elimination")
  mm_elim$VMAX <- 0
  testthat::expect_error(validate_simulation_inputs("pk_1c_mm_elimination", mm_elim), "VMAX")
  mm_elim <- pk_default_values("pk_1c_mm_elimination")
  mm_elim$KM <- 0
  testthat::expect_error(validate_simulation_inputs("pk_1c_mm_elimination", mm_elim), "KM")

  mm_abs <- pk_default_values("pk_1c_saturable_absorption")
  mm_abs$VMAXA <- 0
  testthat::expect_error(validate_simulation_inputs("pk_1c_saturable_absorption", mm_abs), "VMAXA")
  mm_abs <- pk_default_values("pk_1c_saturable_absorption")
  mm_abs$KMA <- 0
  testthat::expect_error(validate_simulation_inputs("pk_1c_saturable_absorption", mm_abs), "KMA")

  missing_dose <- pk_default_values("pk_1c_linear")
  missing_dose$dose <- NULL
  testthat::expect_error(validate_simulation_inputs("pk_1c_linear", missing_dose), "Dose.*必須")
})
