testthat::test_that("1C linear model agrees with the oral analytical solution", {
  skip_without_mrgsolve()
  values <- pk_default_values("pk_1c_linear")
  values$end_time <- 24
  values$delta <- 0.05
  result <- run_pk_simulation(PK_TEST_MODELS, "pk_1c_linear", values)
  data <- result$data

  elimination_rate <- values$CL / values$V
  analytical <- values$dose * values$f * values$KA /
    (values$V * (values$KA - elimination_rate)) *
    (exp(-elimination_rate * data$time) - exp(-values$KA * data$time))

  testthat::expect_equal(data$CP, analytical, tolerance = 2e-6)
})

testthat::test_that("captured dC/dt agrees with a central finite difference", {
  skip_without_mrgsolve()
  result <- simulate_default("pk_2c_linear", list(end_time = 12, delta = 0.01))
  data <- result$data
  numerical <- (data$CP[3:nrow(data)] - data$CP[1:(nrow(data) - 2L)]) /
    (data$time[3:nrow(data)] - data$time[1:(nrow(data) - 2L)])
  captured <- data$DCDT[2:(nrow(data) - 1L)]
  comparison_time <- data$time[2:(nrow(data) - 1L)]
  keep <- comparison_time > 0.05 & comparison_time < max(data$time) - 0.01

  testthat::expect_lt(max(abs(numerical[keep] - captured[keep])), 2e-3)
})

testthat::test_that("mass balance holds with F equal to one", {
  skip_without_mrgsolve()
  for (model_id in names(PK_MODEL_DEFINITIONS)) {
    result <- simulate_default(model_id, list(f = 1, end_time = 48, delta = 0.1))
    testthat::expect_lt(
      max(abs(result$data$MASS_BALANCE_ERROR)),
      1e-5,
      label = paste(model_id, "mass-balance error")
    )
  }
})

testthat::test_that("all models avoid materially negative amounts and concentrations", {
  skip_without_mrgsolve()
  for (model_id in names(PK_MODEL_DEFINITIONS)) {
    result <- simulate_default(model_id)
    tested <- result$data[c("AGUT", "ACENT", "APERI", "AELIM", "CP", "CPP")]
    testthat::expect_gte(
      min(as.matrix(tested)),
      -1e-7,
      label = paste(model_id, "minimum state or concentration")
    )
  }
})

testthat::test_that("MM elimination approaches linear elimination at low concentration", {
  skip_without_mrgsolve()
  common <- list(dose = 0.01, f = 1, end_time = 12, delta = 0.05)
  linear <- simulate_default(
    "pk_1c_linear",
    c(common, list(KA = 1.2, CL = 5, V = 20))
  )
  mm <- simulate_default(
    "pk_1c_mm_elimination",
    c(common, list(KA = 1.2, V = 20, VMAX = 10, KM = 2))
  )

  relative_difference <- max(abs(linear$data$CP - mm$data$CP)) / max(linear$data$CP)
  testthat::expect_lt(relative_difference, 1e-3)
})

testthat::test_that("MM elimination approaches VMAX at high concentration", {
  skip_without_mrgsolve()
  result <- simulate_default(
    "pk_1c_mm_elimination",
    list(dose = 1e6, end_time = 2, delta = 0.002, VMAX = 20, KM = 2)
  )
  testthat::expect_gt(max(result$data$RELIM) / 20, 0.999)
})

testthat::test_that("saturable absorption approaches first-order absorption at low depot amount", {
  skip_without_mrgsolve()
  result <- simulate_default(
    "pk_1c_saturable_absorption",
    list(dose = 0.01, end_time = 1, delta = 0.01, VMAXA = 100, KMA = 100)
  )
  post_dose <- result$data[1, ]
  apparent_ka <- post_dose$RABS / post_dose$AGUT
  testthat::expect_equal(apparent_ka, 1, tolerance = 2e-4)
})

testthat::test_that("saturable absorption approaches VMAXA at high depot amount", {
  skip_without_mrgsolve()
  result <- simulate_default(
    "pk_1c_saturable_absorption",
    list(dose = 1e6, end_time = 0.1, delta = 0.001, VMAXA = 100, KMA = 100)
  )
  testthat::expect_gt(max(result$data$RABS) / 100, 0.999)
})

testthat::test_that("all default models simulate successfully", {
  skip_without_mrgsolve()
  for (model_id in names(PK_MODEL_DEFINITIONS)) {
    result <- simulate_default(model_id)
    testthat::expect_true(nrow(result$data) > 2L)
    testthat::expect_true(all(is.finite(result$data$CP)))
    testthat::expect_lt(
      max(abs(result$data$DCDT - result$data$DCDT_FROM_COMPONENTS)),
      1e-10
    )
  }
})

testthat::test_that("scenario comparison combines models and calculates reference changes", {
  skip_without_mrgsolve()
  reference <- simulate_default("pk_1c_linear", list(dose = 100))
  reference$scenario_label <- "Reference"
  high_dose <- simulate_default("pk_1c_linear", list(dose = 200))
  high_dose$scenario_label <- "High dose"
  two_compartment <- simulate_default("pk_2c_linear", list(dose = 100))
  two_compartment$scenario_label <- "2C"

  scenarios <- list(reference, high_dose, two_compartment)
  metrics <- calculate_comparison_metrics(scenarios)
  combined <- combine_simulation_results(scenarios)

  testthat::expect_equal(nrow(metrics), 3L)
  testthat::expect_equal(metrics$Scenario, c("Reference", "High dose", "2C"))
  testthat::expect_equal(metrics$Cmax_change_pct[1], 0)
  testthat::expect_equal(metrics$AUC_change_pct[1], 0)
  testthat::expect_equal(metrics$Cmax_change_pct[2], 100, tolerance = 1e-5)
  testthat::expect_equal(metrics$AUC_change_pct[2], 100, tolerance = 1e-5)
  testthat::expect_true(all(c("Scenario", "Model", "CP") %in% names(combined)))
  testthat::expect_equal(
    nrow(combined),
    sum(vapply(scenarios, function(x) nrow(x$data), integer(1)))
  )
})
