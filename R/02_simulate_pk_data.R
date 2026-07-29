root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
                      winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "utils.R"))
set_project_root(root)
ensure_directories()
configure_rxode_build()

script_name <- "02_simulate_pk_data"
config <- load_yaml("config/simulation_config.yml")
truth <- load_yaml("config/simulation_truth.yml")
subjects <- readr::read_csv(project_path("data", "simulation", "simulated_covariates.csv"),
                            show_col_types = FALSE)
log_message(script_name, "Simulating two-compartment oral PK data with rxode2")

assert_that(nrow(subjects) == config$design$n_subjects, "Unexpected number of subjects")
set.seed(config$seeds$sampling)

make_rich_times <- function(nominal, jitter_fraction) {
  lower <- nominal * (1 - jitter_fraction)
  upper <- nominal * (1 + jitter_fraction)
  stats::runif(length(nominal), min = lower, max = upper)
}

make_sparse_times <- function(windows) {
  vapply(windows, function(bounds) stats::runif(1, bounds[[1]], bounds[[2]]), numeric(1))
}

events_list <- vector("list", nrow(subjects))
rich_nominal <- unlist(config$sampling$rich_nominal_hours)
sparse_windows <- config$sampling$sparse_windows_hours

for (i in seq_len(nrow(subjects))) {
  subject <- subjects[i, ]
  if (subject$SAMPLING == "rich") {
    obs_time <- make_rich_times(rich_nominal, config$sampling$rich_jitter_fraction)
    nominal_time <- rich_nominal
    window_name <- paste0("nominal_", rich_nominal, "h")
  } else {
    obs_time <- make_sparse_times(sparse_windows)
    nominal_time <- vapply(sparse_windows, function(x) mean(unlist(x)), numeric(1))
    window_name <- names(sparse_windows)
  }

  dose_row <- data.frame(
    ID = subject$ID, TIME = 0, TAD = 0, NOMINAL_TIME = 0,
    TIME_WINDOW = "dose", AMT = subject$DOSE, EVID = 1L, CMT = 1L
  )
  obs_rows <- data.frame(
    ID = subject$ID, TIME = sort(obs_time), TAD = sort(obs_time),
    NOMINAL_TIME = nominal_time[order(obs_time)],
    TIME_WINDOW = window_name[order(obs_time)],
    AMT = 0, EVID = 0L, CMT = 2L
  )
  events_list[[i]] <- rbind(dose_row, obs_rows)
}

events <- dplyr::bind_rows(events_list) |>
  dplyr::left_join(subjects, by = "ID") |>
  dplyr::arrange(.data$ID, .data$TIME, dplyr::desc(.data$EVID))

set.seed(config$seeds$residual)
iiv_cv <- unlist(truth$iiv$cv)
eta_sd <- cv_to_log_sd(iiv_cv)

subject_truth <- subjects |>
  dplyr::mutate(
    ETA_CL = stats::rnorm(dplyr::n(), 0, eta_sd[["CL"]]),
    ETA_Vc = stats::rnorm(dplyr::n(), 0, eta_sd[["Vc"]]),
    ETA_KA = stats::rnorm(dplyr::n(), 0, eta_sd[["KA"]]),
    CYP_FACTOR = unlist(truth$covariate_model$cyp_factor)[.data$CYP],
    FOOD_FACTOR = unlist(truth$covariate_model$food_factor_KA)[.data$FOOD],
    CL = truth$structural_model$CL_L_h *
      (.data$WT / truth$covariate_model$wt_reference_kg)^truth$covariate_model$wt_exponent_CL *
      (.data$eGFR / truth$covariate_model$egfr_reference_ml_min_1_73m2)^truth$covariate_model$theta_RF *
      .data$CYP_FACTOR * exp(.data$ETA_CL),
    Vc = truth$structural_model$Vc_L *
      (.data$WT / truth$covariate_model$wt_reference_kg)^truth$covariate_model$wt_exponent_Vc *
      exp(.data$ETA_Vc),
    Q = truth$structural_model$Q_L_h,
    Vp = truth$structural_model$Vp_L,
    KA = truth$structural_model$KA_h_1 * .data$FOOD_FACTOR * exp(.data$ETA_KA)
  )

write_csv_safe(subject_truth, "data/simulation/subject_truth.csv")

pk_model <- rxode2::rxode2({
  d/dt(depot) = -KA * depot
  d/dt(central) = KA * depot - (CL + Q) / Vc * central + Q / Vp * peripheral
  d/dt(peripheral) = Q / Vc * central - Q / Vp * peripheral
  IPRED = central / Vc
})

rx_events <- events |>
  dplyr::select(ID, TIME, EVID, AMT, CMT)
individual_parameters <- subject_truth |>
  dplyr::select(ID, CL, Vc, Q, Vp, KA)

solution <- rxode2::rxSolve(
  pk_model,
  events = rx_events,
  iCov = individual_parameters,
  addDosing = TRUE,
  returnType = "data.frame",
  amountUnits = "mg",
  timeUnits = "hours"
)
names(solution) <- toupper(names(solution))
solution$ID <- as.integer(as.character(solution$ID))

predictions <- solution |>
  dplyr::transmute(ID, TIME = round(.data$TIME, 10), IPRED = .data$IPRED)
events <- events |>
  dplyr::mutate(TIME_KEY = round(.data$TIME, 10)) |>
  dplyr::left_join(predictions, by = c("ID", "TIME_KEY" = "TIME")) |>
  dplyr::select(-TIME_KEY)

assert_that(all(is.finite(events$IPRED)), "rxode2 returned missing or non-finite predictions")
assert_that(all(events$IPRED >= 0), "rxode2 returned negative predictions")

simulate_positive_combined_error <- function(ipred, proportional_sd, additive_sd, max_tries = 50L) {
  n <- length(ipred)
  value <- ipred + proportional_sd * ipred * stats::rnorm(n) + additive_sd * stats::rnorm(n)
  bad <- which(!is.finite(value) | value <= 0)
  tries <- 0L
  while (length(bad) > 0L && tries < max_tries) {
    value[bad] <- ipred[bad] +
      proportional_sd * ipred[bad] * stats::rnorm(length(bad)) +
      additive_sd * stats::rnorm(length(bad))
    bad <- which(!is.finite(value) | value <= 0)
    tries <- tries + 1L
  }
  assert_that(length(bad) == 0L, "Could not generate positive concentrations after bounded resampling")
  value
}

obs_idx <- which(events$EVID == 0L)
events$DV <- NA_real_
events$DV[obs_idx] <- simulate_positive_combined_error(
  events$IPRED[obs_idx],
  truth$residual_error$proportional_sd,
  truth$residual_error$additive_sd_mg_l
)
events$LLOQ <- config$assay$lloq_mg_l
events$BLQ <- as.integer(events$EVID == 0L & events$DV < events$LLOQ)
events$MDV <- as.integer(events$EVID == 1L)

raw_data <- events |>
  dplyr::mutate(
    TIME = round(.data$TIME, 6),
    TAD = round(.data$TAD, 6),
    NOMINAL_TIME = round(.data$NOMINAL_TIME, 6),
    DV = round(.data$DV, 8)
  ) |>
  dplyr::select(
    ID, TIME, TAD, NOMINAL_TIME, TIME_WINDOW,
    AMT, EVID, CMT, DV, MDV, LLOQ, BLQ,
    DOSE, WT, eGFR, CYP, FOOD, SAMPLING
  )

expected_observations <- sum(subjects$SAMPLING == "rich") * length(rich_nominal) +
  sum(subjects$SAMPLING == "sparse") * length(sparse_windows)
assert_that(sum(raw_data$EVID == 0L) == expected_observations, "Unexpected observation count")
assert_that(all(raw_data$DV[raw_data$EVID == 0L] > 0), "Non-positive observed concentration generated")

write_csv_safe(raw_data, "data/raw/simulated_pk_data.csv")
log_message(
  script_name,
  sprintf(
    "Simulation complete: %d subjects, %d records, %d observations, BLQ %.2f%%",
    dplyr::n_distinct(raw_data$ID), nrow(raw_data), sum(raw_data$EVID == 0L),
    100 * mean(raw_data$BLQ[raw_data$EVID == 0L])
  )
)

