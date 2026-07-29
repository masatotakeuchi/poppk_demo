root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
                      winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "utils.R"))
set_project_root(root)
ensure_directories()

script_name <- "03_prepare_analysis_data"
config <- load_yaml("config/simulation_config.yml")
raw_data <- readr::read_csv(project_path("data", "raw", "simulated_pk_data.csv"),
                            show_col_types = FALSE)
log_message(script_name, "Checking clean simulation data and preparing analysis dataset")

key_counts <- raw_data |>
  dplyr::count(.data$ID, .data$TIME, .data$EVID, name = "N")

clean_checks <- data.frame(
  check = c(
    "subject_count", "record_key_unique", "nonnegative_time",
    "one_dose_per_subject", "observation_dv_positive",
    "wt_complete_and_in_range", "egfr_complete_and_in_range",
    "dose_set_expected", "food_set_expected", "cyp_set_expected"
  ),
  passed = c(
    dplyr::n_distinct(raw_data$ID) == config$design$n_subjects,
    all(key_counts$N == 1L),
    all(raw_data$TIME >= 0 & raw_data$TAD >= 0),
    all((raw_data |> dplyr::filter(.data$EVID == 1L) |> dplyr::count(.data$ID))$n == 1L),
    all(raw_data$DV[raw_data$EVID == 0L] > 0),
    all(!is.na(raw_data$WT) & raw_data$WT >= config$covariates$wt_kg$min &
          raw_data$WT <= config$covariates$wt_kg$max),
    all(!is.na(raw_data$eGFR) & raw_data$eGFR >= config$covariates$egfr_ml_min_1_73m2$min &
          raw_data$eGFR <= config$covariates$egfr_ml_min_1_73m2$max),
    setequal(unique(raw_data$DOSE), unlist(config$design$doses_mg)),
    setequal(unique(raw_data$FOOD), unlist(config$design$food_levels)),
    setequal(unique(raw_data$CYP), names(config$design$cyp_counts_per_dose))
  )
)
write_csv_safe(clean_checks, "output/tables/clean_data_checks.csv")
assert_that(all(clean_checks$passed), "At least one clean-data check failed; see clean_data_checks.csv")

analysis_data <- raw_data |>
  dplyr::mutate(
    DV_RAW = .data$DV,
    DV = dplyr::if_else(.data$EVID == 0L & .data$BLQ == 0L, .data$DV, NA_real_),
    MDV = dplyr::if_else(.data$EVID == 0L & .data$BLQ == 0L, 0L, 1L),
    LNDV = dplyr::if_else(.data$MDV == 0L, log(.data$DV), NA_real_),
    DOSE_NORM_DV = dplyr::if_else(.data$EVID == 0L, .data$DV_RAW / .data$DOSE, NA_real_),
    TIME_BIN = as.character(time_window(.data$TIME))
  ) |>
  dplyr::arrange(.data$ID, .data$TIME, dplyr::desc(.data$EVID)) |>
  dplyr::select(
    ID, TIME, TAD, NOMINAL_TIME, TIME_WINDOW, TIME_BIN,
    AMT, EVID, CMT, DV, DV_RAW, LNDV, MDV, LLOQ, BLQ, DOSE_NORM_DV,
    DOSE, WT, eGFR, CYP, FOOD, SAMPLING
  )

write_csv_safe(analysis_data, "data/derived/analysis_dataset.csv")

data_dictionary <- data.frame(
  variable = c(
    "ID", "TIME", "TAD", "NOMINAL_TIME", "TIME_WINDOW", "TIME_BIN",
    "AMT", "EVID", "CMT", "DV", "DV_RAW", "LNDV", "MDV", "LLOQ", "BLQ",
    "DOSE_NORM_DV", "DOSE", "WT", "eGFR", "CYP", "FOOD", "SAMPLING"
  ),
  unit = c(
    "-", "h", "h", "h", "-", "-", "mg", "-", "-", "mg/L", "mg/L", "log(mg/L)",
    "-", "mg/L", "-", "(mg/L)/mg", "mg", "kg", "mL/min/1.73m2", "-", "-", "-"
  ),
  description = c(
    "Subject identifier", "Actual time since dose", "Time after dose",
    "Nominal sampling time or window midpoint", "Sampling window label", "Common EDA time bin",
    "Dose amount on dosing records", "Event ID: 1 dose, 0 observation",
    "Compartment: 1 depot dose, 2 central observation",
    "Analysis concentration; BLQ values are missing (M1 handling)",
    "Generated positive concentration retained for BLQ summaries",
    "Natural log of analysis concentration", "Missing dependent variable flag",
    "Lower limit of quantification", "Below-quantification flag",
    "Observed concentration divided by randomized dose", "Randomized dose",
    "Baseline body weight", "Baseline estimated glomerular filtration rate",
    "CYP phenotype: EM, IM, or PM", "Food condition: fasted or fed",
    "Sampling design: rich or sparse"
  )
)
write_csv_safe(data_dictionary, "data/derived/data_dictionary.csv")

set.seed(config$seeds$qc)
qc_data <- raw_data |>
  dplyr::mutate(QC_ISSUE = NA_character_)
obs_rows <- which(qc_data$EVID == 0L)
targets <- sample(obs_rows, 5L)

qc_data$TIME[targets[1]] <- -2
qc_data$TAD[targets[1]] <- -2
qc_data$QC_ISSUE[targets[1]] <- "SAMPLING_TIME_INPUT_ERROR"

qc_data$DV[targets[2]] <- qc_data$DV[targets[2]] * 1000
qc_data$QC_ISSUE[targets[2]] <- "CONCENTRATION_1000X"

qc_data$TAD[targets[3]] <- -0.25
qc_data$TIME[targets[3]] <- 0.25
qc_data$QC_ISSUE[targets[3]] <- "PREDOSE_SAMPLE_WITH_POSITIVE_TIME"

qc_data$WT[targets[4]] <- NA_real_
qc_data$QC_ISSUE[targets[4]] <- "MISSING_COVARIATE"

qc_data$eGFR[targets[5]] <- 300
qc_data$QC_ISSUE[targets[5]] <- "EGFR_OUT_OF_RANGE"

duplicate_row <- qc_data[targets[2], ]
duplicate_row$QC_ISSUE <- "DUPLICATE_RECORD"
qc_data <- dplyr::bind_rows(qc_data, duplicate_row)
qc_data$QC_ROW <- seq_len(nrow(qc_data))

qc_manifest <- qc_data |>
  dplyr::filter(!is.na(.data$QC_ISSUE)) |>
  dplyr::select(QC_ROW, ID, TIME, EVID, QC_ISSUE)

write_csv_safe(qc_data, "data/qc/simulated_pk_data_with_qc_issues.csv")
write_csv_safe(qc_manifest, "data/qc/qc_issue_manifest.csv")

log_message(
  script_name,
  sprintf(
    "Analysis dataset prepared: %d records; %d BLQ observations handled as MDV=1; QC teaching file has %d deliberate issues",
    nrow(analysis_data), sum(analysis_data$BLQ == 1L), nrow(qc_manifest)
  )
)

