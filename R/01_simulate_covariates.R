root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
                      winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "utils.R"))
set_project_root(root)
ensure_directories()

script_name <- "01_simulate_covariates"
config <- load_yaml("config/simulation_config.yml")
set.seed(config$seeds$covariates)
log_message(script_name, "Generating randomized design and subject covariates")

n <- config$design$n_subjects
doses <- unlist(config$design$doses_mg)
assert_that(n == length(doses) * config$design$subjects_per_dose,
            "n_subjects must equal number of doses times subjects_per_dose")

subjects <- data.frame(
  ID = seq_len(n),
  DOSE = rep(doses, each = config$design$subjects_per_dose)
)

subjects$FOOD <- NA_character_
subjects$CYP <- NA_character_
subjects$SAMPLING <- "sparse"

for (dose in doses) {
  idx <- which(subjects$DOSE == dose)
  subjects$FOOD[idx] <- sample(rep(config$design$food_levels, each = length(idx) / 2))

  cyp_vector <- unlist(Map(
    rep,
    names(config$design$cyp_counts_per_dose),
    unlist(config$design$cyp_counts_per_dose)
  ), use.names = FALSE)
  assert_that(length(cyp_vector) == length(idx), "CYP counts per dose do not sum to subjects_per_dose")
  subjects$CYP[idx] <- sample(cyp_vector)

  for (food in config$design$food_levels) {
    food_idx <- idx[subjects$FOOD[idx] == food]
    n_rich_food <- config$design$rich_per_dose / length(config$design$food_levels)
    rich_idx <- sample(food_idx, n_rich_food)
    subjects$SAMPLING[rich_idx] <- "rich"
  }
}

wt_cfg <- config$covariates$wt_kg
egfr_cfg <- config$covariates$egfr_ml_min_1_73m2

subjects$WT <- rtrunclnorm_simple(
  n, median = wt_cfg$median_target, log_sd = wt_cfg$log_sd,
  lower = wt_cfg$min, upper = wt_cfg$max
)
subjects$WT <- rescale_median_bounded(
  subjects$WT, wt_cfg$median_target, wt_cfg$min, wt_cfg$max, multiplicative = TRUE
)

subjects$eGFR <- rtruncnorm_simple(
  n, mean = egfr_cfg$median_target, sd = egfr_cfg$sd,
  lower = egfr_cfg$min, upper = egfr_cfg$max
)
subjects$eGFR <- rescale_median_bounded(
  subjects$eGFR, egfr_cfg$median_target, egfr_cfg$min, egfr_cfg$max, multiplicative = FALSE
)

subjects$WT <- round(subjects$WT, 2)
subjects$eGFR <- round(subjects$eGFR, 2)
subjects <- subjects[order(subjects$ID), c("ID", "DOSE", "FOOD", "CYP", "SAMPLING", "WT", "eGFR")]

assert_that(nrow(subjects) == n && length(unique(subjects$ID)) == n, "Subject IDs are not unique")
assert_that(all(subjects$WT >= wt_cfg$min & subjects$WT <= wt_cfg$max), "WT outside configured range")
assert_that(all(subjects$eGFR >= egfr_cfg$min & subjects$eGFR <= egfr_cfg$max), "eGFR outside configured range")
assert_that(all(table(subjects$DOSE) == config$design$subjects_per_dose), "Dose allocation is unbalanced")
assert_that(all(table(subjects$DOSE, subjects$FOOD) == config$design$subjects_per_dose / 2),
            "Food allocation is not balanced within dose")
assert_that(all(table(subjects$DOSE, subjects$SAMPLING)[, "rich"] == config$design$rich_per_dose),
            "Rich sampling allocation is incorrect")

write_csv_safe(subjects, "data/simulation/simulated_covariates.csv")
log_message(
  script_name,
  sprintf(
    "Generated %d subjects; WT median %.2f kg; eGFR median %.2f mL/min/1.73m2",
    nrow(subjects), stats::median(subjects$WT), stats::median(subjects$eGFR)
  )
)

