root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
                      winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "utils.R"))
set_project_root(root)
ensure_directories()

script_name <- "04_eda"
data <- readr::read_csv(project_path("data", "derived", "analysis_dataset.csv"),
                        show_col_types = FALSE)
log_message(script_name, "Creating Phase 1 EDA tables and figures")

subject_data <- data |>
  dplyr::distinct(.data$ID, .data$DOSE, .data$FOOD, .data$CYP, .data$SAMPLING, .data$WT, .data$eGFR)
time_bin_levels <- c("0-1 h", ">1-3 h", ">3-8 h", ">8-24 h", ">24-48 h")
obs <- data |>
  dplyr::filter(.data$EVID == 0L) |>
  dplyr::mutate(
    DOSE_F = factor(.data$DOSE),
    FOOD = factor(.data$FOOD, levels = c("fasted", "fed")),
    CYP = factor(.data$CYP, levels = c("EM", "IM", "PM")),
    TIME_BIN = factor(.data$TIME_BIN, levels = time_bin_levels, ordered = TRUE),
    DV_PLOT = pmax(.data$DV_RAW, .data$LLOQ / 2)
  )
rich_obs <- obs |> dplyr::filter(.data$SAMPLING == "rich")

count_table <- dplyr::bind_rows(
  subject_data |> dplyr::count(level = as.character(.data$DOSE), name = "N") |>
    dplyr::mutate(variable = "DOSE_mg"),
  subject_data |> dplyr::count(level = .data$FOOD, name = "N") |>
    dplyr::mutate(variable = "FOOD"),
  subject_data |> dplyr::count(level = .data$CYP, name = "N") |>
    dplyr::mutate(variable = "CYP"),
  subject_data |> dplyr::count(level = .data$SAMPLING, name = "N") |>
    dplyr::mutate(variable = "SAMPLING")
) |>
  dplyr::select(variable, level, N)

within_dose_counts <- dplyr::bind_rows(
  subject_data |>
    dplyr::count(.data$DOSE, level = .data$FOOD, name = "N") |>
    dplyr::mutate(variable = "FOOD"),
  subject_data |>
    dplyr::count(.data$DOSE, level = .data$CYP, name = "N") |>
    dplyr::mutate(variable = "CYP"),
  subject_data |>
    dplyr::count(.data$DOSE, level = .data$SAMPLING, name = "N") |>
    dplyr::mutate(variable = "SAMPLING")
) |>
  dplyr::select(DOSE, variable, level, N)

summary_continuous <- function(x, variable, unit) {
  data.frame(
    variable = variable, unit = unit, N = sum(!is.na(x)),
    mean = mean(x, na.rm = TRUE), sd = stats::sd(x, na.rm = TRUE),
    min = min(x, na.rm = TRUE), q1 = stats::quantile(x, 0.25, na.rm = TRUE),
    median = stats::median(x, na.rm = TRUE), q3 = stats::quantile(x, 0.75, na.rm = TRUE),
    max = max(x, na.rm = TRUE)
  )
}

covariate_summary <- dplyr::bind_rows(
  summary_continuous(subject_data$WT, "WT", "kg"),
  summary_continuous(subject_data$eGFR, "eGFR", "mL/min/1.73m2")
)

record_summary <- data.frame(
  metric = c("subjects", "total_records", "dosing_records", "observation_records",
             "rich_observations", "sparse_observations", "concentration_min_mg_L",
             "concentration_max_mg_L", "blq_observations", "blq_rate_percent"),
  value = c(
    dplyr::n_distinct(data$ID), nrow(data), sum(data$EVID == 1L), nrow(obs),
    sum(obs$SAMPLING == "rich"), sum(obs$SAMPLING == "sparse"),
    min(obs$DV_RAW), max(obs$DV_RAW), sum(obs$BLQ == 1L), 100 * mean(obs$BLQ == 1L)
  )
)

observations_per_subject <- obs |>
  dplyr::count(.data$ID, .data$SAMPLING, name = "N_OBS")
blq_by_group <- obs |>
  dplyr::group_by(.data$DOSE, .data$TIME_BIN) |>
  dplyr::summarise(N = dplyr::n(), N_BLQ = sum(.data$BLQ), BLQ_RATE = mean(.data$BLQ), .groups = "drop")

write_csv_safe(count_table, "output/tables/design_counts.csv")
write_csv_safe(within_dose_counts, "output/tables/design_counts_within_dose.csv")
write_csv_safe(covariate_summary, "output/tables/covariate_summary.csv")
write_csv_safe(record_summary, "output/tables/record_and_concentration_summary.csv")
write_csv_safe(observations_per_subject, "output/tables/observations_per_subject.csv")
write_csv_safe(blq_by_group, "output/tables/blq_by_dose_and_time.csv")

median_profile <- rich_obs |>
  dplyr::group_by(.data$NOMINAL_TIME) |>
  dplyr::summarise(MEDIAN_DN = stats::median(.data$DOSE_NORM_DV), .groups = "drop")
early_profile <- median_profile |> dplyr::filter(.data$NOMINAL_TIME %in% c(4, 8, 12))
late_profile <- median_profile |> dplyr::filter(.data$NOMINAL_TIME %in% c(12, 24, 48))
early_slope <- stats::coef(stats::lm(log(MEDIAN_DN) ~ NOMINAL_TIME, data = early_profile))[2]
late_slope <- stats::coef(stats::lm(log(MEDIAN_DN) ~ NOMINAL_TIME, data = late_profile))[2]

food_summary <- rich_obs |>
  dplyr::group_by(.data$ID, .data$FOOD) |>
  dplyr::summarise(
    CMAX_DN = max(.data$DOSE_NORM_DV),
    TMAX = .data$TIME[which.max(.data$DOSE_NORM_DV)],
    .groups = "drop"
  ) |>
  dplyr::group_by(.data$FOOD) |>
  dplyr::summarise(MEDIAN_CMAX_DN = stats::median(.data$CMAX_DN),
                   MEDIAN_TMAX = stats::median(.data$TMAX), .groups = "drop")

late48 <- rich_obs |>
  dplyr::filter(.data$NOMINAL_TIME == 48)
early025 <- rich_obs |>
  dplyr::filter(.data$NOMINAL_TIME == 0.25)
egfr_cor <- stats::cor(late48$eGFR, log(late48$DOSE_NORM_DV), method = "spearman")
wt_cor <- stats::cor(early025$WT, log(early025$DOSE_NORM_DV), method = "spearman")
cyp_late <- late48 |>
  dplyr::group_by(.data$CYP) |>
  dplyr::summarise(MEDIAN_DN_48H = stats::median(.data$DOSE_NORM_DV), N = dplyr::n(), .groups = "drop")

signal_metrics <- dplyr::bind_rows(
  data.frame(metric = c("early_log_slope_4_12h", "late_log_slope_12_48h"),
             group = "all_rich", value = c(early_slope, late_slope)),
  food_summary |>
    tidyr::pivot_longer(c("MEDIAN_CMAX_DN", "MEDIAN_TMAX"), names_to = "metric", values_to = "value") |>
    dplyr::transmute(metric, group = as.character(.data$FOOD), value),
  data.frame(metric = c("spearman_eGFR_vs_log_DN_48h", "spearman_WT_vs_log_DN_0.25h"),
             group = "all_rich", value = c(egfr_cor, wt_cor)),
  cyp_late |>
    dplyr::transmute(metric = "median_DN_48h_by_CYP", group = as.character(.data$CYP), value = .data$MEDIAN_DN_48H)
)
write_csv_safe(signal_metrics, "output/tables/eda_signal_metrics.csv")

two_comp_visible <- is.finite(early_slope) && is.finite(late_slope) && abs(early_slope) > abs(late_slope) * 1.25
fasted_row <- food_summary |> dplyr::filter(.data$FOOD == "fasted")
fed_row <- food_summary |> dplyr::filter(.data$FOOD == "fed")
food_visible <- nrow(fasted_row) == 1L && nrow(fed_row) == 1L &&
  fed_row$MEDIAN_TMAX > fasted_row$MEDIAN_TMAX &&
  fed_row$MEDIAN_CMAX_DN < fasted_row$MEDIAN_CMAX_DN
cyp_values <- stats::setNames(cyp_late$MEDIAN_DN_48H, cyp_late$CYP)
cyp_visible <- all(c("EM", "IM", "PM") %in% names(cyp_values)) &&
  cyp_values[["PM"]] > cyp_values[["IM"]] && cyp_values[["IM"]] > cyp_values[["EM"]]
renal_visible <- is.finite(egfr_cor) && egfr_cor < -0.25
wt_visible <- is.finite(wt_cor) && wt_cor < -0.10

interpretation <- c(
  sprintf("Two-compartment visual signal: %s. The dose-normalized rich-profile log slope was %.4f/h at 4-12 h and %.4f/h at 12-48 h.",
          ifelse(two_comp_visible, "visible", "not clear"), early_slope, late_slope),
  sprintf("Food effect signal: %s. Median observed Tmax fasted/fed = %.2f/%.2f h; median dose-normalized Cmax fasted/fed = %.6f/%.6f.",
          ifelse(food_visible, "visible", "not clear"), fasted_row$MEDIAN_TMAX, fed_row$MEDIAN_TMAX,
          fasted_row$MEDIAN_CMAX_DN, fed_row$MEDIAN_CMAX_DN),
  sprintf("CYP effect signal: %s. Median dose-normalized 48 h concentration EM/IM/PM = %.6f/%.6f/%.6f.",
          ifelse(cyp_visible, "visible", "not monotone"),
          cyp_values[["EM"]], cyp_values[["IM"]], cyp_values[["PM"]]),
  sprintf("eGFR effect signal: %s. Spearman rho between eGFR and log dose-normalized 48 h concentration = %.3f.",
          ifelse(renal_visible, "visible", "weak/not clear"), egfr_cor),
  sprintf("WT-on-Vc early concentration signal: %s. Spearman rho between WT and log dose-normalized 0.25 h concentration = %.3f.",
          ifelse(wt_visible, "visible", "weak/not clear"), wt_cor),
  "These are descriptive EDA signals, not model-selection tests or estimates of covariate effects."
)
writeLines(interpretation, project_path("output", "tables", "eda_interpretation.txt"), useBytes = TRUE)

p_obs_count <- ggplot2::ggplot(observations_per_subject, ggplot2::aes(x = factor(N_OBS), fill = SAMPLING)) +
  ggplot2::geom_bar(position = "dodge") +
  ggplot2::labs(title = "Observations per subject", x = "Number of PK observations", y = "Subjects", fill = "Design") +
  theme_poppk()

p_sampling <- ggplot2::ggplot(obs, ggplot2::aes(x = TIME, fill = SAMPLING)) +
  ggplot2::geom_histogram(binwidth = 1, position = "identity", alpha = 0.6) +
  ggplot2::scale_x_continuous(breaks = c(0, 1, 2, 4, 8, 12, 24, 36, 48)) +
  ggplot2::labs(title = "Actual sampling-time distribution", x = "Time after dose (h)", y = "Observations", fill = "Design") +
  theme_poppk()

p_linear <- ggplot2::ggplot(obs, ggplot2::aes(x = TIME, y = DV_RAW, colour = DOSE_F)) +
  ggplot2::geom_point(alpha = 0.22, size = 0.8) +
  ggplot2::labs(title = "Observed concentration-time data (linear scale)", x = "Time after dose (h)",
                y = "Concentration (mg/L)", colour = "Dose (mg)") +
  theme_poppk()

p_log <- ggplot2::ggplot(obs, ggplot2::aes(x = TIME, y = DV_PLOT, colour = DOSE_F, shape = factor(BLQ))) +
  ggplot2::geom_point(alpha = 0.35, size = 1) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Observed concentration-time data (log scale)", x = "Time after dose (h)",
                y = "Concentration (mg/L; BLQ shown at observed value)", colour = "Dose (mg)", shape = "BLQ") +
  theme_poppk()

p_dose <- ggplot2::ggplot(rich_obs, ggplot2::aes(x = NOMINAL_TIME, y = DV_RAW, colour = DOSE_F)) +
  ggplot2::stat_summary(fun = stats::median, geom = "line", linewidth = 0.9) +
  ggplot2::stat_summary(fun = stats::median, geom = "point", size = 1.6) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Rich-sampling median profiles by dose", x = "Nominal time (h)",
                y = "Median concentration (mg/L)", colour = "Dose (mg)") +
  theme_poppk()

p_food <- ggplot2::ggplot(rich_obs, ggplot2::aes(x = NOMINAL_TIME, y = DOSE_NORM_DV, colour = FOOD)) +
  ggplot2::stat_summary(fun = stats::median, geom = "line", linewidth = 0.9) +
  ggplot2::stat_summary(fun = stats::median, geom = "point", size = 1.6) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Food effect on dose-normalized rich profiles", x = "Nominal time (h)",
                y = "Concentration / dose ((mg/L)/mg)", colour = "Food") +
  theme_poppk()

p_dose_norm <- ggplot2::ggplot(rich_obs, ggplot2::aes(x = NOMINAL_TIME, y = DOSE_NORM_DV, colour = DOSE_F)) +
  ggplot2::stat_summary(fun = stats::median, geom = "line", linewidth = 0.9) +
  ggplot2::stat_summary(fun = stats::median, geom = "point", size = 1.6) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Dose-normalized profiles assess dose proportionality", x = "Nominal time (h)",
                y = "Concentration / dose ((mg/L)/mg)", colour = "Dose (mg)") +
  theme_poppk()

spaghetti_ids <- sort(unique(rich_obs$ID))[seq_len(min(30, dplyr::n_distinct(rich_obs$ID)))]
p_spaghetti <- rich_obs |>
  dplyr::filter(.data$ID %in% spaghetti_ids) |>
  ggplot2::ggplot(ggplot2::aes(x = TIME, y = DV_RAW, group = factor(ID), colour = DOSE_F)) +
  ggplot2::geom_line(alpha = 0.45, linewidth = 0.35) +
  ggplot2::geom_point(alpha = 0.45, size = 0.55) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Individual rich-sampling profiles (first 30 IDs)", x = "Time after dose (h)",
                y = "Concentration (mg/L)", colour = "Dose (mg)") +
  theme_poppk()

representative_ids <- subject_data |>
  dplyr::filter(.data$SAMPLING == "rich") |>
  dplyr::group_by(.data$DOSE, .data$FOOD) |>
  dplyr::slice_min(.data$ID, n = 1, with_ties = FALSE) |>
  dplyr::pull(.data$ID)
p_individual <- rich_obs |>
  dplyr::filter(.data$ID %in% representative_ids) |>
  ggplot2::ggplot(ggplot2::aes(x = TIME, y = DV_RAW, group = factor(ID))) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::scale_y_log10() +
  ggplot2::facet_wrap(~ ID, scales = "free_y") +
  ggplot2::labs(title = "Representative individual profiles", x = "Time after dose (h)", y = "Concentration (mg/L)") +
  theme_poppk()

p_wt <- ggplot2::ggplot(subject_data, ggplot2::aes(x = WT)) +
  ggplot2::geom_histogram(bins = 20, fill = "#4472C4", colour = "white") +
  ggplot2::labs(title = "Body-weight distribution", x = "WT (kg)", y = "Subjects") +
  theme_poppk()

p_egfr <- ggplot2::ggplot(subject_data, ggplot2::aes(x = eGFR)) +
  ggplot2::geom_histogram(bins = 20, fill = "#70AD47", colour = "white") +
  ggplot2::labs(title = "eGFR distribution", x = "eGFR (mL/min/1.73m2)", y = "Subjects") +
  theme_poppk()

p_cyp <- ggplot2::ggplot(subject_data, ggplot2::aes(x = factor(CYP, levels = c("EM", "IM", "PM")))) +
  ggplot2::geom_bar(fill = "#ED7D31") +
  ggplot2::labs(title = "CYP phenotype frequency", x = "CYP phenotype", y = "Subjects") +
  theme_poppk()

p_covariates <- ggplot2::ggplot(subject_data, ggplot2::aes(x = WT, y = eGFR, colour = factor(DOSE))) +
  ggplot2::geom_point(alpha = 0.7) +
  ggplot2::geom_smooth(method = "lm", se = FALSE, colour = "grey30", linewidth = 0.6) +
  ggplot2::labs(title = "Continuous covariate scatter", x = "WT (kg)",
                y = "eGFR (mL/min/1.73m2)", colour = "Dose (mg)") +
  theme_poppk()

p_blq <- ggplot2::ggplot(blq_by_group, ggplot2::aes(x = TIME_BIN, y = 100 * BLQ_RATE, fill = factor(DOSE))) +
  ggplot2::geom_col(position = "dodge") +
  ggplot2::labs(title = "BLQ rate by time window and dose", x = "Time window", y = "BLQ (%)", fill = "Dose (mg)") +
  theme_poppk()

p_cyp_late <- ggplot2::ggplot(late48, ggplot2::aes(x = CYP, y = DOSE_NORM_DV, fill = CYP)) +
  ggplot2::geom_boxplot(outlier.alpha = 0.4) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Late dose-normalized concentration by CYP", x = "CYP phenotype",
                y = "48 h concentration / dose") +
  theme_poppk() + ggplot2::guides(fill = "none")

p_egfr_late <- ggplot2::ggplot(late48, ggplot2::aes(x = eGFR, y = DOSE_NORM_DV, colour = CYP)) +
  ggplot2::geom_point(alpha = 0.8) +
  ggplot2::geom_smooth(method = "lm", se = TRUE, colour = "grey30") +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Late concentration versus eGFR", x = "eGFR (mL/min/1.73m2)",
                y = "48 h concentration / dose", colour = "CYP") +
  theme_poppk()

p_wt_early <- ggplot2::ggplot(early025, ggplot2::aes(x = WT, y = DOSE_NORM_DV, colour = FOOD)) +
  ggplot2::geom_point(alpha = 0.8) +
  ggplot2::geom_smooth(method = "lm", se = TRUE) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(title = "Early concentration versus body weight", x = "WT (kg)",
                y = "0.25 h concentration / dose", colour = "Food") +
  theme_poppk()

plots <- list(
  "01_observations_per_subject.png" = p_obs_count,
  "02_sampling_time_distribution.png" = p_sampling,
  "03_concentration_time_linear.png" = p_linear,
  "04_concentration_time_log.png" = p_log,
  "05_profiles_by_dose.png" = p_dose,
  "06_profiles_by_food.png" = p_food,
  "07_dose_normalized_profiles.png" = p_dose_norm,
  "08_spaghetti_profiles.png" = p_spaghetti,
  "09_representative_individuals.png" = p_individual,
  "10_wt_distribution.png" = p_wt,
  "11_egfr_distribution.png" = p_egfr,
  "12_cyp_frequency.png" = p_cyp,
  "13_continuous_covariates.png" = p_covariates,
  "14_blq_by_time_and_dose.png" = p_blq,
  "15_late_concentration_by_cyp.png" = p_cyp_late,
  "16_late_concentration_vs_egfr.png" = p_egfr_late,
  "17_early_concentration_vs_wt.png" = p_wt_early
)
invisible(Map(save_eda_plot, plots, names(plots)))

grDevices::pdf(project_path("output", "figures", "eda", "phase1_eda_all.pdf"), width = 8, height = 5.5,
               onefile = TRUE)
for (plot in plots) print(plot)
grDevices::dev.off()

log_message(
  script_name,
  sprintf(
    "EDA complete: %d PNG figures plus one multipage PDF; interpretation written to output/tables/eda_interpretation.txt",
    length(plots)
  )
)
