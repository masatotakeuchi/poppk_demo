phase2_required_packages <- c(
  "nlmixr2", "nlmixr2est", "nlmixr2plot", "rxode2",
  "ggplot2", "readr", "dplyr"
)

check_phase2_packages <- function() {
  installed <- vapply(phase2_required_packages, requireNamespace, logical(1), quietly = TRUE)
  if (!all(installed)) {
    stop(
      sprintf(
        "Phase 2 requires installed packages: %s",
        paste(phase2_required_packages[!installed], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

phase2_flags <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  flags <- list(
    debug = "--debug" %in% args,
    bounded = "--bounded" %in% args,
    force = "--force" %in% args
  )
  if (flags$debug && flags$bounded) {
    stop("Use either --debug or --bounded, not both.", call. = FALSE)
  }
  options(poppk.phase2.bounded = flags$bounded)
  flags
}

phase2_suffix <- function(debug) {
  if (isTRUE(debug)) return("_debug")
  if (isTRUE(getOption("poppk.phase2.bounded", FALSE))) return("_bounded")
  ""
}

phase2_fit_path <- function(model_name, debug = FALSE) {
  project_path(
    "output", "model_fits",
    paste0(model_name, phase2_suffix(debug), ".rds")
  )
}

phase2_model_log_path <- function(model_name, debug = FALSE) {
  project_path(
    "output", "logs",
    paste0(model_name, phase2_suffix(debug), ".log")
  )
}

prepare_phase2_data <- function(debug = FALSE) {
  path <- project_path("data", "derived", "analysis_dataset.csv")
  assert_that(file.exists(path), "analysis_dataset.csv is missing. Run Phase 1 first.")
  data <- as.data.frame(readr::read_csv(path, show_col_types = FALSE))
  required <- c("ID", "TIME", "AMT", "EVID", "CMT", "DV", "MDV")
  assert_that(all(required %in% names(data)), "The analysis dataset lacks required nlmixr2 columns.")
  assert_that(!anyDuplicated(data[c("ID", "TIME", "EVID", "CMT")]),
              "Duplicate ID/TIME/EVID/CMT records were found in the analysis dataset.")

  if (isTRUE(debug)) {
    subjects <- unique(data[c("ID", "DOSE", "SAMPLING")])
    selected <- unlist(lapply(split(subjects, interaction(subjects$DOSE, subjects$SAMPLING)), function(x) {
      head(x$ID, 5L)
    }), use.names = FALSE)
    data <- data[data$ID %in% selected, , drop = FALSE]
  }

  data <- data[order(data$ID, data$TIME, -data$EVID), , drop = FALSE]
  rownames(data) <- NULL
  data
}

fit_field <- function(fit, name, default = NULL) {
  tryCatch(
    {
      value <- do.call("$", list(fit, name))
      if (is.null(value)) default else value
    },
    error = function(e) default
  )
}

phase2_focei_control <- function(debug = FALSE) {
  bounded <- isTRUE(getOption("poppk.phase2.bounded", FALSE))
  nlmixr2est::foceiControl(
    print = 0,
    sigdig = 3,
    maxOuterIterations = if (isTRUE(debug) || bounded) 20 else 400,
    maxInnerIterations = if (isTRUE(debug) || bounded) 150 else 1000,
    iter.max = if (isTRUE(debug) || bounded) 20 else 2000,
    eval.max = if (isTRUE(debug) || bounded) 60 else 4000,
    covMethod = if (isTRUE(debug)) "" else "r,s",
    calcTables = TRUE,
    interaction = TRUE,
    nRetries = if (isTRUE(debug) || bounded) 0 else 1,
    seed = 20260801,
    noAbort = TRUE
  )
}

phase2_table_control <- function() {
  nlmixr2est::tableControl(
    cwres = TRUE,
    npde = FALSE,
    eta = TRUE,
    state = TRUE,
    covariates = FALSE,
    addDosing = FALSE
  )
}

fit_phase2_model <- function(model_function, data, model_name, debug = FALSE, force = FALSE) {
  ensure_directories()
  fit_path <- phase2_fit_path(model_name, debug)
  log_path <- phase2_model_log_path(model_name, debug)

  if (file.exists(fit_path) && !isTRUE(force)) {
    log_message("phase2", "Reusing existing fit: ", basename(fit_path))
    return(readRDS(fit_path))
  }

  start <- Sys.time()
  log_message(
    "phase2",
    sprintf(
      "Starting %s (%d subjects, %d records, debug=%s, bounded=%s)",
      model_name, length(unique(data$ID)), nrow(data), debug,
      isTRUE(getOption("poppk.phase2.bounded", FALSE))
    )
  )

  log_connection <- file(log_path, open = "wt")
  sink(log_connection, type = "output", split = TRUE)
  sink(log_connection, type = "message")
  on.exit({
    sink(type = "message")
    sink(type = "output")
    close(log_connection)
  }, add = TRUE)

  fit <- tryCatch(
    nlmixr2est::nlmixr2(
      model_function,
      data,
      est = "focei",
      control = phase2_focei_control(debug),
      table = phase2_table_control()
    ),
    error = function(e) {
      cat("MODEL ERROR:", conditionMessage(e), "\n")
      structure(
        list(
          model_name = model_name,
          error = conditionMessage(e),
          timestamp = Sys.time()
        ),
        class = "phase2_fit_error"
      )
    }
  )

  if (inherits(fit, "phase2_fit_error")) {
    saveRDS(fit, fit_path)
    stop(sprintf("%s failed: %s", model_name, fit$error), call. = FALSE)
  }

  saveRDS(fit, fit_path)
  elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  cat(sprintf("Saved %s after %.1f seconds\n", basename(fit_path), elapsed))
  fit
}

fit_status <- function(fit) {
  if (inherits(fit, "phase2_fit_error")) return("Failed")
  objective <- suppressWarnings(as.numeric(fit_field(fit, "objective", NA_real_))[1])
  if (!is.finite(objective)) return("Failed: non-finite OFV")
  run_info <- fit_field(fit, "runInfo", character(0))
  serious <- grepl(
    "not converg|failed|aborted|singular|maximum iteration",
    run_info,
    ignore.case = TRUE
  )
  if (any(serious)) return("Completed with serious warnings")
  if (length(run_info) > 0L) return("Completed with warnings")
  "Successful"
}

extract_max_rse <- function(fit) {
  parameters <- fit_field(fit, "parFixedDf", NULL)
  if (is.null(parameters) || !"%RSE" %in% names(parameters)) return(NA_real_)
  values <- parameters[["%RSE"]]
  if (!any(is.finite(values))) return(NA_real_)
  max(values[is.finite(values)])
}

extract_eta_shrinkage <- function(fit) {
  shrink <- fit_field(fit, "shrink", NULL)
  if (is.null(shrink) || !"sd shrinkage (%)" %in% rownames(shrink)) {
    return(numeric(0))
  }
  eta_columns <- grep("^eta[.]", colnames(shrink), value = TRUE)
  stats::setNames(
    as.numeric(shrink["sd shrinkage (%)", eta_columns, drop = TRUE]),
    eta_columns
  )
}

extract_condition_number <- function(fit) {
  reported <- suppressWarnings(as.numeric(fit_field(fit, "conditionNumber", NA_real_))[1])
  if (is.finite(reported)) return(reported)
  covariance <- fit_field(fit, "cov", NULL)
  if (is.null(covariance) || !is.matrix(covariance) || any(!is.finite(covariance))) {
    return(NA_real_)
  }
  tryCatch(kappa(covariance, exact = TRUE), error = function(e) NA_real_)
}

extract_max_parameter_correlation <- function(fit) {
  correlation <- fit_field(fit, "cor", NULL)
  if (is.null(correlation) || !is.matrix(correlation) || nrow(correlation) < 2L) {
    return(NA_real_)
  }
  diag(correlation) <- NA_real_
  values <- abs(correlation[upper.tri(correlation)])
  if (!any(is.finite(values))) return(NA_real_)
  max(values[is.finite(values)])
}

gradient_issue_count <- function(fit) {
  scale_info <- fit_field(fit, "scaleInfo", NULL)
  if (is.null(scale_info)) return(NA_integer_)
  gradient_columns <- grep("Gradient", names(scale_info), value = TRUE)
  if (length(gradient_columns) == 0L) return(NA_integer_)
  values <- unlist(scale_info[gradient_columns], use.names = FALSE)
  sum(!is.na(values) & !values %in% c("Good", "Not Assessed"))
}

fit_runtime_seconds <- function(fit) {
  timing <- fit_field(fit, "time", NULL)
  if (is.null(timing)) return(NA_real_)
  values <- as.numeric(timing)
  if (!any(is.finite(values))) return(NA_real_)
  sum(values[is.finite(values)])
}

model_comparison_row <- function(
    fit, model_name, structural_model, residual_error, iiv_parameters,
    notes = "") {
  shrinkage <- extract_eta_shrinkage(fit)
  run_info <- fit_field(fit, "runInfo", character(0))
  objective <- suppressWarnings(as.numeric(fit_field(fit, "objective", NA_real_))[1])

  data.frame(
    model_name = model_name,
    structural_model = structural_model,
    residual_error = residual_error,
    IIV_parameters = iiv_parameters,
    covariates = "None",
    estimation_method = "FOCEI",
    convergence = fit_status(fit),
    OFV = objective,
    AIC = tryCatch(as.numeric(stats::AIC(fit)), error = function(e) NA_real_),
    BIC = tryCatch(as.numeric(stats::BIC(fit)), error = function(e) NA_real_),
    max_RSE_pct = extract_max_rse(fit),
    eta_shrinkage_pct = if (length(shrinkage)) {
      paste(sprintf("%s=%.1f", names(shrinkage), shrinkage), collapse = "; ")
    } else {
      NA_character_
    },
    max_eta_shrinkage_pct = if (length(shrinkage)) max(shrinkage, na.rm = TRUE) else NA_real_,
    covariance_method = paste(fit_field(fit, "covMethod", NA_character_), collapse = ","),
    condition_number = extract_condition_number(fit),
    max_abs_parameter_correlation = extract_max_parameter_correlation(fit),
    gradient_issue_count = gradient_issue_count(fit),
    runtime_seconds = fit_runtime_seconds(fit),
    numerical_warnings = if (length(run_info)) paste(run_info, collapse = " | ") else "",
    notes = notes,
    stringsAsFactors = FALSE
  )
}

add_delta_ofv <- function(comparison) {
  comparison$delta_OFV_from_best <- comparison$OFV - min(comparison$OFV, na.rm = TRUE)
  comparison
}

write_fit_component_tables <- function(fit, model_name, debug = FALSE) {
  suffix <- phase2_suffix(debug)
  parameter_table <- fit_field(fit, "parFixedDf", NULL)
  if (!is.null(parameter_table)) {
    output <- data.frame(parameter = rownames(parameter_table), parameter_table, row.names = NULL)
    write_csv_safe(output, file.path("output", "tables", paste0(model_name, suffix, "_parameters.csv")))
  }

  shrink <- fit_field(fit, "shrink", NULL)
  if (!is.null(shrink)) {
    output <- data.frame(statistic = rownames(shrink), shrink, row.names = NULL)
    write_csv_safe(output, file.path("output", "tables", paste0(model_name, suffix, "_shrinkage.csv")))
  }

  omega <- fit_field(fit, "omega", NULL)
  if (!is.null(omega)) {
    output <- data.frame(eta = rownames(omega), omega, row.names = NULL)
    write_csv_safe(output, file.path("output", "tables", paste0(model_name, suffix, "_omega.csv")))
  }
  invisible(TRUE)
}

prepare_fit_diagnostics_data <- function(fit, analysis_data) {
  fit_data <- as.data.frame(fit)
  fit_data <- fit_data[fit_data$EVID == 0 & is.finite(fit_data$DV), , drop = FALSE]
  metadata_names <- intersect(
    c("ID", "TIME", "DOSE", "FOOD", "CYP", "WT", "eGFR", "SAMPLING"),
    names(analysis_data)
  )
  metadata <- unique(analysis_data[metadata_names])
  fit_key <- paste(fit_data$ID, sprintf("%.12f", fit_data$TIME))
  metadata_key <- paste(metadata$ID, sprintf("%.12f", metadata$TIME))
  matched <- match(fit_key, metadata_key)
  for (name in setdiff(metadata_names, c("ID", "TIME"))) {
    fit_data[[name]] <- metadata[[name]][matched]
  }
  fit_data
}

fit_diagnostic_metrics <- function(fit, analysis_data, model_name) {
  data <- prepare_fit_diagnostics_data(fit, analysis_data)
  residual_name <- if ("CWRES" %in% names(data)) "CWRES" else "IWRES"
  residual <- data[[residual_name]]
  data.frame(
    model_name = model_name,
    n_observations = nrow(data),
    residual_used = residual_name,
    RMSE_PRED = sqrt(mean((data$DV - data$PRED)^2, na.rm = TRUE)),
    RMSE_IPRED = sqrt(mean((data$DV - data$IPRED)^2, na.rm = TRUE)),
    median_residual = stats::median(residual, na.rm = TRUE),
    median_abs_residual = stats::median(abs(residual), na.rm = TRUE),
    pct_abs_residual_gt_2 = 100 * mean(abs(residual) > 2, na.rm = TRUE),
    cor_residual_time = suppressWarnings(stats::cor(residual, data$TIME, use = "complete.obs")),
    cor_residual_pred = suppressWarnings(stats::cor(residual, data$PRED, use = "complete.obs")),
    stringsAsFactors = FALSE
  )
}

save_phase2_plot <- function(plot, model_name, filename, width = 7, height = 5) {
  directory <- project_path("output", "figures", "phase2", model_name)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    file.path(directory, filename),
    plot = plot, width = width, height = height, dpi = 150, bg = "white"
  )
  invisible(plot)
}

create_phase2_diagnostic_plots <- function(fit, analysis_data, model_name) {
  data <- prepare_fit_diagnostics_data(fit, analysis_data)
  residual_name <- if ("CWRES" %in% names(data)) "CWRES" else "IWRES"
  data$STDRES <- data[[residual_name]]

  p_pred <- ggplot2::ggplot(data, ggplot2::aes(PRED, DV)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey35") +
    ggplot2::geom_point(alpha = 0.45, size = 1.2) +
    ggplot2::geom_smooth(method = "loess", se = FALSE, colour = "#c2410c") +
    ggplot2::labs(title = paste(model_name, "DV vs PRED"), x = "PRED (mg/L)", y = "DV (mg/L)") +
    theme_poppk()

  p_ipred <- ggplot2::ggplot(data, ggplot2::aes(IPRED, DV)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey35") +
    ggplot2::geom_point(alpha = 0.45, size = 1.2) +
    ggplot2::geom_smooth(method = "loess", se = FALSE, colour = "#0369a1") +
    ggplot2::labs(title = paste(model_name, "DV vs IPRED"), x = "IPRED (mg/L)", y = "DV (mg/L)") +
    theme_poppk()

  p_time <- ggplot2::ggplot(data, ggplot2::aes(TIME, STDRES)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey35") +
    ggplot2::geom_point(alpha = 0.45, size = 1.2) +
    ggplot2::geom_smooth(method = "loess", se = FALSE, colour = "#b91c1c") +
    ggplot2::labs(
      title = paste(model_name, residual_name, "vs TIME"),
      x = "TIME (h)", y = residual_name
    ) +
    theme_poppk()

  p_res_pred <- ggplot2::ggplot(data, ggplot2::aes(PRED, STDRES)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey35") +
    ggplot2::geom_point(alpha = 0.45, size = 1.2) +
    ggplot2::geom_smooth(method = "loess", se = FALSE, colour = "#7e22ce") +
    ggplot2::labs(
      title = paste(model_name, residual_name, "vs PRED"),
      x = "PRED (mg/L)", y = residual_name
    ) +
    theme_poppk()

  p_groups <- ggplot2::ggplot(
    data,
    ggplot2::aes(x = factor(DOSE), y = STDRES, fill = FOOD)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey35") +
    ggplot2::geom_boxplot(outlier.alpha = 0.25) +
    ggplot2::labs(
      title = paste(model_name, residual_name, "by dose and food"),
      x = "Dose (mg)", y = residual_name, fill = "FOOD"
    ) +
    theme_poppk()

  subject_frame <- unique(data[c("ID", "DOSE", "FOOD", "SAMPLING")])
  selected_ids <- unlist(lapply(split(subject_frame, interaction(
    subject_frame$DOSE, subject_frame$FOOD, subject_frame$SAMPLING
  )), function(x) head(x$ID, 1L)), use.names = FALSE)
  selected_ids <- head(unique(selected_ids), 12L)
  individual <- data[data$ID %in% selected_ids, , drop = FALSE]
  line_data <- rbind(
    data.frame(individual[c("ID", "TIME")], Prediction = "PRED", Value = individual$PRED),
    data.frame(individual[c("ID", "TIME")], Prediction = "IPRED", Value = individual$IPRED)
  )
  p_individual <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = line_data,
      ggplot2::aes(TIME, Value, colour = Prediction, linetype = Prediction),
      linewidth = 0.7
    ) +
    ggplot2::geom_point(
      data = individual,
      ggplot2::aes(TIME, DV),
      size = 1.2
    ) +
    ggplot2::facet_wrap(~ID, scales = "free_y", ncol = 4) +
    ggplot2::labs(
      title = paste(model_name, "representative individual fits"),
      x = "TIME (h)", y = "Concentration (mg/L)", colour = NULL, linetype = NULL
    ) +
    theme_poppk()

  save_phase2_plot(p_pred, model_name, "01_dv_vs_pred.png")
  save_phase2_plot(p_ipred, model_name, "02_dv_vs_ipred.png")
  save_phase2_plot(p_time, model_name, "03_residual_vs_time.png")
  save_phase2_plot(p_res_pred, model_name, "04_residual_vs_pred.png")
  save_phase2_plot(p_groups, model_name, "05_residual_by_dose_food.png")
  save_phase2_plot(p_individual, model_name, "06_individual_fits.png", width = 10, height = 7)
  invisible(TRUE)
}
