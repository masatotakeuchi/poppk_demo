scenario_label <- function(simulation_result, fallback = "Scenario") {
  label <- simulation_result$scenario_label
  if (is.null(label) || !nzchar(trimws(label))) fallback else label
}

combine_simulation_results <- function(simulation_results) {
  if (length(simulation_results) == 0L) return(data.frame())

  combined <- lapply(seq_along(simulation_results), function(index) {
    result <- simulation_results[[index]]
    data.frame(
      Scenario = scenario_label(result, paste("Scenario", index)),
      Model = result$model_label,
      result$data,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })
  output <- do.call(rbind, combined)
  rownames(output) <- NULL
  output
}

parameter_settings_text <- function(simulation_result) {
  model_id <- simulation_result$model_id
  values <- simulation_result$values
  definition <- PK_MODEL_DEFINITIONS[[model_id]]

  settings <- vapply(names(definition$parameters), function(name) {
    parameter <- definition$parameters[[name]]
    sprintf("%s=%s %s", name, format(signif(values[[name]], 6)), parameter$unit)
  }, character(1))
  paste(settings, collapse = "; ")
}

calculate_comparison_metrics <- function(simulation_results) {
  if (length(simulation_results) == 0L) return(data.frame())

  rows <- lapply(seq_along(simulation_results), function(index) {
    result <- simulation_results[[index]]
    data <- result$data
    peak <- cmax_tmax(data)
    data.frame(
      Scenario = scenario_label(result, paste("Scenario", index)),
      Model = PK_MODEL_DEFINITIONS[[result$model_id]]$short_label,
      Dose_mg = result$values$dose,
      F = result$values$f,
      Parameter_settings = parameter_settings_text(result),
      Cmax_mg_L = peak$Cmax,
      Tmax_h = peak$Tmax,
      AUC0_t_mg_h_L = trapezoidal_auc(data$time, data$CP),
      End_CP_mg_L = data$CP[nrow(data)],
      End_time_h = result$values$end_time,
      Max_mass_balance_error_mg = max(abs(data$MASS_BALANCE_ERROR)),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })
  output <- do.call(rbind, rows)
  rownames(output) <- NULL

  reference_cmax <- output$Cmax_mg_L[1]
  reference_auc <- output$AUC0_t_mg_h_L[1]
  reference_tmax <- output$Tmax_h[1]
  output$Cmax_change_pct <- if (reference_cmax == 0) {
    NA_real_
  } else {
    100 * (output$Cmax_mg_L / reference_cmax - 1)
  }
  output$AUC_change_pct <- if (reference_auc == 0) {
    NA_real_
  } else {
    100 * (output$AUC0_t_mg_h_L / reference_auc - 1)
  }
  output$Tmax_difference_h <- output$Tmax_h - reference_tmax

  output[c(
    "Scenario", "Model", "Dose_mg", "F", "Parameter_settings",
    "Cmax_mg_L", "Cmax_change_pct",
    "Tmax_h", "Tmax_difference_h",
    "AUC0_t_mg_h_L", "AUC_change_pct",
    "End_CP_mg_L", "End_time_h", "Max_mass_balance_error_mg"
  )]
}

format_comparison_metrics <- function(simulation_results, digits = 6) {
  output <- calculate_comparison_metrics(simulation_results)
  numeric_columns <- vapply(output, is.numeric, logical(1))
  output[numeric_columns] <- lapply(output[numeric_columns], function(x) signif(x, digits))
  names(output) <- c(
    "Scenario", "Model", "Dose (mg)", "F", "Parameter settings",
    "Cmax (mg/L)", "Cmax change vs ref (%)",
    "Tmax (h)", "Tmax difference vs ref (h)",
    "AUC0-t (mg*h/L)", "AUC change vs ref (%)",
    "End CP (mg/L)", "End time (h)", "Max mass-balance error (mg)"
  )
  output
}
