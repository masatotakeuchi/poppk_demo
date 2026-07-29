trapezoidal_auc <- function(time, concentration) {
  if (length(time) < 2L) return(0)
  intervals <- diff(time)
  sum(intervals * (head(concentration, -1L) + tail(concentration, -1L)) / 2)
}

cmax_tmax <- function(data) {
  index <- which.max(data$CP)
  list(Cmax = data$CP[index], Tmax = data$time[index], index = index)
}

calculate_summary_metrics <- function(simulation_result) {
  data <- simulation_result$data
  peak <- cmax_tmax(data)
  end_row <- data[nrow(data), , drop = FALSE]

  data.frame(
    Metric = c(
      "Model", "Input amount (Dose x F)", "Cmax", "Tmax", "AUC0-t",
      "End-time concentration", "End AGUT", "End ACENT", "End APERI",
      "Cumulative eliminated amount", "End mass-balance error",
      "Maximum absolute mass-balance error"
    ),
    Value = c(
      simulation_result$model_label,
      format(signif(simulation_result$input_amount, 8), scientific = FALSE),
      format(signif(peak$Cmax, 8), scientific = FALSE),
      format(signif(peak$Tmax, 8), scientific = FALSE),
      format(signif(trapezoidal_auc(data$time, data$CP), 8), scientific = FALSE),
      format(signif(end_row$CP, 8), scientific = FALSE),
      format(signif(end_row$AGUT, 8), scientific = FALSE),
      format(signif(end_row$ACENT, 8), scientific = FALSE),
      format(signif(end_row$APERI, 8), scientific = FALSE),
      format(signif(end_row$AELIM, 8), scientific = FALSE),
      format(signif(end_row$MASS_BALANCE_ERROR, 8), scientific = TRUE),
      format(signif(max(abs(data$MASS_BALANCE_ERROR)), 8), scientific = TRUE)
    ),
    Unit = c(
      "-", "mg", "mg/L", "h", "mg*h/L", "mg/L",
      "mg", "mg", "mg", "mg", "mg", "mg"
    ),
    stringsAsFactors = FALSE
  )
}

