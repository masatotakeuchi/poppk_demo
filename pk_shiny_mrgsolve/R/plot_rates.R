rate_long_data <- function(simulation_result, scale = c("amount", "concentration")) {
  scale <- match.arg(scale)
  data <- simulation_result$data
  is_2c <- identical(simulation_result$model_id, "pk_2c_linear")

  if (scale == "amount") {
    columns <- c("ABS_AMOUNT_CONTRIB", "ELIM_AMOUNT_CONTRIB")
    labels <- c("Absorption (+RABS)", "Elimination (-RELIM)")
    total_column <- "TOTAL_CENTRAL_AMOUNT_RATE"
  } else {
    columns <- c("ABS_CONC_CONTRIB", "ELIM_CONC_CONTRIB")
    labels <- c("Absorption (+RABS/Vc)", "Elimination (-RELIM/Vc)")
    total_column <- "DCDT"
  }

  if (is_2c) {
    columns <- c(columns,
                 if (scale == "amount") c("C_TO_P_AMOUNT_CONTRIB", "P_TO_C_AMOUNT_CONTRIB")
                 else c("C_TO_P_CONC_CONTRIB", "P_TO_C_CONC_CONTRIB"))
    labels <- c(labels, "Central to peripheral (-)", "Peripheral to central (+)")
  }

  n <- nrow(data)
  contributions <- data.frame(
    time = rep(data$time, times = length(columns)),
    Contribution = factor(rep(labels, each = n), levels = labels),
    Value = unlist(data[columns], use.names = FALSE),
    stringsAsFactors = FALSE
  )
  total <- data.frame(
    time = data$time,
    Contribution = factor("Total central balance", levels = c(labels, "Total central balance")),
    Value = data[[total_column]],
    stringsAsFactors = FALSE
  )
  rbind(contributions, total)
}

plot_amount_rates <- function(simulation_result) {
  data <- rate_long_data(simulation_result, "amount")
  ggplot2::ggplot(data, ggplot2::aes(x = time, y = Value, colour = Contribution)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::labs(
      title = "Signed amount-rate contributions to the central compartment",
      subtitle = "Physical rates are captured in mg/h; signs indicate their contribution to dACENT/dt",
      x = "Time (h)", y = "Amount-rate contribution (mg/h)", colour = NULL
    ) +
    pk_plot_theme()
}

plot_concentration_rates <- function(simulation_result) {
  data <- rate_long_data(simulation_result, "concentration")
  ggplot2::ggplot(data, ggplot2::aes(x = time, y = Value, colour = Contribution)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::labs(
      title = "Signed concentration-rate contributions",
      subtitle = "Each amount-rate contribution is divided by V or VC; the total is dCP/dt",
      x = "Time (h)", y = "Concentration-rate contribution (mg/L/h)", colour = NULL
    ) +
    pk_plot_theme()
}

rate_overlay_data <- function(simulation_results, scale = c("amount", "concentration")) {
  scale <- match.arg(scale)
  rows <- lapply(seq_along(simulation_results), function(index) {
    result <- simulation_results[[index]]
    data <- rate_long_data(result, scale)
    data$Scenario <- scenario_label(result, paste("Scenario", index))
    data$Contribution <- as.character(data$Contribution)
    data
  })
  output <- do.call(rbind, rows)
  output$Scenario <- factor(
    output$Scenario,
    levels = vapply(simulation_results, scenario_label, character(1), fallback = "Scenario")
  )
  contribution_order <- c(
    "Absorption (+RABS)", "Absorption (+RABS/Vc)",
    "Elimination (-RELIM)", "Elimination (-RELIM/Vc)",
    "Central to peripheral (-)", "Peripheral to central (+)",
    "Total central balance"
  )
  output$Contribution <- factor(
    output$Contribution,
    levels = intersect(contribution_order, unique(output$Contribution))
  )
  output
}

plot_amount_rates_overlay <- function(simulation_results) {
  data <- rate_overlay_data(simulation_results, "amount")
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = time, y = Value, colour = Scenario, linetype = Scenario)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::facet_wrap(~Contribution, scales = "free_y", ncol = 2) +
    ggplot2::labs(
      title = "Amount-rate comparison by contribution",
      subtitle = "Facets keep physical amount rates separate while scenarios are overlaid",
      x = "Time (h)", y = "Amount-rate contribution (mg/h)",
      colour = NULL, linetype = NULL
    ) +
    pk_plot_theme()
}

plot_concentration_rates_overlay <- function(simulation_results) {
  data <- rate_overlay_data(simulation_results, "concentration")
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = time, y = Value, colour = Scenario, linetype = Scenario)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::facet_wrap(~Contribution, scales = "free_y", ncol = 2) +
    ggplot2::labs(
      title = "Concentration-rate comparison by contribution",
      subtitle = "Every amount-rate contribution is divided by the applicable central volume",
      x = "Time (h)", y = "Concentration-rate contribution (mg/L/h)",
      colour = NULL, linetype = NULL
    ) +
    pk_plot_theme()
}
