plot_concentration_linear <- function(simulation_result) {
  data <- simulation_result$data
  peak <- cmax_tmax(data)

  ggplot2::ggplot(data, ggplot2::aes(x = time, y = CP)) +
    ggplot2::geom_line(linewidth = 1, colour = "#2563eb") +
    ggplot2::geom_vline(xintercept = peak$Tmax, linetype = "dashed", colour = "#dc2626") +
    ggplot2::geom_point(
      data = data[peak$index, , drop = FALSE],
      size = 3, colour = "#dc2626"
    ) +
    ggplot2::labs(
      title = simulation_result$model_label,
      subtitle = sprintf("Cmax = %.4g mg/L; Tmax = %.4g h", peak$Cmax, peak$Tmax),
      x = "Time (h)", y = "Central concentration, CP (mg/L)"
    ) +
    pk_plot_theme()
}

semilog_exclusion_count <- function(simulation_result) {
  sum(simulation_result$data$CP <= 0 | !is.finite(simulation_result$data$CP))
}

plot_concentration_semilog <- function(simulation_result) {
  data <- simulation_result$data
  peak <- cmax_tmax(data)
  positive <- data[is.finite(data$CP) & data$CP > 0, , drop = FALSE]

  plot <- ggplot2::ggplot(positive, ggplot2::aes(x = time, y = CP)) +
    ggplot2::geom_line(linewidth = 1, colour = "#0891b2") +
    ggplot2::geom_vline(xintercept = peak$Tmax, linetype = "dashed", colour = "#dc2626") +
    ggplot2::scale_y_log10() +
    ggplot2::labs(
      title = "Semi-log concentration-time profile",
      x = "Time (h)", y = "Central concentration, CP (mg/L; log scale)"
    ) +
    pk_plot_theme()

  if (peak$Cmax > 0) {
    plot <- plot + ggplot2::geom_point(
      data = data[peak$index, , drop = FALSE],
      size = 3, colour = "#dc2626"
    )
  }
  plot
}

concentration_overlay_data <- function(simulation_results) {
  data <- combine_simulation_results(simulation_results)
  scenario_levels <- vapply(
    simulation_results, scenario_label, character(1), fallback = "Scenario"
  )
  data$Scenario <- factor(data$Scenario, levels = scenario_levels)
  data
}

concentration_overlay_peaks <- function(simulation_results) {
  peaks <- lapply(seq_along(simulation_results), function(index) {
    result <- simulation_results[[index]]
    peak <- cmax_tmax(result$data)
    data.frame(
      Scenario = scenario_label(result, paste("Scenario", index)),
      time = peak$Tmax,
      CP = peak$Cmax,
      stringsAsFactors = FALSE
    )
  })
  output <- do.call(rbind, peaks)
  output$Scenario <- factor(
    output$Scenario,
    levels = vapply(simulation_results, scenario_label, character(1), fallback = "Scenario")
  )
  output
}

plot_concentration_overlay <- function(simulation_results) {
  data <- concentration_overlay_data(simulation_results)
  peaks <- concentration_overlay_peaks(simulation_results)

  ggplot2::ggplot(
    data,
    ggplot2::aes(x = time, y = CP, colour = Scenario, linetype = Scenario)
  ) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_vline(
      data = peaks,
      ggplot2::aes(xintercept = time, colour = Scenario, linetype = Scenario),
      alpha = 0.45,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = peaks,
      ggplot2::aes(x = time, y = CP, colour = Scenario),
      size = 2.8,
      inherit.aes = FALSE
    ) +
    ggplot2::labs(
      title = "Concentration-time comparison",
      subtitle = "Points mark Cmax; coloured vertical lines mark each Tmax",
      x = "Time (h)", y = "Central concentration, CP (mg/L)",
      colour = NULL, linetype = NULL
    ) +
    pk_plot_theme()
}

semilog_exclusion_count_overlay <- function(simulation_results) {
  sum(vapply(
    simulation_results,
    semilog_exclusion_count,
    integer(1)
  ))
}

plot_concentration_semilog_overlay <- function(simulation_results) {
  data <- concentration_overlay_data(simulation_results)
  data <- data[is.finite(data$CP) & data$CP > 0, , drop = FALSE]
  peaks <- concentration_overlay_peaks(simulation_results)
  peaks <- peaks[is.finite(peaks$CP) & peaks$CP > 0, , drop = FALSE]

  ggplot2::ggplot(
    data,
    ggplot2::aes(x = time, y = CP, colour = Scenario, linetype = Scenario)
  ) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_vline(
      data = peaks,
      ggplot2::aes(xintercept = time, colour = Scenario, linetype = Scenario),
      alpha = 0.45,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = peaks,
      ggplot2::aes(x = time, y = CP, colour = Scenario),
      size = 2.8,
      inherit.aes = FALSE
    ) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(
      title = "Semi-log concentration-time comparison",
      subtitle = "Rows with CP <= 0 are excluded from this plot only",
      x = "Time (h)", y = "Central concentration, CP (mg/L; log scale)",
      colour = NULL, linetype = NULL
    ) +
    pk_plot_theme()
}
