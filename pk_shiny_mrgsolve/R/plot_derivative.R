plot_derivative <- function(simulation_result) {
  data <- simulation_result$data
  peak <- cmax_tmax(data)

  ggplot2::ggplot(data, ggplot2::aes(x = time, y = DCDT)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.6) +
    ggplot2::geom_vline(xintercept = peak$Tmax, linetype = "dashed", colour = "#dc2626") +
    ggplot2::geom_line(linewidth = 1, colour = "#7c3aed") +
    ggplot2::labs(
      title = "Total concentration derivative",
      subtitle = "The sign changes from positive to negative near Tmax",
      x = "Time (h)", y = "dCP/dt (mg/L/h)"
    ) +
    pk_plot_theme()
}

plot_derivative_overlay <- function(simulation_results) {
  data <- combine_simulation_results(simulation_results)
  scenario_levels <- vapply(
    simulation_results, scenario_label, character(1), fallback = "Scenario"
  )
  data$Scenario <- factor(data$Scenario, levels = scenario_levels)
  peaks <- concentration_overlay_peaks(simulation_results)

  ggplot2::ggplot(
    data,
    ggplot2::aes(x = time, y = DCDT, colour = Scenario, linetype = Scenario)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.6) +
    ggplot2::geom_vline(
      data = peaks,
      ggplot2::aes(xintercept = time, colour = Scenario, linetype = Scenario),
      alpha = 0.45,
      show.legend = FALSE
    ) +
    ggplot2::geom_line(linewidth = 0.95) +
    ggplot2::labs(
      title = "Concentration derivative comparison",
      subtitle = "Vertical lines mark each scenario's Tmax",
      x = "Time (h)", y = "dCP/dt (mg/L/h)",
      colour = NULL, linetype = NULL
    ) +
    pk_plot_theme()
}
