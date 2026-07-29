pk_plot_theme <- function() {
  ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = "grey30"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}

format_simulation_data <- function(simulation_result, digits = 6) {
  data <- simulation_result$data
  preferred <- c(
    "time", "CP", "CPP", "DCDT", "DCPDT", "RABS", "RELIM",
    "R_C_TO_P", "R_P_TO_C", "AGUT", "ACENT", "APERI", "AELIM",
    "ABS_CONC_CONTRIB", "ELIM_CONC_CONTRIB",
    "C_TO_P_CONC_CONTRIB", "P_TO_C_CONC_CONTRIB",
    "TOTAL_ACCOUNTED_AMOUNT", "MASS_BALANCE_ERROR"
  )
  preferred <- intersect(preferred, names(data))
  output <- data[preferred]
  numeric_columns <- vapply(output, is.numeric, logical(1))
  output[numeric_columns] <- lapply(output[numeric_columns], function(x) signif(x, digits))
  output
}

model_equation_ui <- function(model_id) {
  definition <- PK_MODEL_DEFINITIONS[[model_id]]
  parameter_rows <- lapply(names(definition$parameters), function(name) {
    parameter <- definition$parameters[[name]]
    shiny::tags$tr(
      shiny::tags$td(shiny::tags$code(name)),
      shiny::tags$td(parameter$description),
      shiny::tags$td(parameter$unit),
      shiny::tags$td(parameter$value)
    )
  })

  shiny::tagList(
    shiny::tags$h3(definition$label),
    shiny::tags$h4("Differential equations and derived quantities"),
    shiny::tags$pre(class = "equation-block", paste(definition$equations, collapse = "\n")),
    shiny::tags$h4("Parameter definitions"),
    shiny::tags$table(
      class = "table table-striped parameter-table",
      shiny::tags$thead(
        shiny::tags$tr(
          shiny::tags$th("Parameter"),
          shiny::tags$th("Definition"),
          shiny::tags$th("Unit"),
          shiny::tags$th("Default")
        )
      ),
      shiny::tags$tbody(parameter_rows)
    ),
    shiny::tags$h4("Features and cautions"),
    shiny::tags$ul(lapply(definition$features, shiny::tags$li)),
    shiny::tags$p(
      class = "unit-note",
      "State variables are amounts (mg). CP and CPP are concentrations (mg/L). ",
      "RABS, RELIM, R_C_TO_P and R_P_TO_C are physical amount rates (mg/h). ",
      "DCDT and DCPDT are concentration derivatives (mg/L/h)."
    )
  )
}
