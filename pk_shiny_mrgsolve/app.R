resolve_app_directory <- function() {
  frame_files <- unlist(lapply(sys.frames(), function(frame) {
    if (!is.null(frame$ofile)) frame$ofile else character(0)
  }), use.names = FALSE)
  candidates <- unique(c(
    getwd(),
    dirname(frame_files),
    dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
  ))
  candidates <- candidates[nzchar(candidates)]
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "app.R")) &&
        dir.exists(file.path(candidate, "models")) &&
        dir.exists(file.path(candidate, "R"))) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }
  stop("Could not locate the pk_shiny_mrgsolve application directory.", call. = FALSE)
}

APP_DIR <- resolve_app_directory()

source_order <- c(
  "model_definitions.R",
  "input_validation.R",
  "format_results.R",
  "load_models.R",
  "run_simulation.R",
  "calculate_metrics.R",
  "scenario_comparison.R",
  "plot_concentration.R",
  "plot_derivative.R",
  "plot_rates.R"
)
invisible(lapply(file.path(APP_DIR, "R", source_order), source, local = FALSE))

check_pk_runtime_packages()

# Compile each model once for the R process. User input only updates parameters.
PK_MODELS <- load_pk_models(APP_DIR)

ui <- shiny::fluidPage(
  shiny::tags$head(
    shiny::includeCSS(file.path(APP_DIR, "www", "styles.css"))
  ),
  shiny::div(
    class = "app-header",
    shiny::tags$h1("PK ODE Simulation Lab"),
    shiny::tags$p("Explore concentration, dC/dt, rate decomposition, and mass balance with mrgsolve.")
  ),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::selectInput(
        "model", "PK model",
        choices = pk_model_choices(),
        selected = "pk_1c_linear"
      ),
      shiny::numericInput("dose", "Dose (mg)", value = PK_COMMON_DEFAULTS$dose, min = 0, step = 10),
      shiny::numericInput("f", "Bioavailability, F", value = PK_COMMON_DEFAULTS$f, min = 0, max = 1, step = 0.05),
      shiny::numericInput(
        "end_time", "Simulation end time (h)",
        value = PK_COMMON_DEFAULTS$end_time, min = 0.01, step = 1
      ),
      shiny::numericInput(
        "delta", "Output interval (h)",
        value = PK_COMMON_DEFAULTS$delta, min = 0.001, step = 0.05
      ),
      shiny::tags$hr(),
      shiny::uiOutput("model_parameters"),
      shiny::textInput(
        "scenario_label", "Scenario label (optional)",
        value = "", placeholder = "e.g. Reference, High dose"
      ),
      shiny::div(
        class = "button-row",
        shiny::actionButton("simulate", "Simulate / Add", class = "btn-primary"),
        shiny::actionButton("reset", "Reset", class = "btn-default")
      ),
      shiny::actionButton(
        "clear_comparison", "Clear comparison",
        class = "btn-warning btn-block"
      ),
      shiny::downloadButton("download_csv", "Download comparison CSV", class = "btn-success"),
      shiny::uiOutput("validation_message"),
      shiny::uiOutput("simulation_status"),
      shiny::uiOutput("scenario_list")
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        id = "results_tabs",
        shiny::tabPanel(
          "Concentration",
          shiny::plotOutput("concentration_linear", height = "430px"),
          shiny::uiOutput("semilog_warning"),
          shiny::plotOutput("concentration_semilog", height = "430px")
        ),
        shiny::tabPanel(
          "dC/dt",
          shiny::plotOutput("derivative_plot", height = "500px")
        ),
        shiny::tabPanel(
          "Rate decomposition",
          shiny::div(
            class = "rate-explanation",
            "The first plot shows signed amount-rate contributions (mg/h). ",
            "The second divides each contribution by the central volume and uses mg/L/h. ",
            "The two units are never overlaid."
          ),
          shiny::plotOutput("amount_rate_plot", height = "430px"),
          shiny::plotOutput("concentration_rate_plot", height = "430px")
        ),
        shiny::tabPanel(
          "Summary",
          shiny::tags$h3("Scenario comparison"),
          shiny::tags$p(
            class = "unit-note",
            "The first added scenario is the reference for percentage changes. ",
            "Tmax is compared as an absolute time difference."
          ),
          shiny::div(
            class = "comparison-table",
            shiny::tableOutput("comparison_table")
          ),
          shiny::tags$h3("Latest scenario details"),
          shiny::tableOutput("summary_table")
        ),
        shiny::tabPanel(
          "Model equations",
          shiny::uiOutput("model_equations")
        ),
        shiny::tabPanel(
          "Simulation data",
          shiny::div(class = "simulation-table", shiny::tableOutput("simulation_table"))
        )
      )
    )
  )
)

server <- function(input, output, session) {
  last_error <- shiny::reactiveVal(NULL)
  last_run_label <- shiny::reactiveVal(NULL)
  latest_result <- shiny::reactiveVal(NULL)
  simulation_results <- shiny::reactiveVal(list())
  scenario_counter <- shiny::reactiveVal(0L)

  output$model_parameters <- shiny::renderUI({
    definition <- PK_MODEL_DEFINITIONS[[input$model]]
    shiny::tagList(lapply(names(definition$parameters), function(name) {
      parameter <- definition$parameters[[name]]
      shiny::numericInput(
        inputId = name,
        label = sprintf("%s (%s)", parameter$label, parameter$unit),
        value = parameter$value,
        min = parameter$min,
        step = parameter$step
      )
    }))
  })

  collect_values <- function() {
    values <- list(
      dose = input$dose,
      f = input$f,
      end_time = input$end_time,
      delta = input$delta
    )
    for (name in pk_parameter_names(input$model)) {
      values[[name]] <- input[[name]]
    }
    values
  }

  shiny::observeEvent(input$simulate, {
    values <- collect_values()
    tryCatch(
      {
        validate_simulation_inputs(input$model, values)
        result <- run_pk_simulation(PK_MODELS, input$model, values)
        requested_label <- if (is.null(input$scenario_label)) {
          ""
        } else {
          trimws(input$scenario_label)
        }
        if (!nzchar(requested_label)) {
          next_index <- scenario_counter() + 1L
          scenario_counter(next_index)
          requested_label <- sprintf(
            "Scenario %d: %s, Dose %s mg",
            next_index,
            PK_MODEL_DEFINITIONS[[input$model]]$short_label,
            format(signif(values$dose, 6))
          )
        }
        result$scenario_label <- requested_label

        scenarios <- simulation_results()
        existing_labels <- vapply(
          scenarios, scenario_label, character(1), fallback = ""
        )
        matching_index <- match(requested_label, existing_labels)
        if (is.na(matching_index)) {
          scenarios[[length(scenarios) + 1L]] <- result
          action <- "Added"
        } else {
          scenarios[[matching_index]] <- result
          action <- "Updated"
        }
        simulation_results(scenarios)
        latest_result(result)
        last_error(NULL)
        last_run_label(sprintf(
          "%s scenario: %s at %s",
          action,
          requested_label,
          format(Sys.time(), "%Y-%m-%d %H:%M:%S")
        ))
      },
      error = function(error) {
        last_error(conditionMessage(error))
        shiny::showNotification(conditionMessage(error), type = "error", duration = NULL)
      }
    )
  }, ignoreInit = TRUE)

  require_simulation <- function() {
    result <- latest_result()
    shiny::validate(shiny::need(
      !is.null(result),
      "Enter valid settings and press Simulate to generate results."
    ))
    result
  }

  require_simulations <- function() {
    results <- simulation_results()
    shiny::validate(shiny::need(
      length(results) > 0L,
      "Add at least one scenario with Simulate / Add."
    ))
    results
  }

  output$validation_message <- shiny::renderUI({
    message <- last_error()
    if (is.null(message)) return(NULL)
    shiny::div(
      class = "alert alert-danger validation-box",
      shiny::tags$strong("Simulation was not run."),
      shiny::tags$pre(message)
    )
  })

  output$simulation_status <- shiny::renderUI({
    label <- last_run_label()
    if (is.null(label)) {
      shiny::div(class = "simulation-status", "No simulation has been run in this session.")
    } else {
      shiny::div(class = "simulation-status success", label)
    }
  })

  output$scenario_list <- shiny::renderUI({
    scenarios <- simulation_results()
    if (length(scenarios) == 0L) return(NULL)
    shiny::tagList(
      shiny::tags$h5(sprintf("Comparison scenarios (%d)", length(scenarios))),
      shiny::tags$ol(
        class = "scenario-list",
        lapply(scenarios, function(result) shiny::tags$li(scenario_label(result)))
      )
    )
  })

  shiny::observeEvent(input$clear_comparison, {
    simulation_results(list())
    latest_result(NULL)
    last_error(NULL)
    last_run_label(NULL)
    shiny::showNotification("All comparison scenarios were cleared.", type = "message")
  }, ignoreInit = TRUE)

  shiny::observeEvent(input$reset, {
    session$reload()
  })

  output$concentration_linear <- shiny::renderPlot({
    plot_concentration_overlay(require_simulations())
  })

  output$concentration_semilog <- shiny::renderPlot({
    plot_concentration_semilog_overlay(require_simulations())
  })

  output$semilog_warning <- shiny::renderUI({
    excluded <- semilog_exclusion_count_overlay(require_simulations())
    if (excluded == 0L) return(NULL)
    shiny::div(
      class = "alert alert-warning",
      sprintf(
        "Semi-log plot excluded %d row(s) with CP <= 0 or non-finite CP. The simulation data were not modified.",
        excluded
      )
    )
  })

  output$derivative_plot <- shiny::renderPlot({
    plot_derivative_overlay(require_simulations())
  })

  output$amount_rate_plot <- shiny::renderPlot({
    plot_amount_rates_overlay(require_simulations())
  })

  output$concentration_rate_plot <- shiny::renderPlot({
    plot_concentration_rates_overlay(require_simulations())
  })

  output$comparison_table <- shiny::renderTable({
    format_comparison_metrics(require_simulations())
  }, striped = TRUE, bordered = TRUE, spacing = "xs", digits = 7)

  output$summary_table <- shiny::renderTable({
    calculate_summary_metrics(require_simulation())
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$model_equations <- shiny::renderUI({
    model_equation_ui(input$model)
  })

  output$simulation_table <- shiny::renderTable({
    format_simulation_data(require_simulation())
  }, striped = TRUE, bordered = TRUE, spacing = "xs", digits = 7)

  output$download_csv <- shiny::downloadHandler(
    filename = function() {
      "pk_scenario_comparison.csv"
    },
    content = function(file) {
      results <- simulation_results()
      shiny::req(length(results) > 0L)
      utils::write.csv(
        combine_simulation_results(results),
        file,
        row.names = FALSE,
        na = ""
      )
    },
    contentType = "text/csv"
  )
}

shiny::shinyApp(ui, server)
