PK_MODEL_DEFINITIONS <- list(
  pk_1c_linear = list(
    label = "Model 1: 1C, first-order absorption, linear elimination",
    short_label = "1C linear",
    file = "pk_1c_linear",
    parameters = list(
      KA = list(label = "KA", value = 1.2, min = 0.001, step = 0.1, unit = "1/h",
                description = "First-order absorption rate constant"),
      CL = list(label = "CL", value = 5, min = 0.001, step = 0.5, unit = "L/h",
                description = "Systemic clearance"),
      V = list(label = "V", value = 20, min = 0.001, step = 1, unit = "L",
               description = "Apparent volume of distribution")
    ),
    equations = c(
      "CP = ACENT / V",
      "RABS = KA * AGUT",
      "RELIM = CL * CP",
      "dAGUT/dt = -RABS",
      "dACENT/dt = RABS - RELIM",
      "dAELIM/dt = RELIM",
      "dCP/dt = (RABS - RELIM) / V"
    ),
    features = c(
      "Linear, dose-proportional PK when parameters and F are fixed.",
      "KA controls absorption timing; CL/V controls the terminal rate.",
      "When KA is close to CL/V, the usual closed-form expression requires its limiting form."
    )
  ),
  pk_2c_linear = list(
    label = "Model 2: 2C, first-order absorption, linear elimination",
    short_label = "2C linear",
    file = "pk_2c_linear",
    parameters = list(
      KA = list(label = "KA", value = 1.2, min = 0.001, step = 0.1, unit = "1/h",
                description = "First-order absorption rate constant"),
      CL = list(label = "CL", value = 5, min = 0.001, step = 0.5, unit = "L/h",
                description = "Systemic clearance from the central compartment"),
      VC = list(label = "VC", value = 20, min = 0.001, step = 1, unit = "L",
                description = "Central volume"),
      Q = list(label = "Q", value = 3, min = 0, step = 0.5, unit = "L/h",
               description = "Inter-compartmental clearance"),
      VP = list(label = "VP", value = 30, min = 0.001, step = 1, unit = "L",
                description = "Peripheral volume")
    ),
    equations = c(
      "CP = ACENT / VC; CPP = APERI / VP",
      "RABS = KA * AGUT; RELIM = CL * CP",
      "R_C_TO_P = Q * CP; R_P_TO_C = Q * CPP",
      "dAGUT/dt = -RABS",
      "dACENT/dt = RABS - RELIM - R_C_TO_P + R_P_TO_C",
      "dAPERI/dt = R_C_TO_P - R_P_TO_C",
      "dAELIM/dt = RELIM",
      "dCP/dt = (RABS - RELIM - R_C_TO_P + R_P_TO_C) / VC"
    ),
    features = c(
      "Separates central and peripheral distribution.",
      "Q = 0 removes exchange with the peripheral compartment.",
      "Early distribution and the terminal phase require a sufficiently informative time grid."
    )
  ),
  pk_1c_mm_elimination = list(
    label = "Model 3: 1C, first-order absorption, MM elimination",
    short_label = "1C MM elimination",
    file = "pk_1c_mm_elimination",
    parameters = list(
      KA = list(label = "KA", value = 1.2, min = 0.001, step = 0.1, unit = "1/h",
                description = "First-order absorption rate constant"),
      V = list(label = "V", value = 20, min = 0.001, step = 1, unit = "L",
               description = "Apparent volume of distribution"),
      VMAX = list(label = "VMAX", value = 20, min = 0.001, step = 1, unit = "mg/h",
                  description = "Maximum elimination rate"),
      KM = list(label = "KM", value = 2, min = 0.001, step = 0.1, unit = "mg/L",
                description = "Concentration at half-maximal elimination rate")
    ),
    equations = c(
      "CP = ACENT / V",
      "RABS = KA * AGUT",
      "RELIM = VMAX * CP / (KM + CP)",
      "dAGUT/dt = -RABS",
      "dACENT/dt = RABS - RELIM",
      "dAELIM/dt = RELIM",
      "dCP/dt = (RABS - RELIM) / V"
    ),
    features = c(
      "At CP << KM, elimination is approximately linear with CL = VMAX/KM.",
      "At CP >> KM, the elimination rate approaches VMAX.",
      "Exposure can increase more than dose-proportionally when elimination saturates."
    )
  ),
  pk_1c_saturable_absorption = list(
    label = "Model 4: 1C, MM absorption, linear elimination",
    short_label = "1C saturable absorption",
    file = "pk_1c_saturable_absorption",
    parameters = list(
      VMAXA = list(label = "VMAXA", value = 100, min = 0.001, step = 5, unit = "mg/h",
                   description = "Maximum absorption rate"),
      KMA = list(label = "KMA", value = 100, min = 0.001, step = 5, unit = "mg",
                 description = "Depot amount at half-maximal absorption rate"),
      CL = list(label = "CL", value = 5, min = 0.001, step = 0.5, unit = "L/h",
                description = "Systemic clearance"),
      V = list(label = "V", value = 20, min = 0.001, step = 1, unit = "L",
               description = "Apparent volume of distribution")
    ),
    equations = c(
      "CP = ACENT / V",
      "RABS = VMAXA * AGUT / (KMA + AGUT)",
      "RELIM = CL * CP",
      "dAGUT/dt = -RABS",
      "dACENT/dt = RABS - RELIM",
      "dAELIM/dt = RELIM",
      "dCP/dt = (RABS - RELIM) / V"
    ),
    features = c(
      "At AGUT << KMA, absorption is approximately first-order with KA = VMAXA/KMA.",
      "At AGUT >> KMA, absorption approaches the constant rate VMAXA.",
      "Saturable absorption can delay Tmax and reduce dose-normalized Cmax at high doses."
    )
  )
)

PK_COMMON_DEFAULTS <- list(
  dose = 100,
  f = 1,
  end_time = 48,
  delta = 0.1
)

pk_model_choices <- function() {
  stats::setNames(names(PK_MODEL_DEFINITIONS),
                  vapply(PK_MODEL_DEFINITIONS, `[[`, character(1), "label"))
}

pk_default_values <- function(model_id) {
  definition <- PK_MODEL_DEFINITIONS[[model_id]]
  stopifnot(!is.null(definition))
  parameter_values <- lapply(definition$parameters, `[[`, "value")
  c(PK_COMMON_DEFAULTS, parameter_values)
}

pk_parameter_names <- function(model_id) {
  names(PK_MODEL_DEFINITIONS[[model_id]]$parameters)
}

