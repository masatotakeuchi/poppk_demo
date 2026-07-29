central_volume_for_model <- function(model_id, values) {
  if (identical(model_id, "pk_2c_linear")) values$VC else values$V
}

run_pk_simulation <- function(models, model_id, values) {
  validate_simulation_inputs(model_id, values)
  if (is.null(models[[model_id]])) {
    stop(sprintf("Compiled model '%s' is not available.", model_id), call. = FALSE)
  }

  parameter_names <- pk_parameter_names(model_id)
  parameters <- values[parameter_names]
  model <- do.call(mrgsolve::param, c(list(models[[model_id]]), parameters))
  model <- mrgsolve::update(
    model,
    start = 0,
    end = values$end_time,
    delta = values$delta,
    atol = 1e-10,
    rtol = 1e-10
  )

  input_amount <- values$dose * values$f
  dose_event <- mrgsolve::ev(time = 0, amt = input_amount, cmt = "AGUT")
  model <- mrgsolve::ev(model, dose_event)

  simulation <- mrgsolve::mrgsim_df(model, add = values$end_time)
  simulation <- simulation[order(simulation$time, seq_len(nrow(simulation))), , drop = FALSE]
  simulation <- simulation[!duplicated(simulation$time, fromLast = TRUE), , drop = FALSE]
  rownames(simulation) <- NULL

  required_outputs <- c(
    "CP", "CPP", "DCDT", "DCPDT", "RABS", "RELIM",
    "R_C_TO_P", "R_P_TO_C", "AGUT", "ACENT", "APERI", "AELIM"
  )
  for (name in setdiff(required_outputs, names(simulation))) {
    simulation[[name]] <- 0
  }

  central_volume <- central_volume_for_model(model_id, values)
  simulation$ABS_AMOUNT_CONTRIB <- simulation$RABS
  simulation$ELIM_AMOUNT_CONTRIB <- -simulation$RELIM
  simulation$C_TO_P_AMOUNT_CONTRIB <- -simulation$R_C_TO_P
  simulation$P_TO_C_AMOUNT_CONTRIB <- simulation$R_P_TO_C
  simulation$TOTAL_CENTRAL_AMOUNT_RATE <-
    simulation$ABS_AMOUNT_CONTRIB +
    simulation$ELIM_AMOUNT_CONTRIB +
    simulation$C_TO_P_AMOUNT_CONTRIB +
    simulation$P_TO_C_AMOUNT_CONTRIB

  simulation$ABS_CONC_CONTRIB <- simulation$ABS_AMOUNT_CONTRIB / central_volume
  simulation$ELIM_CONC_CONTRIB <- simulation$ELIM_AMOUNT_CONTRIB / central_volume
  simulation$C_TO_P_CONC_CONTRIB <- simulation$C_TO_P_AMOUNT_CONTRIB / central_volume
  simulation$P_TO_C_CONC_CONTRIB <- simulation$P_TO_C_AMOUNT_CONTRIB / central_volume
  simulation$DCDT_FROM_COMPONENTS <-
    simulation$ABS_CONC_CONTRIB +
    simulation$ELIM_CONC_CONTRIB +
    simulation$C_TO_P_CONC_CONTRIB +
    simulation$P_TO_C_CONC_CONTRIB

  simulation$INPUT_AMOUNT <- input_amount
  simulation$TOTAL_ACCOUNTED_AMOUNT <-
    simulation$AGUT + simulation$ACENT + simulation$APERI + simulation$AELIM
  simulation$MASS_BALANCE_ERROR <- input_amount - simulation$TOTAL_ACCOUNTED_AMOUNT

  if (any(!is.finite(as.matrix(simulation[vapply(simulation, is.numeric, logical(1))])))) {
    stop("The solver returned a non-finite value. Check the input scale and parameters.", call. = FALSE)
  }

  list(
    model_id = model_id,
    model_label = PK_MODEL_DEFINITIONS[[model_id]]$label,
    values = values,
    input_amount = input_amount,
    central_volume = central_volume,
    data = simulation
  )
}
