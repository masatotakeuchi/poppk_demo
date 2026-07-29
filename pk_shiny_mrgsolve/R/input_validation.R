is_single_finite_numeric <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
}

validate_simulation_inputs <- function(model_id, values) {
  errors <- character(0)

  if (!model_id %in% names(PK_MODEL_DEFINITIONS)) {
    errors <- c(errors, "PKモデルの選択が不正です。")
  }

  required <- c("dose", "f", "end_time", "delta")
  if (model_id %in% names(PK_MODEL_DEFINITIONS)) {
    required <- c(required, pk_parameter_names(model_id))
  }

  labels <- c(
    dose = "Dose", f = "F", end_time = "simulation end time", delta = "output interval",
    KA = "KA", CL = "CL", V = "V", VC = "VC", Q = "Q", VP = "VP",
    VMAX = "VMAX", KM = "KM", VMAXA = "VMAXA", KMA = "KMA"
  )

  for (name in required) {
    value <- values[[name]]
    if (is.null(value) || length(value) == 0L || anyNA(value)) {
      errors <- c(errors, sprintf("%sは必須です。", labels[[name]]))
    } else if (!is_single_finite_numeric(value)) {
      errors <- c(errors, sprintf("%sには有限の数値を1つ入力してください。", labels[[name]]))
    }
  }

  if (length(errors) == 0L) {
    if (values$dose <= 0) errors <- c(errors, "Doseは0より大きい値にしてください。")
    if (values$f <= 0 || values$f > 1) errors <- c(errors, "Fは0より大きく1以下にしてください。")
    if (values$end_time <= 0) errors <- c(errors, "simulation end timeは0より大きい値にしてください。")
    if (values$delta <= 0) errors <- c(errors, "output intervalは0より大きい値にしてください。")
    if (values$delta >= values$end_time) {
      errors <- c(errors, "output intervalはsimulation end timeより小さくしてください。")
    }

    positive_parameters <- intersect(c("KA", "CL", "V", "VC", "VP", "VMAX", "KM", "VMAXA", "KMA"), required)
    for (name in positive_parameters) {
      if (values[[name]] <= 0) {
        errors <- c(errors, sprintf("%sは0より大きい値にしてください。", labels[[name]]))
      }
    }
    if ("Q" %in% required && values$Q < 0) {
      errors <- c(errors, "Qは0以上の値にしてください。")
    }
  }

  if (length(errors) > 0L) {
    stop(paste(c("入力内容を確認してください。", paste0("- ", unique(errors))), collapse = "\n"),
         call. = FALSE)
  }

  invisible(TRUE)
}

