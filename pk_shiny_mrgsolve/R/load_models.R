pk_required_runtime_packages <- function() c("mrgsolve", "shiny", "ggplot2")

configure_pk_build_toolchain <- function(app_dir) {
  makevars <- file.path(app_dir, "config", "Makevars.win")
  compiler <- "C:/rtools45/x86_64-w64-mingw32.static.posix/bin/gcc.exe"
  if (.Platform$OS.type == "windows" && file.exists(makevars) && file.exists(compiler)) {
    Sys.setenv(R_MAKEVARS_USER = normalizePath(makevars, winslash = "/", mustWork = TRUE))
  }
  invisible(Sys.getenv("R_MAKEVARS_USER", unset = NA_character_))
}

check_pk_runtime_packages <- function() {
  required <- pk_required_runtime_packages()
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop(
      paste0(
        "Required packages are not installed: ", paste(missing, collapse = ", "), ".\n",
        "This app never installs packages automatically. Install them explicitly, then restart R."
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

load_pk_models <- function(app_dir, quiet = TRUE) {
  if (!requireNamespace("mrgsolve", quietly = TRUE)) {
    stop("Package 'mrgsolve' is required to compile the PK models.", call. = FALSE)
  }
  configure_pk_build_toolchain(app_dir)
  model_dir <- file.path(app_dir, "models")
  stopifnot(dir.exists(model_dir))

  build_dir <- file.path(tempdir(), "pk_shiny_mrgsolve_build")
  dir.create(build_dir, recursive = TRUE, showWarnings = FALSE)

  models <- lapply(PK_MODEL_DEFINITIONS, function(definition) {
    mrgsolve::mread_cache(
      model = definition$file,
      project = model_dir,
      soloc = build_dir,
      quiet = quiet,
      preclean = FALSE
    )
  })
  names(models) <- names(PK_MODEL_DEFINITIONS)
  models
}
