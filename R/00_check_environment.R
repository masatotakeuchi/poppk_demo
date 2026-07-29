root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
                      winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "utils.R"))
set_project_root(root)
ensure_directories()
configure_rxode_build()

script_name <- "00_check_environment"
log_message(script_name, "Starting environment check")

required <- c("rxode2", "ggplot2", "dplyr", "readr", "tidyr", "purrr", "yaml")
phase_later <- c("nlmixr2", "nlmixr2plot", "xpose.nlmixr2")
optional <- c("patchwork", "quarto")
packages <- unique(c(required, phase_later, optional))

package_table <- data.frame(
  package = packages,
  role = c(
    rep("required_phase1", length(required)),
    rep("required_later_phase", length(phase_later)),
    rep("optional", length(optional))
  ),
  installed = vapply(packages, requireNamespace, logical(1), quietly = TRUE),
  version = vapply(
    packages,
    function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_,
    character(1)
  )
)

write_csv_safe(package_table, "output/tables/package_versions.csv")
missing_required <- package_table$package[package_table$role == "required_phase1" & !package_table$installed]
assert_that(length(missing_required) == 0L,
            paste("Missing required Phase 1 packages:", paste(missing_required, collapse = ", ")))

compile_status <- "not_run"
compile_message <- NA_character_
tryCatch({
  smoke_model <- rxode2::rxode2({
    d/dt(depot) = -KA * depot
    d/dt(central) = KA * depot - CL / Vc * central
    concentration = central / Vc
  })
  smoke_events <- data.frame(ID = c(1, 1), TIME = c(0, 1), EVID = c(1, 0),
                             AMT = c(1, 0), CMT = c(1, 2))
  smoke_cov <- data.frame(ID = 1, CL = 1, Vc = 10, KA = 1)
  smoke <- rxode2::rxSolve(
    smoke_model, events = smoke_events, iCov = smoke_cov,
    addDosing = TRUE, returnType = "data.frame"
  )
  stopifnot(nrow(smoke) == 2L, is.finite(smoke$concentration[2]))
  compile_status <- "ok"
}, error = function(e) {
  compile_status <<- "failed"
  compile_message <<- conditionMessage(e)
})

toolchain_table <- data.frame(
  item = c("R", "platform", "make", "gcc", "R_MAKEVARS_USER", "rxode2_compile_smoke_test"),
  value = c(
    R.version.string,
    R.version$platform,
    Sys.which("make"),
    Sys.which("gcc"),
    Sys.getenv("R_MAKEVARS_USER", unset = ""),
    compile_status
  )
)
write_csv_safe(toolchain_table, "output/tables/environment_check.csv")

session_lines <- c(
  capture.output(sessionInfo()),
  "",
  "Package availability:",
  capture.output(print(package_table, row.names = FALSE)),
  "",
  paste("rxode2 compile smoke test:", compile_status),
  if (!is.na(compile_message)) paste("compile message:", compile_message) else NULL
)
writeLines(session_lines, project_path("session_info.txt"), useBytes = TRUE)

assert_that(compile_status == "ok", paste("rxode2 compile smoke test failed:", compile_message))
log_message(script_name, "Environment check complete; rxode2 compile smoke test passed")

