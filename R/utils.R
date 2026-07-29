options(stringsAsFactors = FALSE)

set_project_root <- function(path) {
  options(poppk.project_root = normalizePath(path, winslash = "/", mustWork = TRUE))
  invisible(getOption("poppk.project_root"))
}

project_root <- function() {
  root <- getOption("poppk.project_root")
  if (is.null(root)) {
    root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  }
  root
}

project_path <- function(...) file.path(project_root(), ...)

script_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 0L) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }
  script_file <- sub("^--file=", "", file_arg[[1]])
  normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = TRUE)
}

ensure_directories <- function() {
  dirs <- c(
    "config", "data/raw", "data/derived", "data/qc", "data/simulation",
    "R", "models", "output/tables", "output/figures/eda",
    "output/figures/base_model", "output/figures/final_model",
    "output/figures/vpc", "output/model_fits", "output/logs", "report"
  )
  invisible(vapply(project_path(dirs), dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

configure_rxode_build <- function() {
  makevars <- project_path("config", "Makevars.win")
  compiler <- "C:/rtools45/x86_64-w64-mingw32.static.posix/bin/gcc.exe"
  if (.Platform$OS.type == "windows" && file.exists(makevars) && file.exists(compiler)) {
    Sys.setenv(R_MAKEVARS_USER = makevars)
  }
  invisible(Sys.getenv("R_MAKEVARS_USER", unset = NA_character_))
}

load_yaml <- function(relative_path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required. Install it before running this project.", call. = FALSE)
  }
  yaml::read_yaml(project_path(relative_path))
}

write_csv_safe <- function(x, relative_path, na = "") {
  path <- project_path(relative_path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(x, path, na = na)
  invisible(path)
}

log_message <- function(script_name, ..., level = "INFO") {
  ensure_directories()
  text <- paste0(...)
  line <- sprintf("%s [%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level, text)
  cat(line, "\n")
  cat(line, "\n", file = project_path("output", "logs", paste0(script_name, ".log")), append = TRUE)
  invisible(line)
}

assert_that <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  invisible(TRUE)
}

cv_to_log_sd <- function(cv) sqrt(log1p(cv^2))

rtruncnorm_simple <- function(n, mean, sd, lower, upper) {
  out <- numeric(0)
  while (length(out) < n) {
    candidates <- stats::rnorm(max(n, n - length(out)), mean = mean, sd = sd)
    out <- c(out, candidates[candidates >= lower & candidates <= upper])
  }
  out[seq_len(n)]
}

rtrunclnorm_simple <- function(n, median, log_sd, lower, upper) {
  out <- numeric(0)
  while (length(out) < n) {
    candidates <- stats::rlnorm(max(n, n - length(out)), meanlog = log(median), sdlog = log_sd)
    out <- c(out, candidates[candidates >= lower & candidates <= upper])
  }
  out[seq_len(n)]
}

rescale_median_bounded <- function(x, target, lower, upper, multiplicative = TRUE) {
  if (multiplicative) {
    x <- x * target / stats::median(x)
  } else {
    x <- x + target - stats::median(x)
  }
  pmin(upper, pmax(lower, x))
}

time_window <- function(time) {
  cut(
    time,
    breaks = c(-Inf, 1, 3, 8, 24, Inf),
    labels = c("0-1 h", ">1-3 h", ">3-8 h", ">8-24 h", ">24-48 h"),
    right = TRUE
  )
}

theme_poppk <- function() {
  ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}

save_eda_plot <- function(plot, filename, width = 8, height = 5.5) {
  ggplot2::ggsave(
    filename = project_path("output", "figures", "eda", filename),
    plot = plot, width = width, height = height, dpi = 160, bg = "white"
  )
  invisible(plot)
}

