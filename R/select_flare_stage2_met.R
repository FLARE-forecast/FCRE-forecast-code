################################################################################
# select_flare_stage2_met(): pick the stage 2 (future) met FLARE will use.
#
# 1. Check the primary stage 2 met (e.g. gefs-v12/stage2) with
#    check_flare_stage2_met(), counting a partial download as an issue.
# 2. If there are any issues, check the fallback location (e.g.
#    gefs-v12-dyn/stage2); if that isn't already usable, download the forecast
#    from dynamical.org into it with flare_dynamical_met() and check again.
# 3. Point FLARE at whichever passes by rewriting the future_met_model line of
#    the configure_flare yml (FLAREr::run_flare() re-reads the yml from disk,
#    so changing the config object alone would not reach FLARE).
#
# If the fallback can't be used but the primary is still runnable (its only
# issue is a partial download that doesn't cut into the forecast horizon), the
# primary is used with a warning. If neither is usable, it stops.
#
# The yml line is rewritten every run, so it returns to the primary as soon as
# the primary is fine again (and recovers from an interrupted earlier run).
#
# Needs check_flare_met.R and dynamical_met/dynamical_met.R to be sourced:
#
#   source(file.path(lake_directory, "R", "check_flare_met.R"))
#   source(file.path(lake_directory, "R", "dynamical_met", "dynamical_met.R"))
#   source(file.path(lake_directory, "R", "select_flare_stage2_met.R"))
#   config <- select_flare_stage2_met(
#     config, lake_directory,
#     primary_met_model  = "gefs-v12/stage2/reference_datetime={reference_date}/site_id={site_id}",
#     fallback_met_model = "gefs-v12-dyn/stage2/reference_datetime={reference_date}/site_id={site_id}")
#   FLAREr::run_flare(...)
#
# Both paths are met$future_met_model templates, relative to s3$drivers$bucket
# (or met$local_met_directory). config must hold this run's run_config, e.g.
# straight from FLAREr::set_up_simulation().
#
# Returns the config with met$future_met_model set to the chosen location and
# attr(, "stage2_met_source") = "primary" or "fallback".
#
# Workflows gated on FLAREr::check_noaa_present() should call
# reset_flare_stage2_met() before each check: check_noaa_present() reads
# future_met_model from the yml, and would otherwise look for the next day's
# forecast in the fallback location after a fallback run.
################################################################################

select_flare_stage2_met <- function(config,
                                    lake_directory,
                                    primary_met_model,
                                    fallback_met_model,
                                    configure_run_file = "configure_run.yml",
                                    n_members = 31,
                                    ...) {
  if (!exists("check_flare_stage2_met", mode = "function")) stop("Source R/check_flare_met.R first.")
  if (!exists("flare_dynamical_met", mode = "function")) stop("Source R/dynamical_met/dynamical_met.R first.")

  with_model <- function(model) {
    cfg <- config
    cfg$met$future_met_model <- model
    cfg
  }
  check <- function(cfg) {
    check_flare_stage2_met(cfg, lake_directory, n_members = n_members,
                           fail_on_partial_cycle = TRUE, stop_on_fail = FALSE)
  }
  passed <- function(res) !any(res$status == "fail")
  # FLARE can still run if the only failure is the partial-cycle check
  runnable <- function(res) all(res$check[res$status == "fail"] == "full cycle")

  message("Checking primary stage 2 met")
  primary_res <- check(with_model(primary_met_model))

  if (passed(primary_res)) {
    met_source <- "primary"
  } else {
    message("Primary stage 2 met has issues; using dynamical.org met in the fallback location")
    fallback <- with_model(fallback_met_model)

    message("Checking existing fallback stage 2 met")
    fallback_res <- check(fallback)

    if (!passed(fallback_res)) {
      downloaded <- tryCatch({
        flare_dynamical_met(fallback, lake_directory,
                            historical = FALSE, overwrite = TRUE, n_members = n_members, ...)
        TRUE
      }, error = function(e) {
        message("dynamical.org download failed: ", conditionMessage(e))
        FALSE
      })
      if (downloaded) {
        message("Checking downloaded fallback stage 2 met")
        fallback_res <- check(fallback)
      }
    }

    if (passed(fallback_res)) {
      met_source <- "fallback"
    } else if (runnable(primary_res)) {
      warning("Fallback stage 2 met is not usable; running FLARE with the primary stage 2 met, ",
              "which has a partial forecast cycle but covers the forecast horizon.", call. = FALSE)
      met_source <- "primary"
    } else {
      failed <- function(res) paste0("    ", res$check[res$status == "fail"], ": ",
                                     res$detail[res$status == "fail"], collapse = "\n")
      stop("No usable stage 2 met for ", config$location$site_id, " ",
           as.Date(lubridate::as_datetime(config$run_config$forecast_start_datetime)), ".\n",
           "  primary:\n", failed(primary_res), "\n",
           "  fallback:\n", failed(fallback_res), call. = FALSE)
    }
  }

  model <- if (met_source == "primary") primary_met_model else fallback_met_model
  .set_future_met_model(config, configure_run_file, model)
  message("FLARE will use ", met_source, " stage 2 met: ", model)

  config$met$future_met_model <- model
  attr(config, "stage2_met_source") <- met_source
  invisible(config)
}

#' Point the configure_flare yml back at the primary stage 2 met
reset_flare_stage2_met <- function(config, primary_met_model, configure_run_file = "configure_run.yml") {
  .set_future_met_model(config, configure_run_file, primary_met_model)
}

# Rewrite the future_met_model line of the configure_flare yml in place,
# leaving the rest of the file (comments included) untouched
.set_future_met_model <- function(config, configure_run_file, model) {
  config_dir <- config$file_path$configuration_directory
  run_config <- yaml::read_yaml(file.path(config_dir, configure_run_file))
  flare_file <- file.path(config_dir, run_config$configure_flare)

  lines <- readLines(flare_file, warn = FALSE)
  i <- grep("^\\s*future_met_model\\s*:", lines)
  if (length(i) != 1) {
    stop("Expected exactly one uncommented future_met_model line in ", flare_file)
  }

  new_line <- paste0(sub("^(\\s*future_met_model\\s*:).*$", "\\1", lines[i]), " '", model, "'")
  if (!identical(new_line, lines[i])) {
    lines[i] <- new_line
    writeLines(lines, flare_file)
  }
  invisible(flare_file)
}
