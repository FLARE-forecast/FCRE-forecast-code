################################################################################
# check_flare_stage2_met(): check the stage 2 (future) met forecast a FLARE run
# will use, before running FLARE.
#
#   source("R/check_flare_met.R")
#   config <- FLAREr:::set_up_simulation(configure_run_file, lake_directory,
#                                        config_set_name = config_set_name)
#   check_flare_stage2_met(config, lake_directory)   # stops if FLARE would fail
#   FLAREr::run_flare(...)
#
# The file is found the same way FLAREr::create_met_files() finds it:
#   S3:    <s3$drivers$bucket>/<met$future_met_model>
#   local: <lake_directory>/<met$local_met_directory>/<met$future_met_model>
# with {site_id} and {reference_date} filled in.
#
# For forecast_horizon > 16 days FLAREr uses the forecast cycle from
# met$forecast_lag_days earlier, so that cycle is the one checked here.
#
# Checks (over the forecast window: start of that cycle to
# forecast_start_datetime + forecast_horizon, hourly):
#   file        the forecast exists and can be read
#   columns     datetime, parameter, variable, prediction are present
#   variables   every met variable FLARE uses is present
#   members     at least n_members ensemble members
#   coverage    every member has every variable at every hour of the window
#   missing     no NA / NaN / Inf values in the window
#   duplicates  no repeated member/variable/datetime rows (breaks pivot_wider)
#   units       values in physically plausible ranges for FLARE's units
#               (catches e.g. temperature in degC or RH in %)
#   full cycle  all members end at the same time (a partial download);
#               a warning, or a failure with fail_on_partial_cycle = TRUE
#   historical  every member also exists in the stage 3 (historical) met,
#               which FLAREr joins to the forecast by member
#
# Returns (invisibly) a data frame with one row per check: check, status
# ("pass", "warn", "fail") and detail. With stop_on_fail = TRUE (default) it
# stops with the failed checks listed if any check fails.
#
# To scan several days:
#   purrr::map(dates, \(d) check_flare_stage2_met(config, lake_directory,
#                                                 reference_date = d,
#                                                 stop_on_fail = FALSE))
################################################################################

check_flare_stage2_met <- function(config,
                                   lake_directory,
                                   reference_date = config$run_config$forecast_start_datetime,
                                   forecast_horizon = config$run_config$forecast_horizon,
                                   n_members = 31,
                                   check_historical = TRUE,
                                   fail_on_partial_cycle = FALSE,
                                   stop_on_fail = TRUE,
                                   verbose = TRUE) {
  site_id <- config$location$site_id
  run_start <- lubridate::floor_date(lubridate::as_datetime(reference_date, tz = "UTC"), "day")
  forecast_horizon <- as.numeric(forecast_horizon)
  # the forecast cycle FLAREr reads: for horizons > 16 days it uses the cycle
  # from met$forecast_lag_days earlier (see FLAREr::run_flare)
  forecast_start <- .cfm_met_reference(config, run_start, forecast_horizon)
  reference_date <- as.Date(forecast_start)
  forecast_end <- run_start + lubridate::days(forecast_horizon)
  window_times <- seq(forecast_start, forecast_end, by = "1 hour")

  results <- data.frame(check = character(0), status = character(0), detail = character(0))
  add <- function(check, status, detail = "") {
    results[nrow(results) + 1, ] <<- list(check, status, detail)
  }

  # ---- locate and read -------------------------------------------------------
  location <- .cfm_dataset(config, lake_directory, config$met$future_met_model,
                           config$met$future_met_use_s3, site_id, reference_date)

  met <- tryCatch(
    arrow::open_dataset(location$path) |> dplyr::collect(),
    error = function(e) e
  )

  if (inherits(met, "error") || nrow(met) == 0) {
    add("file", "fail", paste0("could not read ", location$label,
                               if (inherits(met, "error")) paste0(": ", conditionMessage(met)) else " (no rows)"))
    return(.cfm_finish(results, site_id, reference_date, stop_on_fail, verbose))
  }
  add("file", "pass", location$label)

  needed_cols <- c("datetime", "parameter", "variable", "prediction")
  missing_cols <- setdiff(needed_cols, names(met))
  if (length(missing_cols) > 0) {
    add("columns", "fail", paste("missing column(s):", paste(missing_cols, collapse = ", ")))
    return(.cfm_finish(results, site_id, reference_date, stop_on_fail, verbose))
  }
  if (!is.numeric(met$prediction)) {
    add("columns", "fail", paste0("prediction is ", class(met$prediction)[1], ", not numeric"))
    return(.cfm_finish(results, site_id, reference_date, stop_on_fail, verbose))
  }
  add("columns", "pass")

  met$datetime <- lubridate::as_datetime(met$datetime, tz = "UTC")

  # ---- variables ---------------------------------------------------------------
  # what FLAREr::create_met_files() uses; wind can be components or wind_speed
  needed_vars <- c("air_temperature",
                   "relative_humidity",
                   "surface_downwelling_shortwave_flux_in_air",
                   "surface_downwelling_longwave_flux_in_air",
                   "precipitation_flux")
  wind_vars <- if ("wind_speed" %in% met$variable) "wind_speed" else c("eastward_wind", "northward_wind")
  needed_vars <- c(needed_vars, wind_vars)

  missing_vars <- setdiff(needed_vars, unique(met$variable))
  if (length(missing_vars) > 0) {
    add("variables", "fail", paste("missing:", paste(missing_vars, collapse = ", ")))
  } else {
    add("variables", "pass")
  }
  present_vars <- intersect(needed_vars, unique(met$variable))

  # ---- members -----------------------------------------------------------------
  members <- sort(unique(met$parameter))
  if (!is.null(n_members) && length(members) < n_members) {
    add("members", "fail", paste0(length(members), " member(s), expected ", n_members))
  } else {
    add("members", "pass", paste(length(members), "members"))
  }

  window <- met |>
    dplyr::filter(variable %in% present_vars,
                  datetime >= forecast_start,
                  datetime <= forecast_end)

  # ---- duplicates --------------------------------------------------------------
  dups <- window |> dplyr::count(parameter, variable, datetime) |> dplyr::filter(n > 1)
  if (nrow(dups) > 0) {
    add("duplicates", "fail", paste0(nrow(dups), " repeated member/variable/datetime combination(s), e.g. member ",
                                     dups$parameter[1], " ", dups$variable[1], " ", format(dups$datetime[1])))
  } else {
    add("duplicates", "pass")
  }

  # ---- coverage: every member x variable x hour ---------------------------------
  expected <- tidyr::expand_grid(parameter = members, variable = present_vars, datetime = window_times)
  gaps <- dplyr::anti_join(expected, dplyr::distinct(window, parameter, variable, datetime),
                           by = c("parameter", "variable", "datetime"))
  if (nrow(gaps) > 0) {
    by_member <- gaps |>
      dplyr::group_by(parameter) |>
      dplyr::summarise(n = dplyr::n(), first = min(datetime), .groups = "drop")
    add("coverage", "fail", paste0(
      nrow(gaps), " missing member/variable/hour value(s) between ", format(forecast_start), " and ",
      format(forecast_end), " in ", nrow(by_member), " member(s) (",
      .cfm_list(paste0(by_member$parameter, " from ", format(by_member$first, "%Y-%m-%d %H:%M"))), ")"))
  } else {
    add("coverage", "pass", paste0(format(forecast_start, "%Y-%m-%d %H:%M"), " to ",
                                   format(forecast_end, "%Y-%m-%d %H:%M"), " hourly"))
  }

  # ---- missing values ----------------------------------------------------------
  bad <- window |> dplyr::filter(!is.finite(prediction))
  if (nrow(bad) > 0) {
    by_var <- bad |> dplyr::count(variable)
    add("missing", "fail", paste0(nrow(bad), " NA/NaN/Inf value(s): ",
                                  .cfm_list(paste0(by_var$variable, " (", by_var$n, ")"))))
  } else {
    add("missing", "pass")
  }

  # ---- units / plausible ranges -----------------------------------------------
  limits <- data.frame(
    variable = c("air_temperature", "relative_humidity",
                 "surface_downwelling_shortwave_flux_in_air", "surface_downwelling_longwave_flux_in_air",
                 "precipitation_flux", "eastward_wind", "northward_wind", "wind_speed", "air_pressure"),
    lower = c(180, 0, 0, 50, 0, -75, -75, 0, 30000),
    upper = c(340, 1.5, 1500, 700, 0.05, 75, 75, 75, 110000),
    hint = c("K expected (degC?)", "0-1 fraction expected (percent?)", "W m-2", "W m-2",
             "kg m-2 s-1 expected (mm per step?)", "m s-1", "m s-1", "m s-1", "Pa expected (hPa?)")
  )
  ranges <- window |>
    dplyr::filter(is.finite(prediction)) |>
    dplyr::group_by(variable) |>
    dplyr::summarise(min = min(prediction), max = max(prediction), .groups = "drop") |>
    dplyr::inner_join(limits, by = "variable") |>
    dplyr::filter(min < lower | max > upper)
  if (nrow(ranges) > 0) {
    add("units", "fail", .cfm_list(paste0(ranges$variable, " ", signif(ranges$min, 4), " to ",
                                          signif(ranges$max, 4), " [", ranges$hint, "]"), n = Inf))
  } else {
    add("units", "pass")
  }

  # ---- full cycle: members ending early means a partial download ---------------
  member_end <- met |>
    dplyr::filter(variable %in% present_vars, is.finite(prediction)) |>
    dplyr::group_by(parameter) |>
    dplyr::summarise(end = max(datetime), .groups = "drop")
  short <- member_end |> dplyr::filter(end < max(member_end$end))
  if (nrow(short) > 0) {
    add("full cycle", if (fail_on_partial_cycle) "fail" else "warn", paste0(nrow(short), " of ", nrow(member_end), " member(s) end before ",
                                     format(max(member_end$end), "%Y-%m-%d %H:%M"), " (",
                                     .cfm_list(paste0(short$parameter, " at ", format(short$end, "%Y-%m-%d %H:%M"))),
                                     "); likely an incomplete download"))
  } else {
    add("full cycle", "pass", paste("all members end", format(max(member_end$end), "%Y-%m-%d %H:%M")))
  }

  # ---- historical members ------------------------------------------------------
  start_datetime <- lubridate::as_datetime(config$run_config$start_datetime, tz = "UTC")
  if (check_historical && !is.null(config$met$historical_met_model) &&
      !is.na(start_datetime) && start_datetime < forecast_start) {
    hist_location <- .cfm_dataset(config, lake_directory, config$met$historical_met_model,
                                  config$met$historical_met_use_s3, site_id, reference_date)
    hist_members <- tryCatch(
      arrow::open_dataset(hist_location$path) |> dplyr::distinct(parameter) |> dplyr::collect(),
      error = function(e) e
    )
    if (inherits(hist_members, "error")) {
      add("historical", "warn", paste0("could not read ", hist_location$label, " to compare members"))
    } else {
      no_history <- setdiff(members, hist_members$parameter)
      if (length(no_history) > 0) {
        add("historical", "fail", paste0("member(s) ", .cfm_list(no_history),
                                         " have no stage 3 (historical) met to join to"))
      } else {
        add("historical", "pass")
      }
    }
  }

  .cfm_finish(results, site_id, reference_date, stop_on_fail, verbose)
}

#' The stage 2 (future) and stage 3 (historical) met datasets FLARE will read
#' for this run, resolved the way FLAREr does (S3 or local, forecast lag for
#' horizons > 16 days, same credentials). Pass them to other models (e.g.
#' inflow forecasts) so they use exactly the met FLARE uses.
#'
#' Returns list(reference_date, future, past, label_future, label_past), where
#' future/past can be given straight to arrow::open_dataset(). (The labels are
#' named label_* so that $future / $past never partially match them.)
flare_met_datasets <- function(config, lake_directory) {
  site_id <- config$location$site_id
  horizon <- as.numeric(config$run_config$forecast_horizon)
  run_start <- lubridate::floor_date(
    lubridate::as_datetime(config$run_config$forecast_start_datetime, tz = "UTC"), "day")
  reference_date <- as.Date(.cfm_met_reference(config, run_start, horizon))

  future <- .cfm_dataset(config, lake_directory, config$met$future_met_model,
                         config$met$future_met_use_s3, site_id, reference_date)
  past <- .cfm_dataset(config, lake_directory, config$met$historical_met_model,
                       config$met$historical_met_use_s3, site_id, reference_date)
  list(reference_date = reference_date,
       future = future$path, past = past$path,
       label_future = future$label, label_past = past$label)
}

# ---- internals ---------------------------------------------------------------

# Start of the forecast cycle FLAREr reads for a run starting at run_start:
# with forecast_horizon > 16 (and no Open-Meteo) it uses the cycle from
# met$forecast_lag_days days earlier, as in FLAREr::run_flare()
.cfm_met_reference <- function(config, run_start, forecast_horizon) {
  lag <- config$met$forecast_lag_days
  if (forecast_horizon > 16 && !isTRUE(config$met$use_openmeteo) && !is.null(lag)) {
    run_start - lubridate::days(as.numeric(lag))
  } else {
    run_start
  }
}

# Mirror FLAREr::create_met_files() path construction
.cfm_dataset <- function(config, lake_directory, template, use_s3, site_id, reference_date) {
  rel <- glue::glue_data(list(site_id = site_id, reference_date = as.character(reference_date)), template)
  if (isTRUE(use_s3)) {
    bucket <- config$s3$drivers$bucket
    # same credentials FLAREr uses: anonymous, or the AWS_* env variables
    fs <- if (isTRUE(config$s3$drivers$anonymous)) {
      arrow::s3_bucket(bucket, endpoint_override = config$s3$drivers$endpoint, anonymous = TRUE)
    } else {
      arrow::s3_bucket(bucket, endpoint_override = config$s3$drivers$endpoint,
                       access_key = Sys.getenv("AWS_ACCESS_KEY_ID"),
                       secret_key = Sys.getenv("AWS_SECRET_ACCESS_KEY"))
    }
    list(path = fs$path(rel), label = paste0("s3://", bucket, "/", rel))
  } else {
    path <- file.path(lake_directory, config$met$local_met_directory, rel)
    list(path = path, label = path)
  }
}

.cfm_list <- function(x, n = 6) {
  if (length(x) > n) paste0(paste(utils::head(x, n), collapse = ", "), ", ... (", length(x), " total)")
  else paste(x, collapse = ", ")
}

.cfm_finish <- function(results, site_id, reference_date, stop_on_fail, verbose) {
  if (verbose) {
    symbol <- c(pass = "ok  ", warn = "WARN", fail = "FAIL")[results$status]
    lines <- paste0("  ", symbol, " ", formatC(results$check, width = -11), results$detail)
    message("Stage 2 met check: ", site_id, " ", reference_date, "\n", paste(lines, collapse = "\n"))
  }
  failed <- results[results$status == "fail", ]
  if (stop_on_fail && nrow(failed) > 0) {
    stop("Stage 2 met for ", site_id, " ", reference_date, " is not usable by FLARE:\n",
         paste0("  - ", failed$check, ": ", failed$detail, collapse = "\n"), call. = FALSE)
  }
  invisible(results)
}
