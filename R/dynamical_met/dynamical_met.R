################################################################################
# dynamical_met.R: NOAA GEFS meteorology from dynamical.org for FLARE
#
# Self-contained: copy this folder (dynamical_met.R, get_met.py,
# requirements.txt) into any FLARE repo and source this file.
#
# In a forecast workflow, one call does everything:
#
#   source("R/dynamical_met/dynamical_met.R")
#   config <- FLAREr:::set_up_simulation(configure_run_file, lake_directory,
#                                        config_set_name = config_set_name)
#   flare_dynamical_met(config, lake_directory)
#   FLAREr::run_flare(...)
#
# Everything comes from the FLARE config, so each site/workflow just needs:
#   location: site_id, latitude, longitude
#   run_config: start_datetime, forecast_start_datetime, forecast_horizon
#   met: future_met_model, historical_met_model   (path templates using
#        {site_id} and {reference_date}), future_met_use_s3,
#        historical_met_use_s3, local_met_directory
#   s3: drivers: bucket, endpoint             (only if writing to S3)
#
# Lower-level helpers return data frames without writing anything:
#   get_dynamical_forecast(site_id, latitude, longitude, reference_date)
#   get_dynamical_historical(site_id, latitude, longitude, start_date, end_date)
#
# Python: the dynamical.org download runs in get_met.py inside a dedicated
# virtual environment (default <project root>/.venv-met), created on first
# use. Options:
#   options(dynamical_met.venv = "/path/to/venv")  # share one venv across repos
#   Sys.setenv(DYNAMICAL_MET_PYTHON = "/usr/bin/python3.13")  # interpreter
#   dynamical_met_setup(quiet = FALSE)  # show full pip output when debugging
################################################################################

# folder holding this file + get_met.py, found while the file is being sourced
.dm_home <- local({
  home <- getOption("dynamical_met.dir")
  if (is.null(home)) {
    for (i in rev(seq_len(sys.nframe()))) {
      ofile <- sys.frame(i)$ofile
      if (!is.null(ofile)) {
        home <- dirname(ofile)
        break
      }
    }
  }
  if (is.null(home)) home <- file.path(getwd(), "R", "dynamical_met")
  normalizePath(home, winslash = "/", mustWork = FALSE)
})

.dm_exit_not_available <- 3L

# ---- Python environment ------------------------------------------------------

.dm_venv_dir <- function() {
  venv <- getOption("dynamical_met.venv")
  if (!is.null(venv)) return(venv)
  root <- tryCatch(here::here(), error = function(e) getwd())
  file.path(root, ".venv-met")
}

.dm_venv_python <- function(venv) {
  if (.Platform$OS.type == "windows") file.path(venv, "Scripts", "python.exe")
  else file.path(venv, "bin", "python3")
}

.dm_find_python <- function() {
  candidates <- c(Sys.getenv("DYNAMICAL_MET_PYTHON"),
                  Sys.which("python3.13"),
                  path.expand("~/.local/bin/python3.13"),  # not on RStudio's PATH
                  Sys.which("python3.12"),
                  Sys.which("python3"),
                  Sys.which("python"))
  candidates <- unname(candidates[nzchar(candidates) & file.exists(candidates)])
  if (length(candidates) == 0) {
    stop("No Python 3 interpreter found. Install Python 3.13 (>= 3.12 is required) ",
         "or point DYNAMICAL_MET_PYTHON at one.")
  }
  candidates[1]
}

#' Create (or update) the Python virtual environment used by get_met.py.
#' Called automatically; run it with quiet = FALSE to see pip errors, or with
#' force = TRUE to rebuild the environment from scratch.
dynamical_met_setup <- function(force = FALSE, quiet = TRUE) {
  venv <- .dm_venv_dir()
  python <- .dm_venv_python(venv)
  requirements <- file.path(.dm_home, "requirements.txt")
  if (!file.exists(requirements)) stop("Missing ", requirements)

  if (force) unlink(venv, recursive = TRUE)

  if (!file.exists(python)) {
    system_python <- .dm_find_python()
    message("Creating Python environment for dynamical.org downloads at ", venv,
            " (using ", system_python, ")")
    if (system2(system_python, c("-m", "venv", shQuote(venv))) != 0) {
      stop("Could not create the Python virtual environment at ", venv)
    }
  }

  # reinstall whenever requirements.txt changes
  marker <- file.path(venv, "dynamical_met_requirements.md5")
  wanted <- unname(tools::md5sum(requirements))
  installed <- if (file.exists(marker)) readLines(marker, warn = FALSE)[1] else ""

  if (!identical(installed, wanted)) {
    message("Installing Python packages for dynamical.org downloads...")
    q <- if (quiet) "--quiet" else character(0)
    system2(python, c("-m", "pip", "install", q, "--upgrade", "pip"))
    if (system2(python, c("-m", "pip", "install", q, "-r", shQuote(requirements))) != 0) {
      stop("pip install failed. Run dynamical_met_setup(quiet = FALSE) to see the full output.")
    }
    writeLines(wanted, marker)
  }

  invisible(python)
}

# run get_met.py; returns the parsed parquet, or NULL if dynamical.org does
# not have the requested data yet
.dm_run_get_met <- function(args) {
  python <- dynamical_met_setup()
  out_file <- tempfile(fileext = ".parquet")
  on.exit(unlink(out_file), add = TRUE)

  status <- system2(python, c(shQuote(file.path(.dm_home, "get_met.py")),
                              args, "--out-file", shQuote(out_file)))
  if (identical(as.integer(status), .dm_exit_not_available)) return(NULL)
  if (status != 0) stop("get_met.py failed (exit status ", status, "); see the output above.")

  df <- arrow::read_parquet(out_file)
  df$datetime <- lubridate::as_datetime(df$datetime, tz = "UTC")
  df
}

.dm_coord_args <- function(site_id, latitude, longitude) {
  # "--lat=-37.7" form so argparse doesn't read negative numbers as flags
  c("--site", shQuote(site_id),
    paste0("--lat=", format(as.numeric(latitude), digits = 10)),
    paste0("--lon=", format(as.numeric(longitude), digits = 10)))
}

# ---- download helpers (no writing) -------------------------------------------

#' One GEFS forecast cycle (31 members, ~35 days, hourly) initialised at 00 UTC
#' on reference_date, in FLARE long format. Returns NULL if that cycle is not
#' on dynamical.org yet.
get_dynamical_forecast <- function(site_id, latitude, longitude, reference_date) {
  .dm_run_get_met(c("forecast",
                    .dm_coord_args(site_id, latitude, longitude),
                    "--reference-date", as.character(as.Date(reference_date))))
}

#' Hourly GEFS analysis from start_date 00:00 to end_date 23:00 UTC, copied to
#' n_members ensemble members, in FLARE long format. Returns NULL if none of
#' that window is on dynamical.org yet.
get_dynamical_historical <- function(site_id, latitude, longitude,
                                     start_date, end_date, n_members = 31) {
  .dm_run_get_met(c("historical",
                    .dm_coord_args(site_id, latitude, longitude),
                    "--start-date", as.character(as.Date(start_date)),
                    "--end-date", as.character(as.Date(end_date)),
                    "--n-members", n_members))
}

# ---- where FLAREr reads met from ---------------------------------------------

# Mirrors FLAREr::create_met_files(): S3 key is <s3$drivers$bucket>/<template>,
# local path is <lake_directory>/<met$local_met_directory>/<template>.
.dm_store <- function(config, lake_directory, use_s3, access_key, secret_key) {
  if (isTRUE(use_s3)) {
    if (!nzchar(access_key) || !nzchar(secret_key)) {
      stop("Writing met to S3 needs credentials: pass s3_access_key / s3_secret_key ",
           "(defaults: OSN_KEY / OSN_SECRET environment variables), ",
           "or set met$future_met_use_s3 / historical_met_use_s3 to FALSE to write locally.")
    }
    fs <- arrow::s3_bucket(config$s3$drivers$bucket,
                           endpoint_override = config$s3$drivers$endpoint,
                           access_key = access_key,
                           secret_key = secret_key)
    root <- paste0("s3://", config$s3$drivers$bucket)
  } else {
    root <- file.path(lake_directory, config$met$local_met_directory)
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    fs <- arrow::SubTreeFileSystem$create(normalizePath(root, winslash = "/"))
  }

  list(
    exists = function(path) fs$GetFileInfo(path)[[1]]$type == arrow::FileType$File,
    read = function(path) {
      df <- arrow::read_parquet(fs$path(path))
      df$datetime <- lubridate::as_datetime(df$datetime, tz = "UTC")
      df
    },
    write = function(df, path) {
      if (!isTRUE(use_s3)) fs$CreateDir(dirname(path), recursive = TRUE)
      df <- dplyr::select(df, family, parameter, datetime, variable, prediction)
      arrow::write_parquet(df, fs$path(path))
    },
    label = function(path) file.path(root, path)
  )
}

.dm_met_path <- function(template, site_id, reference_date = NA) {
  dir <- glue::glue_data(list(site_id = site_id,
                              reference_date = as.character(reference_date)),
                         template)
  file.path(dir, "part-0.parquet")
}

# values outside these ranges mean the data isn't in FLARE units (e.g. degC
# instead of K, or RH in percent instead of 0-1)
.dm_bad_units <- function(variable, prediction) {
  (variable == "air_temperature" & prediction < 150) |
    (variable == "relative_humidity" & prediction > 1.5)
}

# Lag (days) between a run's forecast_start_datetime and the forecast cycle
# FLAREr reads: met$forecast_lag_days when forecast_horizon > 16 and
# Open-Meteo isn't used, otherwise 0 (as in FLAREr::run_flare())
.dm_met_lag_days <- function(config, horizon) {
  lag <- config$met$forecast_lag_days
  if (horizon > 16 && !isTRUE(config$met$use_openmeteo) && !is.null(lag)) as.numeric(lag) else 0
}

# NULL if a forecast covers every member up to needed_to in FLARE units,
# otherwise a short description of the problem
.dm_forecast_problem <- function(met, needed_to, n_members) {
  members <- unique(met$parameter)
  if (length(members) < n_members) {
    return(paste0("has ", length(members), " of ", n_members, " members"))
  }
  ok <- met$variable == "air_temperature" & !is.na(met$prediction)
  member_end <- tapply(as.numeric(met$datetime[ok]), met$parameter[ok], max)
  if (length(member_end) < length(members) || min(member_end) < as.numeric(needed_to)) {
    return(paste0("does not cover every member to ", format(needed_to)))
  }
  if (any(.dm_bad_units(met$variable, met$prediction), na.rm = TRUE)) {
    return("is not in FLARE units (temperature K, RH 0-1)")
  }
  NULL
}

# dates with all 24 hours present and non-missing (checked on one variable/member)
# and every value in FLARE units, so days from older pipelines get replaced
.dm_complete_dates <- function(df) {
  if (is.null(df) || nrow(df) == 0) return(as.Date(character(0)))
  df$date <- as.Date(df$datetime, tz = "UTC")
  bad_dates <- unique(df$date[.dm_bad_units(df$variable, df$prediction) %in% TRUE])
  counts <- df |>
    dplyr::filter(variable == "air_temperature",
                  parameter == min(parameter),
                  !is.na(prediction)) |>
    dplyr::distinct(datetime, date) |>
    dplyr::count(date)
  setdiff(counts$date[counts$n == 24], bad_dates) |> as.Date(origin = "1970-01-01")
}

# ---- main entry point --------------------------------------------------------

#' Make sure the met files FLARE needs for this run exist, downloading them
#' from dynamical.org if not:
#'
#'   forecast   = the GEFS forecast cycle FLAREr reads for this run, written to
#'                met$future_met_model (plus any of the previous
#'                forecast_lookback_days days that are missing). That is the
#'                cycle for forecast_start_datetime, or for horizons > 16 days
#'                the one met$forecast_lag_days earlier; it must cover
#'                forecast_start_datetime + forecast_horizon.
#'   historical = GEFS analysis from start_datetime up to that cycle's start,
#'                merged into met$historical_met_model (only days not
#'                already stored are downloaded)
#'
#' Files go to S3 or local disk following met$future_met_use_s3 and
#' met$historical_met_use_s3. Returns (invisibly) a list of the files written.
flare_dynamical_met <- function(config,
                                lake_directory,
                                forecast = TRUE,
                                historical = TRUE,
                                forecast_lookback_days = 0,
                                overwrite = FALSE,
                                latitude = config$location$latitude,
                                longitude = config$location$longitude,
                                n_members = 31,
                                s3_access_key = Sys.getenv("OSN_KEY"),
                                s3_secret_key = Sys.getenv("OSN_SECRET")) {
  site_id <- config$location$site_id
  run_date <- as.Date(lubridate::as_datetime(config$run_config$forecast_start_datetime))
  start_date <- as.Date(lubridate::as_datetime(config$run_config$start_datetime))
  horizon <- as.numeric(config$run_config$forecast_horizon)
  # the forecast cycle FLAREr reads, and how far past its start it must reach
  lag <- .dm_met_lag_days(config, horizon)
  reference_date <- run_date - lag
  needed_to <- function(d) lubridate::as_datetime(d) + lubridate::days(lag + horizon)
  written <- list(forecast = character(0), historical = character(0))

  # ---- forecast ----
  if (forecast && horizon > 0) {
    store <- .dm_store(config, lake_directory, config$met$future_met_use_s3,
                       s3_access_key, s3_secret_key)
    dates <- seq(reference_date - forecast_lookback_days, reference_date, by = "1 day")

    for (i in seq_along(dates)) {
      d <- dates[i]
      path <- .dm_met_path(config$met$future_met_model, site_id, d)
      if (!overwrite && store$exists(path)) {
        # a stored file is only kept if it is complete and in FLARE units
        # (files from older pipelines can be partial or have RH in percent)
        problem <- tryCatch(.dm_forecast_problem(store$read(path), needed_to(d), n_members),
                            error = function(e) paste("could not be read:", conditionMessage(e)))
        if (is.null(problem)) {
          message("Forecast ", d, ": already at ", store$label(path))
          next
        }
        message("Forecast ", d, ": stored file ", problem, "; re-downloading")
      }

      message("Forecast ", d, ": downloading from dynamical.org")
      met <- tryCatch(get_dynamical_forecast(site_id, latitude, longitude, d),
                      error = function(e) {
                        message("  failed: ", conditionMessage(e))
                        NULL
                      })
      if (is.null(met)) {
        message("  not available; skipping")
        next
      }

      # don't store a cycle that is incomplete (e.g. still being ingested)
      problem <- .dm_forecast_problem(met, needed_to(d), n_members)
      if (!is.null(problem)) {
        message("  download ", problem, "; not storing it")
        next
      }

      store$write(met, path)
      written$forecast <- c(written$forecast, store$label(path))
      message("  wrote ", store$label(path))
    }

    ref_path <- .dm_met_path(config$met$future_met_model, site_id, reference_date)
    ref_problem <- if (store$exists(ref_path)) {
      tryCatch(.dm_forecast_problem(store$read(ref_path), needed_to(reference_date), n_members),
               error = function(e) "could not be read")
    } else {
      "does not exist"
    }
    if (!is.null(ref_problem)) {
      warning("dynamical.org forecast for ", reference_date, " ", ref_problem,
              "; FLARE will not be able to run this forecast yet.", call. = FALSE)
    }
  }

  # ---- historical ----
  # FLARE needs hourly met from start_datetime up to the forecast cycle's start
  hist_end <- reference_date - 1
  if (historical && start_date <= hist_end) {
    store <- .dm_store(config, lake_directory, config$met$historical_met_use_s3,
                       s3_access_key, s3_secret_key)
    path <- .dm_met_path(config$met$historical_met_model, site_id, reference_date)
    window <- seq(start_date, hist_end, by = "1 day")

    # existence is checked explicitly so a failed read stops here instead of
    # being mistaken for "no file" and overwriting the stored history
    existing <- if (store$exists(path)) store$read(path) else NULL
    missing <- if (overwrite) window else window[!window %in% .dm_complete_dates(existing)]

    if (length(missing) == 0) {
      message("Historical ", start_date, " to ", hist_end, ": already at ", store$label(path))
    } else {
      message("Historical: downloading ", min(missing), " to ", max(missing), " from dynamical.org")
      new <- get_dynamical_historical(site_id, latitude, longitude,
                                      min(missing), max(missing), n_members)
      if (is.null(new)) {
        warning("No dynamical.org analysis available for ", min(missing), " to ", max(missing),
                call. = FALSE)
      } else {
        # new rows first so distinct() keeps the fresh values where they overlap
        combined <- dplyr::bind_rows(dplyr::select(new, -dplyr::any_of("site_id")), existing) |>
          dplyr::distinct(family, parameter, datetime, variable, .keep_all = TRUE) |>
          dplyr::arrange(datetime, family, parameter, variable)

        if (!is.null(existing) && nrow(combined) < nrow(existing)) {
          stop("Merged historical met is smaller than the stored file; not writing.")
        }

        store$write(combined, path)
        written$historical <- store$label(path)
        message("  wrote ", store$label(path), " (", min(combined$datetime), " to ",
                max(combined$datetime), ")")

        still_missing <- window[!window %in% .dm_complete_dates(combined)]
        if (length(still_missing) > 0) {
          warning("Historical met still incomplete for: ",
                  paste(still_missing, collapse = ", "), call. = FALSE)
        }
      }
    }
  }

  invisible(written)
}
