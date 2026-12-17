# dynamical_met: dynamical.org GEFS meteorology for FLARE

Downloads NOAA GEFS met from [dynamical.org](https://dynamical.org) and writes it
to the paths FLAREr reads, for any site. Everything is driven by the FLARE config.

## Use in a workflow

```r
source(file.path(lake_directory, "R", "dynamical_met", "dynamical_met.R"))

config <- FLAREr:::set_up_simulation(configure_run_file, lake_directory,
                                     config_set_name = config_set_name)
flare_dynamical_met(config, lake_directory)

FLAREr::run_flare(lake_directory = lake_directory,
                  configure_run_file = configure_run_file,
                  config_set_name = config_set_name)
```

`flare_dynamical_met()`:

* **forecast**: downloads the GEFS 35-day cycle for `forecast_start_datetime`
  to `met$future_met_model` unless it is already stored.
  `forecast_lookback_days = 7` also back-fills missing cycles from the past week.
* **historical**: makes sure `met$historical_met_model` covers `start_datetime`
  up to `forecast_start_datetime`, downloading only the days that are missing.

Whether each one goes to S3 or local disk follows `met$future_met_use_s3` /
`met$historical_met_use_s3`. S3 writes need `OSN_KEY` / `OSN_SECRET` (or pass
`s3_access_key` / `s3_secret_key`).

## Config needed per site

```yaml
location:
  site_id: YARR
  latitude: -37.687278
  longitude: 145.914415
s3:
  drivers:
    endpoint: amnh1.osn.mghpcc.org
    bucket: bio230121-bucket01/flare
met:
  future_met_model: 'drivers-mwc/met/gefs-v12-dyn/stage2/reference_datetime={reference_date}/site_id={site_id}'
  historical_met_model: 'drivers-mwc/met/gefs-v12-dyn/stage3/site_id={site_id}'
  future_met_use_s3: TRUE
  historical_met_use_s3: TRUE
  local_met_directory: 'drivers/met'
  use_openmeteo: FALSE
```

## Without FLARE

```r
fc   <- get_dynamical_forecast("YARR", -37.69, 145.91, "2026-12-16")
hist <- get_dynamical_historical("YARR", -37.69, 145.91, "2026-12-01", "2026-12-15")
```

Both return hourly long-format data frames (`site_id, family, parameter,
datetime, variable, prediction`) in FLARE units: K, RH as a 0–1 fraction, Pa,
m s-1, W m-2, kg m-2 s-1.

## Python

The download runs `get_met.py` in a virtual environment (`<project>/.venv-met` by
default). It is created on first use and reinstalled when `requirements.txt`
changes. It needs Python >= 3.12; 3.13 is preferred.

* `dynamical_met_setup(quiet = FALSE)`: show full pip output if install fails
* `dynamical_met_setup(force = TRUE)`: rebuild the environment
* `options(dynamical_met.venv = "~/.venv-met")`: share one environment across repos
* `Sys.setenv(DYNAMICAL_MET_PYTHON = "/path/to/python3.13")`: choose the interpreter
