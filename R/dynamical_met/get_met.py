################################################################################
# Download NOAA GEFS meteorology from dynamical.org and format it for FLARE.
#
# Normally called by dynamical_met.R (as a subprocess, so no reticulate), but
# it also works standalone:
#
#   python get_met.py forecast   --site YARR --lat=-37.69 --lon=145.91 \
#       --reference-date 2026-12-17 --out-file forecast.parquet
#   python get_met.py historical --site YARR --lat=-37.69 --lon=145.91 \
#       --start-date 2026-12-10 --end-date 2026-12-16 --out-file hist.parquet
#
# forecast:   https://dynamical.org/catalog/noaa-gefs-forecast-35-day/
#             (one 31-member, ~35-day forecast cycle initialised at 00 UTC)
# historical: https://dynamical.org/catalog/noaa-gefs-analysis/
#             (deterministic 3-hourly analysis, replicated across members)
#
# Output: one long-format parquet file with columns
#   site_id, family, parameter, datetime, variable, prediction
# at hourly resolution, in the units FLAREr expects:
#   air_temperature K, relative_humidity 0-1, air_pressure Pa, winds m s-1,
#   radiation W m-2, precipitation_flux kg m-2 s-1
#
# Exit codes: 0 = written, 3 = requested data not (yet) on dynamical.org,
# anything else = error.
################################################################################
import argparse
import os
import sys

import certifi
import dynamical_catalog
import numpy as np
import pandas as pd

EXIT_NOT_AVAILABLE = 3

# dynamical.org variable -> FLARE variable
VAR_RENAME = {
    "temperature_2m": "air_temperature",
    "relative_humidity_2m": "relative_humidity",
    "pressure_surface": "air_pressure",
    "wind_u_10m": "eastward_wind",
    "wind_v_10m": "northward_wind",
    "downward_long_wave_radiation_flux_surface": "surface_downwelling_longwave_flux_in_air",
    "downward_short_wave_radiation_flux_surface": "surface_downwelling_shortwave_flux_in_air",
    "precipitation_surface": "precipitation_flux",
}
VARS = list(VAR_RENAME)

STATE_VARS = ["air_pressure", "relative_humidity", "air_temperature", "eastward_wind", "northward_wind"]
FLUX_VARS = [
    "precipitation_flux",
    "surface_downwelling_longwave_flux_in_air",
    "surface_downwelling_shortwave_flux_in_air",
]
FINAL_COLS = ["site_id", "family", "parameter", "datetime", "variable", "prediction"]


################################################################################
# solar geometry (same as R/to_hourly.R)
################################################################################
def equation_of_time(doy):
    f = np.pi / 180 * (279.5 + 0.9856 * doy)
    return (
        -104.7 * np.sin(f)
        + 596.2 * np.sin(2 * f)
        + 4.3 * np.sin(4 * f)
        - 429.3 * np.cos(f)
        - 2 * np.cos(2 * f)
        + 19.3 * np.cos(3 * f)
    ) / 3600


def cos_solar_zenith_angle(doy, lat, lon, dt, hr):
    et = equation_of_time(doy)
    merid = np.floor(lon / 15) * 15
    if merid < 0:
        merid += 15
    lc = (lon - merid) * -4 / 60
    tz = merid / 360 * 24
    midbin = 0.5 * dt / 86400 * 24
    t0 = 12 + lc - et - tz - midbin
    h = np.pi / 12 * (hr - t0)
    dec = -23.45 * np.pi / 180 * np.cos(2 * np.pi * (doy + 10) / 365)
    cosz = np.sin(lat * np.pi / 180) * np.sin(dec) + np.cos(lat * np.pi / 180) * np.cos(dec) * np.cos(h)
    return np.where(cosz < 0, 0, cosz)


def downscale_solar_geom(doy, lon, lat):
    doy = np.asarray(doy, dtype=float)
    dt = np.median(np.diff(doy)) * 86400
    hr = (doy - np.floor(doy)) * 24
    return 1366 * cos_solar_zenith_angle(doy, lat, lon, dt, hr)


################################################################################
# formatting helpers
################################################################################
def to_long(df, site):
    """Wide dynamical.org frame (datetime, parameter, VARS...) -> FLARE long format."""
    long_df = df.melt(id_vars=["datetime", "parameter"], value_vars=VARS, var_name="variable", value_name="prediction")
    long_df["variable"] = long_df["variable"].replace(VAR_RENAME)
    long_df["datetime"] = pd.to_datetime(long_df["datetime"], utc=True)
    long_df["parameter"] = long_df["parameter"].astype("float64")
    # GEFS values are float32; upcast so downstream maths doesn't overflow
    long_df["prediction"] = long_df["prediction"].astype("float64")
    long_df["site_id"] = site
    long_df["family"] = "ensemble"
    return long_df[FINAL_COLS]


def to_flare_units(df):
    """dynamical.org gives temperature in degC and relative humidity in %;
    FLAREr expects K and a 0-1 fraction (it multiplies RH by 100 itself)."""
    df = df.copy()
    is_temp = df["variable"] == "air_temperature"
    df.loc[is_temp, "prediction"] = df.loc[is_temp, "prediction"] + 273.15
    is_rh = df["variable"] == "relative_humidity"
    df.loc[is_rh, "prediction"] = df.loc[is_rh, "prediction"] / 100
    # precipitation_surface is already a rate (kg m-2 s-1), so no conversion
    return df


def get_hourly(base, lon, lat):
    """Interpolate states linearly to hourly, back-fill fluxes, and downscale
    shortwave with solar geometry (port of get_hourly() in R/to_hourly.R)."""
    parameters = base["parameter"].unique()
    variables = base["variable"].unique()
    sites = base["site_id"].unique()
    datetime_range = pd.date_range(base["datetime"].min(), base["datetime"].max(), freq="1h")

    parameter_maxtime = (
        base.groupby(["site_id", "family", "parameter"])["datetime"]
        .max()
        .reset_index()
        .rename(columns={"datetime": "max_time"})
    )

    full_time = pd.MultiIndex.from_product(
        [sites, parameters, datetime_range, variables],
        names=["site_id", "parameter", "datetime", "variable"],
    ).to_frame(index=False)
    full_time = full_time.merge(parameter_maxtime, on=["site_id", "parameter"], how="left")
    full_time = full_time[full_time["datetime"] <= full_time["max_time"]]
    full_time = full_time.drop(columns=["max_time"]).drop_duplicates()

    join_keys = ["site_id", "parameter", "datetime", "family", "variable"]

    states = full_time.merge(base, on=join_keys, how="left")
    states = states[states["variable"].isin(STATE_VARS)].sort_values(["site_id", "parameter", "datetime"])
    states["prediction"] = states.groupby(["site_id", "parameter", "variable"])["prediction"].transform(
        lambda s: s.interpolate(method="linear", limit_direction="both")
    )

    fluxes = full_time.merge(base, on=join_keys, how="left")
    fluxes = fluxes[fluxes["variable"].isin(FLUX_VARS)].sort_values(["site_id", "family", "parameter", "datetime"])
    fluxes["prediction"] = fluxes.groupby(["site_id", "family", "parameter", "variable"])["prediction"].transform(
        lambda s: s.bfill()
    )

    fluxes["date"] = fluxes["datetime"].dt.date
    fluxes["doy"] = fluxes["datetime"].dt.day_of_year + fluxes["datetime"].dt.hour / 24
    fluxes["rpot"] = downscale_solar_geom(fluxes["doy"].to_numpy(), lon, lat)
    group_cols = ["site_id", "family", "parameter", "date", "variable"]
    fluxes["avg_sw"] = fluxes.groupby(group_cols)["prediction"].transform("mean")
    fluxes["avg_rpot"] = fluxes.groupby(group_cols)["rpot"].transform("mean")
    sw = (fluxes["variable"] == "surface_downwelling_shortwave_flux_in_air") & (fluxes["avg_rpot"] > 0.0)
    fluxes.loc[sw, "prediction"] = fluxes.loc[sw, "rpot"] * (fluxes.loc[sw, "avg_sw"] / fluxes.loc[sw, "avg_rpot"])

    hourly = pd.concat([states[FINAL_COLS], fluxes[FINAL_COLS]], ignore_index=True)
    return hourly.sort_values(["site_id", "family", "variable", "datetime"]).reset_index(drop=True)


def repair_fluxes(df, lon, lat):
    """Fill flux gaps in the analysis data: precip -> 0, shortwave -> half of
    clear-sky potential, longwave -> grey-body emission at air temperature,
    then carry values forward/back (port of .normalize_stage3_met())."""
    missing = df["variable"].isin(FLUX_VARS) & df["prediction"].isna()
    if not missing.any():
        return df
    print(f"Repairing {int(missing.sum())} missing flux value(s)", flush=True)

    air = df.loc[df["variable"] == "air_temperature", ["parameter", "datetime", "prediction"]]
    df = df.merge(air.rename(columns={"prediction": "air_k"}), on=["parameter", "datetime"], how="left")

    doy = (df["datetime"].dt.day_of_year + df["datetime"].dt.hour / 24).to_numpy(dtype=float)
    hr = df["datetime"].dt.hour.to_numpy(dtype=float)
    solar_lon = lon + 360 if lon < 0 else lon
    rpot = 1366 * cos_solar_zenith_angle(doy, lat, solar_lon, 3600, hr)

    na = df["prediction"].isna()
    var = df["variable"]
    df.loc[na & (var == "precipitation_flux"), "prediction"] = 0.0
    sw = na & (var == "surface_downwelling_shortwave_flux_in_air")
    df.loc[sw, "prediction"] = rpot[sw.to_numpy()] * 0.5
    lw = na & (var == "surface_downwelling_longwave_flux_in_air")
    df.loc[lw, "prediction"] = 0.97 * 5.67e-8 * df.loc[lw, "air_k"] ** 4

    df = df.drop(columns=["air_k"]).sort_values(["site_id", "family", "parameter", "variable", "datetime"])
    df["prediction"] = df.groupby(["site_id", "family", "parameter", "variable"])["prediction"].transform(
        lambda s: s.ffill().bfill()
    )
    return df.reset_index(drop=True)


################################################################################
# forecast: one full forecast cycle for a reference date
################################################################################
def get_forecast(site, lat, lon, reference_date):
    print(f"Opening NOAA GEFS 35-day forecast on dynamical.org ({reference_date})", flush=True)
    ds = dynamical_catalog.open("noaa-gefs-forecast-35-day", chunks="auto")

    init = pd.Timestamp(reference_date)
    # select init_time exactly: method="nearest" would silently substitute an
    # older cycle when today's has not been published yet
    if init not in pd.DatetimeIndex(ds["init_time"].values):
        print(f"No forecast initialised at {init} on dynamical.org yet", flush=True)
        sys.exit(EXIT_NOT_AVAILABLE)

    point = ds[VARS].sel(latitude=lat, longitude=lon, method="nearest").sel(init_time=init)
    df = point.to_dataframe().reset_index()
    df["datetime"] = df["valid_time"]
    df["parameter"] = df["ensemble_member"]

    long_df = to_long(df, site).dropna(subset=["datetime"])
    if long_df["prediction"].notna().sum() == 0:
        print(f"Forecast initialised at {init} has no data yet", flush=True)
        sys.exit(EXIT_NOT_AVAILABLE)

    return get_hourly(to_flare_units(long_df), lon, lat)


################################################################################
# historical: analysis series from start_date to end_date (inclusive)
################################################################################
def get_historical(site, lat, lon, start_date, end_date, n_members=31):
    start = pd.to_datetime(start_date).date()
    end = pd.to_datetime(end_date).date()
    print(f"Opening NOAA GEFS analysis on dynamical.org ({start} to {end})", flush=True)
    ds = dynamical_catalog.open("noaa-gefs-analysis", chunks=None)

    # fetch one extra day so the next 00:00 sample anchors interpolation of
    # hours 22-23 on `end`; trimmed back after interpolation
    fetch_end = end + pd.Timedelta(days=1)
    point = ds[VARS].sel(latitude=lat, longitude=lon, method="nearest")
    point = point.sel(time=slice(str(start), str(fetch_end)))
    if point.sizes["time"] == 0:
        print(f"No analysis data between {start} and {end} on dynamical.org yet", flush=True)
        sys.exit(EXIT_NOT_AVAILABLE)

    df = point.to_dataframe().reset_index()
    df["datetime"] = df["time"]
    df["parameter"] = 0
    long_df = to_long(df, site).drop(columns=["parameter"])

    # FLAREr joins historical met to the forecast by ensemble member, so give
    # every member the same deterministic series
    members = pd.DataFrame({"parameter": np.arange(n_members, dtype="float64")})
    long_df = long_df.merge(members, how="cross")[FINAL_COLS]

    hourly = get_hourly(to_flare_units(long_df), lon, lat)
    hourly = hourly[(hourly["datetime"].dt.date >= start) & (hourly["datetime"].dt.date <= end)]
    return repair_fluxes(hourly, lon, lat)


def main():
    parser = argparse.ArgumentParser(description="Download NOAA GEFS met for FLARE from dynamical.org")
    sub = parser.add_subparsers(dest="mode", required=True)
    for name in ("forecast", "historical"):
        p = sub.add_parser(name)
        p.add_argument("--site", required=True)
        p.add_argument("--lat", required=True, type=float, help="use --lat=-37.7 for negative values")
        p.add_argument("--lon", required=True, type=float, help="degrees east, -180 to 180")
        p.add_argument("--out-file", required=True)
        if name == "forecast":
            p.add_argument("--reference-date", required=True)
        else:
            p.add_argument("--start-date", required=True)
            p.add_argument("--end-date", required=True)
            p.add_argument("--n-members", type=int, default=31)
    args = parser.parse_args()

    os.environ["SSL_CERT_FILE"] = certifi.where()

    if args.mode == "forecast":
        out = get_forecast(args.site, args.lat, args.lon, args.reference_date)
    else:
        out = get_historical(args.site, args.lat, args.lon, args.start_date, args.end_date, args.n_members)

    out.to_parquet(args.out_file, index=False)
    print(f"Wrote {len(out)} rows to {args.out_file}", flush=True)


if __name__ == "__main__":
    main()
