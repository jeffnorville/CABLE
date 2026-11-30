"""CDS ERA5-Land requests and hourly point forcing for the Qaryat pilot.

Raw inputs: reanalysis-era5-land (NOT the hourly timeseries dataset).
Accumulated variables reset at 01 UTC; 00 UTC closes the previous day.
Output CSVs are an intermediate handoff, not a configured CABLE input file.
"""
from __future__ import annotations

import calendar
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
import zipfile
import warnings

import numpy as np
import pandas as pd

DATASET = "reanalysis-era5-land"
GROUPS = {
    "weather": ["2m_temperature", "2m_dewpoint_temperature",
                "10m_u_component_of_wind", "10m_v_component_of_wind",
                "surface_pressure"],
    "fluxes": ["surface_solar_radiation_downwards",
               "surface_thermal_radiation_downwards", "total_precipitation", "snowfall"],
    "evaporation": ["total_evaporation", "potential_evaporation"],
}
ALIASES = {
    "t2m": ["t2m", "2t", "2m_temperature"],
    "d2m": ["d2m", "2d", "2m_dewpoint_temperature"],
    "u10": ["u10", "10u", "10m_u_component_of_wind"],
    "v10": ["v10", "10v", "10m_v_component_of_wind"],
    "sp": ["sp", "surface_pressure"],
    "ssrd": ["ssrd", "surface_solar_radiation_downwards"],
    "strd": ["strd", "surface_thermal_radiation_downwards"],
    "tp": ["tp", "total_precipitation"], "sf": ["sf", "snowfall"],
    "e": ["e", "total_evaporation"], "pev": ["pev", "potential_evaporation"],
}


def request_plan(start, end, area, *, include_evaporation=True):
    """Hourly interval [start, end), with a previous-day pad and closing endpoint.

    Dates are midnight UTC. Padding supports differencing at month/year edges.
    Requests are grouped by variable family and calendar month (valid days only).
    """
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    if start.tzinfo is not None or end.tzinfo is not None:
        raise ValueError("Use timezone-naive dates representing UTC.")
    if start != start.normalize() or end != end.normalize() or start >= end:
        raise ValueError("Provide midnight dates with start < end (end exclusive).")
    n, w, s, e = map(float, area)
    if not (-90 <= s < n <= 90 and -180 <= w < e <= 180):
        raise ValueError("CDS area must be [north, west, south, east].")
    dates = pd.date_range(start - pd.Timedelta(days=1), end, freq="D")
    jobs = []
    for month in dates.to_period("M").unique():
        days = dates[dates.to_period("M") == month]
        assert max(days.day) <= calendar.monthrange(month.year, month.month)[1]
        for group, variables in GROUPS.items():
            if group == "evaporation" and not include_evaporation:
                continue
            req = {"variable": variables, "year": [str(month.year)],
                   "month": [f"{month.month:02d}"],
                   "day": [f"{d:02d}" for d in days.day],
                   "time": [f"{h:02d}:00" for h in range(24)],
                   "area": [n, w, s, e], "data_format": "netcdf",
                   "download_format": "unarchived"}
            digest = hashlib.sha256(json.dumps(req, sort_keys=True).encode()).hexdigest()[:12]
            jobs.append({"dataset": DATASET, "group": group, "request": req,
                         "filename": f"era5land_{month}_{group}_{digest}.nc"})
    return jobs


def valid_container(path):
    """Reject error pages/partial files; accept NetCDF3, HDF5 or intact ZIP."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return False
    with path.open("rb") as stream:
        magic = stream.read(8)
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as archive:
            return (archive.testzip() is None
                    and any(x.endswith(".nc") for x in archive.namelist()))
    return magic.startswith(b"CDF") or magic == b"\x89HDF\r\n\x1a\n"


def retrieve_jobs(jobs, raw_dir, client):
    """Serial, resumable downloads; rename partials only after container checks."""
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for job in jobs:
        target = raw_dir / job["filename"]
        if valid_container(target):
            print("Cached:", target.name)
        else:
            partial = target.with_suffix(".part")
            print("Downloading:", target.name)
            client.retrieve(job["dataset"], job["request"], str(partial))
            if not valid_container(partial):
                raise ValueError(f"CDS response is not a complete NetCDF/ZIP: {partial}")
            partial.replace(target)
        sidecar = target.with_suffix(".request.json")
        sidecar.write_text(json.dumps({**job, "bytes": target.stat().st_size,
                                     "checked_utc": datetime.now(timezone.utc).isoformat()},
                                    indent=2), encoding="utf-8")
        paths.append(target)
    return paths


def netcdf_members(path):
    """Handle CDS returning a ZIP even when 'unarchived' was requested."""
    path = Path(path)
    if not zipfile.is_zipfile(path):
        return [path]
    folder = path.parent / (path.stem + "_members")
    folder.mkdir(exist_ok=True)
    paths = []
    with zipfile.ZipFile(path) as archive:
        for info in archive.infolist():
            if info.is_dir() or not info.filename.endswith(".nc"):
                continue
            # Flatten names; never extract an archive-supplied filesystem path.
            tag = hashlib.sha256(info.filename.encode()).hexdigest()[:8]
            target = folder / (tag + "_" + Path(info.filename).name)
            with archive.open(info) as source, target.open("wb") as dest:
                import shutil
                shutil.copyfileobj(source, dest)
            paths.append(target)
    if not paths:
        raise ValueError(f"ZIP contains no NetCDF: {path}")
    return paths


def read_point(paths, longitude, latitude):
    """Extract the nearest actual grid cell, retaining its coordinates and units.

    No AOI averaging, no fabricated per-pivot meteorological resolution.
    Loads only a point from each NetCDF, so no dask/open_mfdataset dependency.
    """
    import xarray as xr
    series, units, grid = {}, {}, None
    for container in paths:
        for path in netcdf_members(container):
            with xr.open_dataset(path) as ds:
                lat = next((x for x in ["latitude", "lat"] if x in ds.coords), None)
                lon = next((x for x in ["longitude", "lon"] if x in ds.coords), None)
                time = next((x for x in ["valid_time", "time"] if x in ds.coords), None)
                if None in (lat, lon, time):
                    raise ValueError(f"Unsupported coordinates in {path}; inspect this file.")
                lon_query = longitude % 360 if float(ds[lon].max()) > 180 else longitude
                if not (float(ds[lat].min()) <= latitude <= float(ds[lat].max())
                        and float(ds[lon].min()) <= lon_query <= float(ds[lon].max())):
                    raise ValueError(f"Site is outside downloaded grid in {path}.")
                point = ds.sel({lat: latitude, lon: lon_query}, method="nearest")
                this_grid = (float(point[lon]), float(point[lat]))
                if grid is not None and not np.allclose(grid, this_grid):
                    raise ValueError("Selected grid cell changes between files.")
                grid = this_grid
                for key, names in ALIASES.items():
                    name = next((n for n in names if n in point.data_vars), None)
                    if name is None:
                        continue
                    arr = point[name]
                    if "expver" in arr.dims:
                        versions = list(arr.expver.values)
                        arr0 = arr.sel(expver=1) if 1 in versions else arr.isel(expver=0)
                        for version in versions:
                            arr0 = arr0.combine_first(arr.sel(expver=version))
                        arr = arr0
                    # Drop scalar coordinates, but reject unhandled non-singleton dimensions.
                    arr = arr.squeeze(drop=True)
                    if arr.dims != (time,):
                        raise ValueError(f"Unexpected dimensions for {name}: {arr.dims}")
                    unit = arr.attrs.get("units", "")
                    if key in units and units[key] != unit:
                        raise ValueError(f"Units change for {key}: {units[key]} / {unit}")
                    units[key] = unit
                    series.setdefault(key, []).append(pd.Series(
                        arr.values, index=pd.DatetimeIndex(arr[time].values), name=key))
    if not series:
        raise ValueError("No recognized ERA5-Land variables found.")
    columns = {}
    for key, chunks in series.items():
        combined = pd.concat(chunks).sort_index()
        if combined.index.has_duplicates:
            # Identical padding overlaps are acceptable; conflicting values are not.
            for _, values in combined[combined.index.duplicated(False)].groupby(level=0):
                if not np.allclose(values, values.iloc[0], equal_nan=True):
                    raise ValueError(f"Conflicting duplicate timestamps for {key}")
            combined = combined[~combined.index.duplicated()]
        columns[key] = combined
    frame = pd.DataFrame(columns).sort_index()
    frame.index.name = "time_utc"
    return frame, {"requested_longitude": longitude, "requested_latitude": latitude,
                   "grid_longitude": grid[0], "grid_latitude": grid[1], "units": units}


def hourly_increments(series):
    """Deaccumulate standard ERA5-Land hourly CDS values, preserving negatives.

    Hour 01 is the first forecast step, not a difference from the previous day.
    Midnight is step 24 and is differenced against the preceding 23 UTC value.
    Missing preceding hours stay missing, never silently bridge a temporal gap.
    """
    if not isinstance(series.index, pd.DatetimeIndex):
        raise TypeError("DatetimeIndex required.")
    if series.index.has_duplicates or not series.index.is_monotonic_increasing:
        raise ValueError("Timestamps must be sorted and unique.")
    out = series.diff()
    gap = series.index.to_series().diff() != pd.Timedelta(hours=1)
    out.loc[gap] = np.nan
    first_step = series.index.hour == 1
    out.loc[first_step] = series.loc[first_step]
    return out


def clean_precipitation(tp_mm, sf_mm, tolerance_mm=1e-4):
    """Correct only tiny packing artefacts; retain an audit and reject larger errors.

    ECMWF documents negative differences from packing accumulated forecasts.
    0.0001 mm is a conservative absolute allowance, not a rainfall threshold.
    Positive trace precipitation is preserved; snowfall is bounded by total.
    """
    for name, values in [("total precipitation", tp_mm), ("snowfall", sf_mm)]:
        if (values < -tolerance_mm).any():
            stamp = values.idxmin()
            raise ValueError(f"Negative {name}: {values.loc[stamp]:.8g} mm at {stamp}; "
                             f"exceeds packing tolerance {tolerance_mm:g} mm. "
                             "Check accumulation convention and source data.")
    tp, sf = tp_mm.clip(lower=0), sf_mm.clip(lower=0)
    excess = sf - tp
    if (excess > tolerance_mm).any():
        stamp = excess.idxmax()
        raise ValueError(f"Snowfall exceeds total precipitation by {excess.loc[stamp]:.8g} "
                         f"mm at {stamp}; check source data.")
    sf = sf.where(sf <= tp, tp)
    audit = {"tolerance_mm": tolerance_mm,
             "negative_tp_hours": int((tp_mm < 0).sum()),
             "negative_sf_hours": int((sf_mm < 0).sum()),
             "snowfall_capped_hours": int((excess > 0).sum()),
             "tp_correction_mm": float((tp - tp_mm).sum()),
             "sf_correction_mm": float((sf - sf_mm).sum()),
             "raw_min_tp_mm": float(tp_mm.min()),
             "raw_min_sf_mm": float(sf_mm.min())}
    if any(audit[k] for k in ["negative_tp_hours", "negative_sf_hours", "snowfall_capped_hours"]):
        warnings.warn(f"Tiny precipitation packing artefacts corrected: {audit}",
                      RuntimeWarning, stacklevel=2)
    return tp, sf, audit


def prepare_hourly(frame, units, start, end):
    """Create interval-ending hourly forcing and contextual evaporation table."""
    required = set(ALIASES) - {"e", "pev"}
    if not required.issubset(frame.columns):
        raise ValueError(f"Missing weather/flux fields: {sorted(required - set(frame.columns))}")
    accepted = {"t2m": {"K"}, "d2m": {"K"}, "sp": {"Pa"},
                "u10": {"m s**-1", "m s-1", "m/s"},
                "v10": {"m s**-1", "m s-1", "m/s"},
                "ssrd": {"J m**-2", "J m-2", "J/m^2"},
                "strd": {"J m**-2", "J m-2", "J/m^2"},
                "tp": {"m", "m of water equivalent"},
                "sf": {"m", "m of water equivalent"},
                "e": {"m", "m of water equivalent"}, "pev": {"m", "m of water equivalent"}}
    for name in frame:
        if name in accepted and units.get(name) not in accepted[name]:
            raise ValueError(f"Unexpected {name} units {units.get(name)!r}; conversion stopped.")
    target = pd.date_range(pd.Timestamp(start) + pd.Timedelta(hours=1),
                           pd.Timestamp(end), freq="h")
    f = frame.reindex(target)
    if f[list(required)].isna().any().any():
        raise ValueError("Missing hourly weather/flux values inside requested period.")
    increments = {k: hourly_increments(frame[k]).reindex(target)
                  for k in ["tp", "sf", "ssrd", "strd", "e", "pev"] if k in frame}
    if any(s.isna().any() for s in increments.values()):
        raise ValueError("Incomplete accumulated fluxes: check padding / hourly gaps.")
    out = pd.DataFrame(index=target)
    out.index.name = "interval_end_utc"
    out["interval_start_utc"] = target - pd.Timedelta(hours=1)
    out["Tair_K"] = f.t2m
    out["dewpoint_K"] = f.d2m
    out["PSurf_Pa"] = f.sp
    out["Wind_10m_ms"] = np.hypot(f.u10, f.v10)
    out["u10_ms"], out["v10_ms"] = f.u10, f.v10
    # ECMWF water saturation vapour pressure formulation (dewpoint input).
    vapour = 611.21 * np.exp(17.502 * (f.d2m - 273.16) / (f.d2m - 32.19))
    out["vapour_pressure_Pa"] = vapour
    out["Qair_kgkg"] = 0.622 * vapour / (f.sp - (1 - 0.622) * vapour)
    for source, dest in [("ssrd", "SWdown_Wm2"), ("strd", "LWdown_Wm2")]:
        rate = increments[source] / 3600
        if (rate < -0.01).any():
            raise ValueError(f"Negative {dest}: check accumulation convention.")
        out[dest] = rate.clip(lower=0)
    tp_mm, sf_mm = increments["tp"] * 1000, increments["sf"] * 1000
    tp_mm, sf_mm, audit = clean_precipitation(tp_mm, sf_mm)
    out.attrs["precipitation_corrections"] = audit
    out["precip_mm_hour"] = tp_mm
    out["Snowf_mms"] = sf_mm / 3600
    out["Rainf_mms"] = (tp_mm - sf_mm) / 3600
    for source, dest in [("e", "ERA5Land_ET_mm_hour"), ("pev", "ERA5Land_PEV_mm_hour")]:
        if source in increments:
            # Upward evaporation becomes positive; condensation remains negative.
            out[dest] = -1000 * increments[source]
    if not np.isfinite(out.select_dtypes("number").values).all():
        raise ValueError("Nonfinite derived forcing values.")
    if not (out.Tair_K.between(180, 350).all() and out.PSurf_Pa.between(40000, 110000).all()
            and out.Qair_kgkg.between(0, 0.1).all() and (out.Wind_10m_ms <= 100).all()):
        raise ValueError("Forcing exceeds broad physical sanity ranges.")
    return out
