"""
Download ERA5-Land hourly data via Copernicus CDS (`cdsapi`) for 2019-2023
(plus 2024-01-01 00:00 for final day accumulations), aggregate to daily,
map onto Teesta elevation bands (ClimZones.map) with elevation lapse adjustment,
and export the 8 EcH2O-iso .bin forcing files + isohyet.map.
"""

from __future__ import annotations

import calendar
import zipfile
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from scipy.interpolate import RegularGridInterpolator

from config_teesta_prep import TeestaConfig
from utils import read_domain_grid, write_ech2o_bin, write_pcraster_map


def check_cds_credentials() -> None:
    cdsapirc = Path.home() / ".cdsapirc"
    if not cdsapirc.exists():
        raise FileNotFoundError(
            f"Copernicus CDS credentials not found at {cdsapirc}.\n"
            "Create ~/.cdsapirc with your free CDS account key:\n"
            "  url: https://cds.climate.copernicus.eu/api\n"
            "  key: <YOUR-API-KEY>"
        )


def open_cds_netcdf(path: Path):
    """Open downloaded CDS NetCDF (or extract if CDS wrapped multiple files in a zip)."""
    import xarray as xr

    if zipfile.is_zipfile(path):
        extract_dir = path.with_suffix("")
        extract_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(path, "r") as zf:
            zf.extractall(extract_dir)
        nc_files = sorted(extract_dir.glob("*.nc"))
        if not nc_files:
            raise RuntimeError(f"Zip archive {path} contained no .nc files")
        datasets = [xr.open_dataset(f) for f in nc_files]
        ds = xr.merge(datasets)
    else:
        ds = xr.open_dataset(path)

    if "valid_time" in ds.dims or "valid_time" in ds.coords:
        ds = ds.rename({"valid_time": "time"})
    if "latitude" in ds.coords:
        ds = ds.rename({"latitude": "lat"})
    if "longitude" in ds.coords:
        ds = ds.rename({"longitude": "lon"})
    # Ensure latitude is ascending for RegularGridInterpolator
    if ds["lat"].values[0] > ds["lat"].values[-1]:
        ds = ds.sortby("lat")
    return ds


def download_era5land_month(client, year: int, month: int, bbox_wgs84: Tuple[float, float, float, float], out_path: Path) -> Path:
    """Download one month of hourly ERA5-Land data over Teesta bbox."""
    if out_path.exists() and out_path.stat().st_size > 0:
        print(f"[cache] Using {out_path}")
        return out_path

    west, south, east, north = bbox_wgs84
    area = [north + 0.2, west - 0.2, south - 0.2, east + 0.2]  # [N, W, S, E]
    ndays = calendar.monthrange(year, month)[1]
    days = [f"{d:02d}" for d in range(1, ndays + 1)]
    hours = [f"{h:02d}:00" for h in range(24)]

    request = {
        "variable": [
            "2m_temperature",
            "2m_dewpoint_temperature",
            "10m_u_component_of_wind",
            "10m_v_component_of_wind",
            "total_precipitation",
            "surface_solar_radiation_downwards",
            "surface_thermal_radiation_downwards",
        ],
        "year": [f"{year:04d}"],
        "month": [f"{month:02d}"],
        "day": days,
        "time": hours,
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": area,
    }
    tmp = out_path.with_suffix(".nc.part")
    print(f"[cds] Retrieving ERA5-Land {year:04d}-{month:02d} ...")
    client.retrieve("reanalysis-era5-land", request, str(tmp))
    tmp.replace(out_path)
    return out_path


def download_era5land_boundary_step(client, date_str: str, bbox_wgs84: Tuple[float, float, float, float], out_path: Path) -> Path:
    """Download 00:00 UTC on the day after end_date so final day's 24h accumulations are complete."""
    if out_path.exists() and out_path.stat().st_size > 0:
        return out_path
    dt = pd.Timestamp(date_str)
    west, south, east, north = bbox_wgs84
    request = {
        "variable": [
            "total_precipitation",
            "surface_solar_radiation_downwards",
            "surface_thermal_radiation_downwards",
        ],
        "year": [f"{dt.year:04d}"],
        "month": [f"{dt.month:02d}"],
        "day": [f"{dt.day:02d}"],
        "time": ["00:00"],
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": [north + 0.2, west - 0.2, south - 0.2, east + 0.2],
    }
    tmp = out_path.with_suffix(".nc.part")
    print(f"[cds] Retrieving ERA5-Land boundary 00:00 UTC for {dt.strftime('%Y-%m-%d')} ...")
    client.retrieve("reanalysis-era5-land", request, str(tmp))
    tmp.replace(out_path)
    return out_path


def magnus_rh(t_c: np.ndarray, td_c: np.ndarray) -> np.ndarray:
    """Relative humidity (kPa kPa-1, [0, 1]) from air temperature and dewpoint (degC)."""
    es = np.exp((17.625 * t_c) / (243.04 + t_c))
    ea = np.exp((17.625 * td_c) / (243.04 + td_c))
    return np.clip(ea / np.maximum(es, 1e-6), 0.05, 1.0)


def compute_zone_weights(
    dem_map: Path, climzones_map: Path, era_lats: np.ndarray, era_lons: np.ndarray
) -> Tuple[List[int], Dict[int, np.ndarray], Dict[int, np.ndarray], np.ndarray]:
    """
    For each climate zone ID in ClimZones.map, compute pixel (lat, lon) coordinates
    and zone-mean elevation to sample ERA5-Land fields cleanly.
    """
    dem, valid, transform, crs = read_domain_grid(dem_map)
    with rasterio.open(climzones_map) as cz_src:
        zones = cz_src.read(1)

    zone_ids = sorted(int(z) for z in np.unique(zones[valid]) if z > 0)
    to_wgs = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)

    zone_coords: Dict[int, np.ndarray] = {}
    zone_elev: Dict[int, float] = {}
    for zid in zone_ids:
        rs, cs = np.where(valid & (zones == zid))
        xs, ys = rasterio.transform.xy(transform, rs, cs)
        lons, lats = to_wgs.transform(xs, ys)
        # Clip to ERA5-Land domain bounds to avoid edge NaNs during interpolation
        lats = np.clip(np.asarray(lats), era_lats.min(), era_lats.max())
        lons = np.clip(np.asarray(lons), era_lons.min(), era_lons.max())
        zone_coords[zid] = np.column_stack([lats, lons])
        zone_elev[zid] = float(np.mean(dem[rs, cs]))

    # Estimate effective ERA5-Land grid elevation by averaging DEM onto ERA5 cell boxes
    era_dem = np.full((len(era_lats), len(era_lons)), np.nan, dtype=np.float64)
    rs_all, cs_all = np.where(valid)
    xs_all, ys_all = rasterio.transform.xy(transform, rs_all, cs_all)
    lons_all, lats_all = to_wgs.transform(xs_all, ys_all)
    dlat = abs(era_lats[1] - era_lats[0]) if len(era_lats) > 1 else 0.1
    dlon = abs(era_lons[1] - era_lons[0]) if len(era_lons) > 1 else 0.1
    for i, la in enumerate(era_lats):
        for j, lo in enumerate(era_lons):
            hit = (np.abs(np.asarray(lats_all) - la) <= 0.6 * dlat) & (np.abs(np.asarray(lons_all) - lo) <= 0.6 * dlon)
            if np.any(hit):
                era_dem[i, j] = float(np.mean(dem[rs_all[hit], cs_all[hit]]))
    # Fill ERA5 cells outside basin mask with mean valid DEM elevation
    era_dem = np.where(np.isfinite(era_dem), era_dem, float(np.mean(dem[valid])))

    return zone_ids, zone_coords, zone_elev, era_dem


def sample_grid_by_zone(
    grid_3d: np.ndarray, lats: np.ndarray, lons: np.ndarray, zone_ids: List[int], zone_coords: Dict[int, np.ndarray]
) -> np.ndarray:
    """Bilinearly interpolate a (T, lat, lon) array onto each zone's pixels and average."""
    nt = grid_3d.shape[0]
    out = np.empty((nt, len(zone_ids)), dtype=np.float32)
    for t in range(nt):
        interp = RegularGridInterpolator((lats, lons), grid_3d[t], method="linear", bounds_error=False, fill_value=None)
        for z_idx, zid in enumerate(zone_ids):
            out[t, z_idx] = float(np.mean(interp(zone_coords[zid])))
    return out


def run(cfg: TeestaConfig) -> None:
    import cdsapi
    import xarray as xr

    cfg.ensure_dirs()
    dem_map = cfg.spatial_dir / "DEM.map"
    climzones_map = cfg.climate_dir / "ClimZones.map"
    if not dem_map.exists() or not climzones_map.exists():
        raise FileNotFoundError("Missing DEM.map or ClimZones.map; run 01_download_dem_and_delineate.py first.")

    check_cds_credentials()
    client = cdsapi.Client()

    era_dir = cfg.raw_dir / "era5land"
    era_dir.mkdir(parents=True, exist_ok=True)

    start_dt = pd.Timestamp(cfg.start_date)
    end_dt = pd.Timestamp(cfg.end_date)
    months = pd.period_range(start_dt, end_dt, freq="M")

    nc_files: List[Path] = []
    for p in months:
        nc_files.append(
            download_era5land_month(
                client, p.year, p.month, cfg.bbox_wgs84, era_dir / f"era5land_{p.year:04d}_{p.month:02d}.nc"
            )
        )

    next_day = (end_dt + pd.Timedelta(days=1)).strftime("%Y-%m-%d")
    boundary_nc = download_era5land_boundary_step(
        client, next_day, cfg.bbox_wgs84, era_dir / f"era5land_boundary_{next_day}.nc"
    )

    # Load and concatenate
    ds_list = [open_cds_netcdf(p) for p in nc_files]
    ds_b = open_cds_netcdf(boundary_nc)
    ds = xr.concat(ds_list + [ds_b], dim="time").sortby("time")
    # Deduplicate overlapping timestamps if any
    _, uniq_idx = np.unique(ds["time"].values, return_index=True)
    ds = ds.isel(time=np.sort(uniq_idx))

    era_lats = ds["lat"].values
    era_lons = ds["lon"].values
    zone_ids, zone_coords, zone_elev, era_dem = compute_zone_weights(dem_map, climzones_map, era_lats, era_lons)

    # Interpolate effective ERA5 elevation to each zone for temperature lapse adjustment
    elev_interp = RegularGridInterpolator((era_lats, era_lons), era_dem, method="linear", bounds_error=False, fill_value=None)
    delta_elev = np.array(
        [zone_elev[zid] - float(np.mean(elev_interp(zone_coords[zid]))) for zid in zone_ids], dtype=np.float32
    )

    # Slice exact simulation days
    days_index = pd.date_range(start_dt, end_dt, freq="D")
    n_days = len(days_index)

    # Instantaneous variables: daily aggregates over 00:00..23:00 UTC of each day
    ds_inst = ds[["t2m", "d2m", "u10", "v10"]].sel(time=slice(start_dt, end_dt + pd.Timedelta(hours=23)))
    t2m_c = ds_inst["t2m"] - 273.15
    d2m_c = ds_inst["d2m"] - 273.15
    wspd_h = np.hypot(ds_inst["u10"], ds_inst["v10"])
    rh_h = xr.apply_ufunc(magnus_rh, t2m_c, d2m_c)

    tavg_d = t2m_c.resample(time="1D").mean().sel(time=days_index).values
    tmax_d = t2m_c.resample(time="1D").max().sel(time=days_index).values
    tmin_d = t2m_c.resample(time="1D").min().sel(time=days_index).values
    rh_d = rh_h.resample(time="1D").mean().sel(time=days_index).values
    wspd_d = wspd_h.resample(time="1D").mean().sel(time=days_index).values

    # Accumulated variables in ERA5-Land: value at (day D + 1 day) 00:00 UTC is total for day D
    target_acc_times = days_index + pd.Timedelta(days=1)
    ds_acc = ds[["tp", "ssrd", "strd"]].sel(time=target_acc_times)
    precip_rate = np.maximum(ds_acc["tp"].values, 0.0) / 86400.0
    sdown_wm2 = np.maximum(ds_acc["ssrd"].values, 0.0) / 86400.0
    ldown_wm2 = np.maximum(ds_acc["strd"].values, 50.0 * 86400.0) / 86400.0

    # Sample all variables onto climate elevation zones
    print(f"[process] Aggregating {n_days} days across {len(zone_ids)} elevation climate zones...")
    z_tavg = sample_grid_by_zone(tavg_d, era_lats, era_lons, zone_ids, zone_coords) + cfg.temp_lapse_c_per_m * delta_elev[None, :]
    z_tmax = sample_grid_by_zone(tmax_d, era_lats, era_lons, zone_ids, zone_coords) + cfg.temp_lapse_c_per_m * delta_elev[None, :]
    z_tmin = sample_grid_by_zone(tmin_d, era_lats, era_lons, zone_ids, zone_coords) + cfg.temp_lapse_c_per_m * delta_elev[None, :]
    z_tmin = np.minimum(z_tmin, z_tavg)
    z_tmax = np.maximum(z_tmax, z_tavg)

    z_rh = np.clip(sample_grid_by_zone(rh_d, era_lats, era_lons, zone_ids, zone_coords), 0.05, 1.0)
    z_wspd = np.maximum(sample_grid_by_zone(wspd_d, era_lats, era_lons, zone_ids, zone_coords), 0.1)
    z_precip = np.maximum(sample_grid_by_zone(precip_rate, era_lats, era_lons, zone_ids, zone_coords), 0.0)
    z_sdown = np.maximum(sample_grid_by_zone(sdown_wm2, era_lats, era_lons, zone_ids, zone_coords), 0.0)
    z_ldown = np.maximum(sample_grid_by_zone(ldown_wm2, era_lats, era_lons, zone_ids, zone_coords), 50.0)

    # Write 8 EcH2O-iso .bin files + isohyet.map
    write_ech2o_bin(cfg.climate_dir / "Precip.bin", f"ERA5-Land daily precip (m/s) {cfg.start_date}..{cfg.end_date}", zone_ids, z_precip)
    write_ech2o_bin(cfg.climate_dir / "Tavg.bin", f"ERA5-Land daily Tavg (degC) {cfg.start_date}..{cfg.end_date}", zone_ids, z_tavg)
    write_ech2o_bin(cfg.climate_dir / "Tmax.bin", f"ERA5-Land daily Tmax (degC) {cfg.start_date}..{cfg.end_date}", zone_ids, z_tmax)
    write_ech2o_bin(cfg.climate_dir / "Tmin.bin", f"ERA5-Land daily Tmin (degC) {cfg.start_date}..{cfg.end_date}", zone_ids, z_tmin)
    write_ech2o_bin(cfg.climate_dir / "RH.bin", f"ERA5-Land daily RH (kPa/kPa) {cfg.start_date}..{cfg.end_date}", zone_ids, z_rh)
    write_ech2o_bin(cfg.climate_dir / "windspeed.bin", f"ERA5-Land daily wind (m/s) {cfg.start_date}..{cfg.end_date}", zone_ids, z_wspd)
    write_ech2o_bin(cfg.climate_dir / "Sdown.bin", f"ERA5-Land daily SW down (W/m2) {cfg.start_date}..{cfg.end_date}", zone_ids, z_sdown)
    write_ech2o_bin(cfg.climate_dir / "Ldown.bin", f"ERA5-Land daily LW down (W/m2) {cfg.start_date}..{cfg.end_date}", zone_ids, z_ldown)

    dem, valid, transform, crs = read_domain_grid(dem_map)
    write_pcraster_map(np.ones_like(dem, dtype=np.float32), cfg.climate_dir / "isohyet.map", transform, crs, "VS_SCALAR", valid)

    print(f"[done] Wrote 8 ERA5-Land climate .bin files and isohyet.map to {cfg.climate_dir}")


if __name__ == "__main__":
    run(TeestaConfig())
