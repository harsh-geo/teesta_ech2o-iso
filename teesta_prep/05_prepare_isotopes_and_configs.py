"""
Prepare precipitation isotope forcings (d2H_precip.bin, d18O_precip.bin),
initial tracer maps (2H, 18O, Age, fMelt, fGWlat, fGWseep),
validation datasets, and EcH2O-iso configuration files (config.ini, configTrck.ini).

Supported isotope data sources:
  - 'sikkim'    : Uses Sikkim_database.xlsx (495 Sikkim samples across Rainfall, Snow,
                  Glacier, Stream, River, Groundwater, Lake) to derive Sikkim's LMWL,
                  altitude lapse rates, seasonal forcing, compartment-specific initial
                  isotope maps, and georeferenced validation CSVs (auto-selected when
                  Sikkim_database.xlsx exists). Optionally combine with --blend-zenodo
                  for 2019-2023 inter-annual variability.
  - 'zenodo'    : Adachi & Yamanaka (Zenodo 18309766) Monthly_194709_202403.nc
  - 'oipc'      : OIPC v3.2 GlobalPrecip.zip
  - 'field'     : User time-series CSV (date, d2H, d18O, optional zone_id / elevation_m)
  - 'synthetic' : Zero-download Eastern Himalayan seasonal + altitude GMWL baseline
"""

from __future__ import annotations

import argparse
import json
import re
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer

from config_teesta_prep import TeestaConfig
from utils import download_file, read_domain_grid, read_xlsx_sheet, write_ech2o_bin, write_pcraster_map

ZENODO_MONTHLY_URL = "https://zenodo.org/api/records/18309766/files/Monthly_194709_202403.nc/content"
OIPC_GLOBAL_ZIP_URL = "https://www.waterisotopes.org/media/ArcGrids/GlobalPrecip.zip"


def load_elevation_bands(cfg: TeestaConfig) -> pd.DataFrame:
    bands_csv = cfg.climate_dir / "elev_bands.csv"
    if not bands_csv.exists():
        raise FileNotFoundError(f"Missing {bands_csv}; run 01_download_dem_and_delineate.py first.")
    return pd.read_csv(bands_csv).sort_values("zone_id").reset_index(drop=True)


def zone_centroids_wgs84(cfg: TeestaConfig, zone_ids: List[int]) -> Dict[int, Tuple[float, float]]:
    """Compute representative (lat, lon) centroid for each ClimZones band."""
    dem, valid, transform, crs = read_domain_grid(cfg.spatial_dir / "DEM.map")
    with rasterio.open(cfg.climate_dir / "ClimZones.map") as src:
        zones = src.read(1)
    to_wgs = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    centroids: Dict[int, Tuple[float, float]] = {}
    for zid in zone_ids:
        rs, cs = np.where(valid & (zones == zid))
        xs, ys = rasterio.transform.xy(transform, rs, cs)
        lons, lats = to_wgs.transform(xs, ys)
        centroids[zid] = (float(np.mean(lats)), float(np.mean(lons)))
    return centroids


def load_sikkim_dataframe(xlsx_path: Path) -> pd.DataFrame:
    """Load and standardize Sikkim_database.xlsx using stdlib XLSX reader."""
    raw = read_xlsx_sheet(xlsx_path, sheet_index=0)
    col_map = {}
    for c in raw.columns:
        cl = str(c).strip().lower()
        if "lat" in cl:
            col_map[c] = "lat"
        elif "lon" in cl:
            col_map[c] = "lon"
        elif "elev" in cl:
            col_map[c] = "elevation_m"
        elif "18o" in cl:
            col_map[c] = "d18O"
        elif "2h" in cl:
            col_map[c] = "d2H"
        elif "excess" in cl:
            col_map[c] = "d_excess"
        elif "season" in cl:
            col_map[c] = "season"
        elif "class" in cl:
            col_map[c] = "water_class"
        elif "survey" in cl:
            col_map[c] = "survey"
        elif cl == "id":
            col_map[c] = "sample_id"
    df = raw.rename(columns=col_map).copy()
    for col in ("lat", "lon", "elevation_m", "d18O", "d2H", "d_excess"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    df["water_class"] = df["water_class"].astype(str).str.strip()
    df["season"] = df["season"].astype(str).str.strip()
    return df.dropna(subset=["lat", "lon", "elevation_m", "d18O", "d2H"]).reset_index(drop=True)


def fit_sikkim_isotope_model(df: pd.DataFrame) -> Dict[str, Any]:
    """
    Fit empirical LMWL, meteoric altitude lapse, seasonal anomalies,
    and compartment-specific elevation regressions from Sikkim_database.xlsx.
    """
    met = df[df["water_class"].isin(["Rainfall", "Snow"])]
    lmwl_slope, lmwl_intercept = np.polyfit(met["d18O"], met["d2H"], 1)
    lapse_o, _ = np.polyfit(met["elevation_m"], met["d18O"], 1)
    lapse_h, _ = np.polyfit(met["elevation_m"], met["d2H"], 1)

    # Stream+River (n~427) gives a dense, elevation-controlled seasonal signal + baseflow anchor
    sr = df[df["water_class"].isin(["Stream", "River"])].copy()
    seasons = ["Winter", "Spring", "Monsoon", "Post_monsoon"]
    for ssn in seasons:
        sr[ssn] = (sr["season"] == ssn).astype(float)
    X_sr = sr[["elevation_m"] + seasons].values
    beta_sr_o, *_ = np.linalg.lstsq(X_sr, sr["d18O"].values, rcond=None)
    beta_sr_h, *_ = np.linalg.lstsq(X_sr, sr["d2H"].values, rcond=None)
    sr_elev_slope_o = float(beta_sr_o[0])
    sr_elev_slope_h = float(beta_sr_h[0])
    sr_season_at_2000_o = {s: float(b + 2000.0 * sr_elev_slope_o) for s, b in zip(seasons, beta_sr_o[1:])}
    sr_season_at_2000_h = {s: float(b + 2000.0 * sr_elev_slope_h) for s, b in zip(seasons, beta_sr_h[1:])}

    # Groundwater (n~15) anchors the amount-weighted annual meteoric recharge value
    gw = df[df["water_class"] == "Groundwater"]
    gw_slope_o, gw_int_o = np.polyfit(gw["elevation_m"], gw["d18O"], 1)
    gw_slope_h, gw_int_h = np.polyfit(gw["elevation_m"], gw["d2H"], 1)

    # Surface water (Stream + River + Lake) and Cryosphere (Snow + Glacier) compartment fits
    surf = df[df["water_class"].isin(["Stream", "River", "Lake"])]
    surf_slope_o, surf_int_o = np.polyfit(surf["elevation_m"], surf["d18O"], 1)
    surf_slope_h, surf_int_h = np.polyfit(surf["elevation_m"], surf["d2H"], 1)

    cryo = df[df["water_class"].isin(["Snow", "Glacier"])]
    cryo_slope_o, cryo_int_o = np.polyfit(cryo["elevation_m"], cryo["d18O"], 1)
    cryo_slope_h, cryo_int_h = np.polyfit(cryo["elevation_m"], cryo["d2H"], 1)

    return {
        "counts_by_class": df["water_class"].value_counts().to_dict(),
        "counts_by_season": df["season"].value_counts().to_dict(),
        "lmwl_slope": float(lmwl_slope),
        "lmwl_intercept": float(lmwl_intercept),
        "meteoric_lapse_d18O_per_m": float(lapse_o),
        "meteoric_lapse_d2H_per_m": float(lapse_h),
        "gw_fit_d18O": (float(gw_slope_o), float(gw_int_o)),
        "gw_fit_d2H": (float(gw_slope_h), float(gw_int_h)),
        "surface_fit_d18O": (float(surf_slope_o), float(surf_int_o)),
        "surface_fit_d2H": (float(surf_slope_h), float(surf_int_h)),
        "cryo_fit_d18O": (float(cryo_slope_o), float(cryo_int_o)),
        "cryo_fit_d2H": (float(cryo_slope_h), float(cryo_int_h)),
        "stream_season_at_2000m_d18O": sr_season_at_2000_o,
        "stream_season_at_2000m_d2H": sr_season_at_2000_h,
    }


def export_sikkim_validation(cfg: TeestaConfig, df: pd.DataFrame, model_stats: Dict[str, Any]) -> None:
    """Georeference Sikkim_database.xlsx observations onto the Teesta model grid and save CSVs."""
    cfg.validation_dir.mkdir(parents=True, exist_ok=True)
    out = df.copy()

    dem_map = cfg.spatial_dir / "DEM.map"
    cz_map = cfg.climate_dir / "ClimZones.map"
    if dem_map.exists():
        dem, valid, transform, crs = read_domain_grid(dem_map)
        to_utm = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
        xs, ys = to_utm.transform(out["lon"].values, out["lat"].values)
        cols_f, rows_f = ~transform * (np.asarray(xs), np.asarray(ys))
        rows_i = np.rint(rows_f).astype(int)
        cols_i = np.rint(cols_f).astype(int)
        in_bounds = (rows_i >= 0) & (rows_i < dem.shape[0]) & (cols_i >= 0) & (cols_i < dem.shape[1])
        in_basin = np.zeros(len(out), dtype=bool)
        dem_elev = np.full(len(out), np.nan)
        clim_zone = np.full(len(out), -1, dtype=int)
        zones = None
        if cz_map.exists():
            with rasterio.open(cz_map) as cz_src:
                zones = cz_src.read(1)
        for idx in np.where(in_bounds)[0]:
            r, c = rows_i[idx], cols_i[idx]
            if valid[r, c]:
                in_basin[idx] = True
                dem_elev[idx] = float(dem[r, c])
                if zones is not None:
                    clim_zone[idx] = int(zones[r, c])
        out["row"] = np.where(in_bounds, rows_i, -1)
        out["col"] = np.where(in_bounds, cols_i, -1)
        out["in_basin"] = in_basin
        out["dem_elev_m"] = dem_elev
        out["clim_zone_id"] = clim_zone

    out.to_csv(cfg.validation_dir / "sikkim_all_observations.csv", index=False)
    out[out["water_class"].isin(["Stream", "River"])].to_csv(cfg.validation_dir / "stream_river_obs.csv", index=False)
    out[out["water_class"].isin(["Groundwater", "Hot Spring"])].to_csv(cfg.validation_dir / "groundwater_obs.csv", index=False)
    out[out["water_class"].isin(["Snow", "Glacier"])].to_csv(cfg.validation_dir / "snow_glacier_obs.csv", index=False)
    out[out["water_class"] == "Lake"].to_csv(cfg.validation_dir / "lake_obs.csv", index=False)
    out[out["water_class"] == "Rainfall"].to_csv(cfg.validation_dir / "rainfall_obs.csv", index=False)

    summary = dict(model_stats)
    if "in_basin" in out.columns:
        summary["in_basin_count"] = int(out["in_basin"].sum())
        summary["total_count"] = int(len(out))
    (cfg.validation_dir / "sikkim_isotope_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(f"[validation] Saved categorized Sikkim isotope CSVs and summary to {cfg.validation_dir}")


def sikkim_database_isotopes(
    days: pd.DatetimeIndex,
    bands: pd.DataFrame,
    cfg: TeestaConfig,
    blend_zenodo: bool = False,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, Any]]:
    """
    Generate daily zone-wise precipitation d2H and d18O calibrated to Sikkim_database.xlsx.
      - Anchors annual mean at 2000 m to Sikkim Groundwater (-9.09 permille d18O at 2028 m),
        since groundwater integrates amount-weighted annual precipitation recharge.
      - Applies Sikkim's empirical meteoric altitude lapse (Rainfall+Snow: -2.17 permille/km d18O)
        and Sikkim's empirical LMWL (d2H = 8.22*d18O + 20.71).
      - Uses either Zenodo 2019-2023 monthly anomalies (when blend_zenodo=True) or the smooth
        Sikkim seasonal cycle (Spring peak vs ISM Monsoon/Post-monsoon trough).
    """
    if not cfg.sikkim_xlsx.exists():
        raise FileNotFoundError(f"Sikkim database not found at {cfg.sikkim_xlsx}")

    df = load_sikkim_dataframe(cfg.sikkim_xlsx)
    stats = fit_sikkim_isotope_model(df)
    export_sikkim_validation(cfg, df, stats)

    elevs = bands["elev_mean_m"].values.astype(np.float64)
    gw_s, gw_i = stats["gw_fit_d18O"]
    ref_elev = 2000.0
    annual_d18o_2000 = gw_s * ref_elev + gw_i

    # Empirical seasonal amplitude inferred from Sikkim Stream+River & Rainfall+Snow:
    # Spring pre-monsoon enriched (~+3.4 permille over annual), ISM Monsoon/Post-monsoon depleted (~-2.4 permille)
    sr_s = stats["stream_season_at_2000m_d18O"]
    stream_amp = max(2.2, 0.5 * (sr_s["Spring"] - min(sr_s["Monsoon"], sr_s["Post_monsoon"])))
    # Precipitation seasonal amplitude is damped ~1.5x in catchment stream water -> scale by 1.8x
    precip_amp = float(np.clip(1.8 * stream_amp, 3.0, 5.5))

    if blend_zenodo:
        _, zen_o = zenodo_monthly_isotopes(days, bands, cfg)
        # Keep Zenodo's 2019-2023 temporal variation, centered on its precipitation-weighted mean
        # (if Precip.bin exists) so groundwater/recharge matches Sikkim's empirical Groundwater curve.
        zen_t = zen_o.mean(axis=1).astype(np.float64)
        precip_bin = cfg.climate_dir / "Precip.bin"
        if precip_bin.exists():
            import struct
            with open(precip_bin, "rb") as pf:
                pf.read(256)
                nts_p = struct.unpack("<i", pf.read(4))[0]
                pf.read(4 * nts_p)
                nz_p = struct.unpack("<i", pf.read(4))[0]
                pf.read(4 * nz_p)
                p_arr = np.frombuffer(pf.read(nts_p * nz_p * 4), dtype="<f4").reshape(nts_p, nz_p)
            if nts_p == len(zen_t):
                w = np.maximum(p_arr.mean(axis=1).astype(np.float64), 0.0)
                zen_ref = float(np.average(zen_t, weights=w)) if w.sum() > 0 else float(zen_t.mean())
            else:
                zen_ref = float(zen_t.mean())
        else:
            zen_ref = float(zen_t.mean())
        base_d18o_t = annual_d18o_2000 + (zen_t - zen_ref)
    else:
        doy = days.dayofyear.values.astype(np.float64)
        # Pre-monsoon peak ~ DOY 110 (mid-April), ISM peak depletion ~ DOY 240 (late Aug)
        base_d18o_t = annual_d18o_2000 + precip_amp * np.cos(2.0 * np.pi * (doy - 110.0) / 365.25)

    lapse_o = stats["meteoric_lapse_d18O_per_m"]
    d18o_2d = base_d18o_t[:, None] + lapse_o * (elevs[None, :] - ref_elev)
    d2h_2d = stats["lmwl_slope"] * d18o_2d + stats["lmwl_intercept"]

    print(
        f"[sikkim] LMWL: d2H = {stats['lmwl_slope']:.2f}*d18O + {stats['lmwl_intercept']:.2f} | "
        f"Meteoric lapse: {lapse_o*1000:.2f} permille/km d18O | "
        f"2000m range d18O: {d18o_2d[:, np.argmin(np.abs(elevs-2000))].min():.2f} to "
        f"{d18o_2d[:, np.argmin(np.abs(elevs-2000))].max():.2f} permille"
    )
    return d2h_2d.astype(np.float32), d18o_2d.astype(np.float32), stats


def synthetic_himalayan_isotopes(
    days: pd.DatetimeIndex, bands: pd.DataFrame, cfg: TeestaConfig
) -> Tuple[np.ndarray, np.ndarray]:
    """Zero-download Eastern Himalayan seasonal + altitude GMWL baseline."""
    doy = days.dayofyear.values.astype(np.float64)
    seasonal_d18O = -6.5 + 3.8 * np.cos(2.0 * np.pi * (doy - 105.0) / 365.25)
    elevs = bands["elev_mean_m"].values.astype(np.float64)
    d18o_2d = seasonal_d18O[:, None] + cfg.d18O_lapse_permil_per_m * (elevs[None, :] - 1000.0)
    d2h_2d = 8.0 * d18o_2d + 10.0
    return d2h_2d.astype(np.float32), d18o_2d.astype(np.float32)


def zenodo_monthly_isotopes(
    days: pd.DatetimeIndex, bands: pd.DataFrame, cfg: TeestaConfig
) -> Tuple[np.ndarray, np.ndarray]:
    """Download Adachi & Yamanaka (Zenodo 18309766) Monthly NetCDF and extract 2019-2023 isotopes."""
    import xarray as xr

    iso_dir = cfg.raw_dir / "isotopes"
    nc_path = download_file(ZENODO_MONTHLY_URL, iso_dir / "Monthly_194709_202403.nc")
    # Open with decode_times=False because file uses CF-nonstandard 'months since 1947-09-01'
    ds = xr.open_dataset(nc_path, decode_times=False)

    time_name = next((c for c in ds.dims if "time" in c.lower()), None)
    if time_name is None:
        time_name = next((c for c in ds.coords if "time" in c.lower()), None)
    if time_name is None:
        raise RuntimeError(f"Could not detect time dimension in {nc_path}: dims={list(ds.dims)}")

    # Decode 'months since YYYY-MM-DD' manually if numeric
    t_var = ds[time_name]
    if not np.issubdtype(t_var.dtype, np.datetime64):
        units = str(t_var.attrs.get("units", ""))
        m = re.match(r"months?\s+since\s+(\d{4}-\d{2}-\d{2})", units.strip(), flags=re.IGNORECASE)
        if m:
            ref_dt = pd.Timestamp(m.group(1))
            decoded_times = pd.DatetimeIndex([ref_dt + pd.DateOffset(months=int(round(v))) for v in t_var.values])
            ds = ds.assign_coords({time_name: decoded_times})
        else:
            ds = xr.decode_cf(ds)

    # Promote latitude / longitude data variables to coordinates if stored as (y,), (x,)
    if "latitude" in ds.variables and "lat" not in ds.coords:
        lat_v = ds["latitude"]
        if lat_v.ndim == 1:
            ds = ds.assign_coords(lat=(lat_v.dims[0], lat_v.values)).swap_dims({lat_v.dims[0]: "lat"})
    if "longitude" in ds.variables and "lon" not in ds.coords:
        lon_v = ds["longitude"]
        if lon_v.ndim == 1:
            ds = ds.assign_coords(lon=(lon_v.dims[0], lon_v.values)).swap_dims({lon_v.dims[0]: "lon"})

    lat_name = next((c for c in ds.coords if "lat" in c.lower()), None)
    lon_name = next((c for c in ds.coords if "lon" in c.lower()), None)
    if not (lat_name and lon_name):
        raise RuntimeError(f"Could not detect lat/lon coords in {nc_path}: coords={list(ds.coords)}, vars={list(ds.variables)}")

    ds = ds.sortby(lat_name).sortby(lon_name)

    d18o_var = next((v for v in ds.data_vars if "18o" in v.lower() and "vap" not in v.lower()), None)
    d2h_var = next((v for v in ds.data_vars if ("2h" in v.lower() or "dh" in v.lower()) and "vap" not in v.lower()), None)
    if not (d18o_var and d2h_var):
        raise RuntimeError(f"Could not detect precipitation d18O/d2H vars in {nc_path}: {list(ds.data_vars)}")

    west, south, east, north = cfg.bbox_wgs84
    lon_slice = slice(west % 360.0 - 1.5, east % 360.0 + 1.5) if float(ds[lon_name].max()) > 180.0 else slice(west - 1.5, east + 1.5)
    lat_slice = slice(south - 1.5, north + 1.5)

    sub = ds[[d18o_var, d2h_var]].sel(
        {
            lat_name: lat_slice,
            lon_name: lon_slice,
            time_name: slice(pd.Timestamp(cfg.start_date) - pd.Timedelta(days=35), pd.Timestamp(cfg.end_date) + pd.Timedelta(days=35)),
        }
    )

    regional = sub.mean(dim=[lat_name, lon_name], skipna=True).to_dataframe().reset_index()
    regional[time_name] = pd.to_datetime(regional[time_name])
    regional = regional.set_index(time_name).sort_index()

    combined = regional[[d18o_var, d2h_var]].reindex(regional.index.union(days)).interpolate(method="time").ffill().bfill()
    daily_base = combined.loc[days]

    dem, valid, _, _ = read_domain_grid(cfg.spatial_dir / "DEM.map")
    ref_elev = float(np.mean(dem[valid]))
    elevs = bands["elev_mean_m"].values.astype(np.float64)

    d18o_2d = daily_base[d18o_var].values[:, None] + cfg.d18O_lapse_permil_per_m * (elevs[None, :] - ref_elev)
    d2h_2d = daily_base[d2h_var].values[:, None] + cfg.d2H_lapse_permil_per_m * (elevs[None, :] - ref_elev)
    return d2h_2d.astype(np.float32), d18o_2d.astype(np.float32)


def oipc_monthly_isotopes(
    days: pd.DatetimeIndex, bands: pd.DataFrame, cfg: TeestaConfig
) -> Tuple[np.ndarray, np.ndarray]:
    """Download OIPC v3.2 GlobalPrecip.zip and extract monthly climatology over Teesta."""
    iso_dir = cfg.raw_dir / "isotopes"
    zip_path = download_file(OIPC_GLOBAL_ZIP_URL, iso_dir / "GlobalPrecip.zip")
    ext_dir = iso_dir / "oipc_extracted"
    if not ext_dir.exists() or not any(ext_dir.rglob("*.tif")):
        ext_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(ext_dir)

    tifs = list(ext_dir.rglob("*.tif"))
    zone_ids = bands["zone_id"].astype(int).tolist()
    centroids = zone_centroids_wgs84(cfg, zone_ids)

    def find_month_tif(iso_token: str, month: int) -> Path:
        pats = [rf"{iso_token}.*?(?:_|m)?0?{month}\b", rf"(?:_|m)?0?{month}.*?{iso_token}"]
        for pat in pats:
            for p in tifs:
                name = p.stem.lower()
                if "se" in name or "err" in name or "sd" in name:
                    continue
                if re.search(pat, name):
                    return p
        raise FileNotFoundError(f"Could not locate OIPC GeoTIFF for {iso_token} month {month} in {ext_dir}")

    monthly_d2h = np.zeros((12, len(zone_ids)), dtype=np.float32)
    monthly_d18o = np.zeros((12, len(zone_ids)), dtype=np.float32)

    for m in range(1, 13):
        p_h = find_month_tif("h", m)
        p_o = find_month_tif("o", m)
        with rasterio.open(p_h) as sh, rasterio.open(p_o) as so:
            pts = [(centroids[z][1], centroids[z][0]) for z in zone_ids]
            vals_h = np.array([v[0] for v in sh.sample(pts)], dtype=np.float32)
            vals_o = np.array([v[0] for v in so.sample(pts)], dtype=np.float32)
            if np.nanmedian(np.abs(vals_h)) > 300:
                vals_h /= 10.0
            if np.nanmedian(np.abs(vals_o)) > 50:
                vals_o /= 10.0
            monthly_d2h[m - 1] = vals_h
            monthly_d18o[m - 1] = vals_o

    month_idx = days.month.values - 1
    return monthly_d2h[month_idx], monthly_d18o[month_idx]


def field_csv_isotopes(
    csv_path: Path, days: pd.DatetimeIndex, bands: pd.DataFrame, cfg: TeestaConfig
) -> Tuple[np.ndarray, np.ndarray]:
    """Ingest a dated field/IAEA WISER precipitation isotope CSV."""
    df = pd.read_csv(csv_path)
    if "date" not in df.columns:
        raise ValueError("Field CSV must contain a 'date' column (YYYY-MM-DD).")
    df["date"] = pd.to_datetime(df["date"])

    if "d18O" not in df.columns and "d2H" not in df.columns:
        raise ValueError("Field CSV must contain 'd18O' and/or 'd2H' columns.")
    if "d2H" not in df.columns:
        df["d2H"] = 8.0 * df["d18O"] + 10.0
    if "d18O" not in df.columns:
        df["d18O"] = (df["d2H"] - 10.0) / 8.0

    elevs = bands["elev_mean_m"].values.astype(np.float64)
    zone_ids = bands["zone_id"].astype(int).tolist()

    if "zone_id" in df.columns:
        piv_h = df.pivot_table(index="date", columns="zone_id", values="d2H", aggfunc="mean").reindex(columns=zone_ids)
        piv_o = df.pivot_table(index="date", columns="zone_id", values="d18O", aggfunc="mean").reindex(columns=zone_ids)
        full_h = piv_h.reindex(piv_h.index.union(days)).interpolate("time").ffill().bfill().loc[days]
        full_o = piv_o.reindex(piv_o.index.union(days)).interpolate("time").ffill().bfill().loc[days]
        if full_h.isna().any().any():
            mean_h = full_h.mean(axis=1)
            mean_o = full_o.mean(axis=1)
            ref_e = float(np.nanmean([elevs[i] for i, z in enumerate(zone_ids) if not full_h[z].isna().all()]))
            for i, zid in enumerate(zone_ids):
                if full_h[zid].isna().any():
                    full_h[zid] = mean_h + cfg.d2H_lapse_permil_per_m * (elevs[i] - ref_e)
                    full_o[zid] = mean_o + cfg.d18O_lapse_permil_per_m * (elevs[i] - ref_e)
        return full_h.values.astype(np.float32), full_o.values.astype(np.float32)

    ref_elev = float(df["elevation_m"].mean()) if "elevation_m" in df.columns else 1500.0
    if "elevation_m" in df.columns:
        df = df.copy()
        df["d18O_ref"] = df["d18O"] - cfg.d18O_lapse_permil_per_m * (df["elevation_m"] - ref_elev)
        df["d2H_ref"] = df["d2H"] - cfg.d2H_lapse_permil_per_m * (df["elevation_m"] - ref_elev)
        ts = df.groupby("date")[["d2H_ref", "d18O_ref"]].mean()
        ts.columns = ["d2H", "d18O"]
    else:
        ts = df.groupby("date")[["d2H", "d18O"]].mean()

    daily = ts.reindex(ts.index.union(days)).interpolate("time").ffill().bfill().loc[days]
    d2h_2d = daily["d2H"].values[:, None] + cfg.d2H_lapse_permil_per_m * (elevs[None, :] - ref_elev)
    d18o_2d = daily["d18O"].values[:, None] + cfg.d18O_lapse_permil_per_m * (elevs[None, :] - ref_elev)
    return d2h_2d.astype(np.float32), d18o_2d.astype(np.float32)


def write_initial_tracer_maps(
    cfg: TeestaConfig,
    d2h_mean_zones: np.ndarray,
    d18o_mean_zones: np.ndarray,
    zone_ids: List[int],
    sikkim_stats: Optional[Dict[str, Any]] = None,
) -> None:
    """
    Create initial snowpack, surface, and soil L1-L3 maps for 2H, 18O, Age, fMelt, fGWlat, fGWseep.
    When sikkim_stats is provided, compartments are initialized directly from Sikkim elevation fits
    for Snow/Glacier, Stream/River/Lake, and Groundwater.
    """
    dem, valid, transform, crs = read_domain_grid(cfg.spatial_dir / "DEM.map")
    with rasterio.open(cfg.climate_dir / "ClimZones.map") as src:
        zones = src.read(1)

    if sikkim_stats is not None:
        so, io = sikkim_stats["surface_fit_d18O"]
        sh, ih = sikkim_stats["surface_fit_d2H"]
        surf_o = np.clip(so * dem + io, -22.0, -3.0).astype(np.float32)
        surf_h = np.clip(sh * dem + ih, -165.0, -10.0).astype(np.float32)

        go, gi = sikkim_stats["gw_fit_d18O"]
        gh, ghi = sikkim_stats["gw_fit_d2H"]
        gw_o = np.clip(go * dem + gi, -22.0, -3.0).astype(np.float32)
        gw_h = np.clip(gh * dem + ghi, -165.0, -10.0).astype(np.float32)

        co, ci = sikkim_stats["cryo_fit_d18O"]
        ch, chi = sikkim_stats["cryo_fit_d2H"]
        cryo_o = np.clip(co * dem + ci, -26.0, -4.0).astype(np.float32)
        cryo_h = np.clip(ch * dem + chi, -200.0, -15.0).astype(np.float32)

        init_o = {
            "snowpack": cryo_o,
            "surface": surf_o,
            "soilL1": (0.7 * surf_o + 0.3 * gw_o).astype(np.float32),
            "soilL2": (0.3 * surf_o + 0.7 * gw_o).astype(np.float32),
            "soilL3": gw_o,
        }
        init_h = {
            "snowpack": cryo_h,
            "surface": surf_h,
            "soilL1": (0.7 * surf_h + 0.3 * gw_h).astype(np.float32),
            "soilL2": (0.3 * surf_h + 0.7 * gw_h).astype(np.float32),
            "soilL3": gw_h,
        }
        for comp in init_o:
            write_pcraster_map(init_h[comp], cfg.spatial_dir / f"d2H_{comp}.map", transform, crs, "VS_SCALAR", valid)
            write_pcraster_map(init_o[comp], cfg.spatial_dir / f"d18O_{comp}.map", transform, crs, "VS_SCALAR", valid)
    else:
        init_d2h = np.zeros_like(dem, dtype=np.float32)
        init_d18o = np.zeros_like(dem, dtype=np.float32)
        for idx, zid in enumerate(zone_ids):
            m = valid & (zones == zid)
            init_d2h[m] = d2h_mean_zones[idx]
            init_d18o[m] = d18o_mean_zones[idx]
        for comp in ("snowpack", "surface", "soilL1", "soilL2", "soilL3"):
            write_pcraster_map(init_d2h, cfg.spatial_dir / f"d2H_{comp}.map", transform, crs, "VS_SCALAR", valid)
            write_pcraster_map(init_d18o, cfg.spatial_dir / f"d18O_{comp}.map", transform, crs, "VS_SCALAR", valid)

    age_vals = {"snowpack": 0.0, "surface": 0.0, "soilL1": 30.0, "soilL2": 180.0, "soilL3": 730.0}
    for comp, val in age_vals.items():
        write_pcraster_map(np.full_like(dem, val, dtype=np.float32), cfg.spatial_dir / f"Age_{comp}.map", transform, crs, "VS_SCALAR", valid)

    for comp in ("snowpack", "surface", "soilL1", "soilL2", "soilL3"):
        fmelt_val = 1.0 if comp == "snowpack" else 0.0
        write_pcraster_map(np.full_like(dem, fmelt_val, dtype=np.float32), cfg.spatial_dir / f"fMelt_{comp}.map", transform, crs, "VS_SCALAR", valid)
        write_pcraster_map(np.zeros_like(dem, dtype=np.float32), cfg.spatial_dir / f"fGWlat_{comp}.map", transform, crs, "VS_SCALAR", valid)
        write_pcraster_map(np.zeros_like(dem, dtype=np.float32), cfg.spatial_dir / f"fGWseep_{comp}.map", transform, crs, "VS_SCALAR", valid)


def write_config_files(cfg: TeestaConfig, n_days: int) -> None:
    """Write ready-to-run config.ini and configTrck.ini for EcH2O-iso V3.0."""
    simul_end = (n_days - 1) * cfg.dt_seconds
    rep_map_start = min(730 * cfg.dt_seconds, simul_end) if n_days > 800 else cfg.dt_seconds

    config_ini = f"""# EcH2O-iso main configuration for Sikkim / Upper-Mid Teesta basin (500 m, {cfg.start_date}..{cfg.end_date})

Maps_Folder = ./Spatial
Clim_Maps_Folder = ./Climate
Output_Folder = ./Outputs

Tracking = 1
TrackingConfig = ./configTrck.ini

MapTypes = csf
Species_State_Variable_Input_Method = tables

# -- Boolean switches
Reinfiltration = 1
Channel = 1
Channel_Infiltration = 0
Lateral_Exit = 1
Irrigation_Input = 0

# -- Toggle switches
Hydraulic_Conductivity_profile = 2
Porosity_profile = 2
Pedotransfer_Parameters_profile = 1
Uptake_Profile_opt = 0
Vegetation_dynamics = 1
Aerodyn_resist_opt = 0
Soil_resistance_opt = 3

# -- Time controls
Simul_start = 0
Simul_end = {simul_end}
Simul_tstep = {cfg.dt_seconds}
Clim_input_tstep = {cfg.dt_seconds}
Report_interval = {cfg.dt_seconds}
ReportMap_interval = {30 * cfg.dt_seconds}
ReportMap_starttime = {rep_map_start}

# -- Climate inputs (in Clim_Maps_Folder)
Precipitation = Precip.bin
AirTemperature = Tavg.bin
MaxAirTemp = Tmax.bin
MinAirTemp = Tmin.bin
RelativeHumidity = RH.bin
WindSpeed = windspeed.bin
IncomingLongWave = Ldown.bin
IncomingShortWave = Sdown.bin
ClimateZones = ClimZones.map
Isohyet_map = isohyet.map

# -- Spatial geometry & soils (in Maps_Folder)
DEM = DEM.map
Slope = slope.map
local_drain_direc = ldd.map

Soil_depth = soildepth.map
Depth_soil_layer_1 = soildepth.L1.map
Depth_soil_layer_2 = soildepth.L2.map

Horiz_Hydraulic_Conductivity = Ksat.map
Horiz_Hydraulic_Conductivity_Layer2 = Ksat.L2.map
Horiz_Hydraulic_Conductivity_Layer3 = Ksat.L3.map
Vert_Horz_Anis_ratio = KvKh.map
Vert_Horz_Anis_ratio_Layer2 = KvKh.map
Vert_Horz_Anis_ratio_Layer3 = KvKh.map
Soil_bedrock_leakance = leakance.map

Porosity = poros.map
Porosity_Layer2 = poros.L2.map
Porosity_Layer3 = poros.L3.map
Residual_soil_moisture = theta_r.map
Residual_soil_moisture_Layer2 = theta_r.L2.map
Residual_soil_moisture_Layer3 = theta_r.L3.map

Air_entry_pressure = psi_ae.map
Air_entry_pressure_Layer2 = psi_ae.L2.map
Air_entry_pressure_Layer3 = psi_ae.L3.map
Brooks_Corey_lambda = BClambda.map
Brooks_Corey_lambda_Layer2 = BClambda.L2.map
Brooks_Corey_lambda_Layer3 = BClambda.L3.map

Veget_water_use_param1 = Wc.map
Veget_water_use_param2 = Wp.map

Terrain_Random_Roughness = randrough.map
Albedo = albedo.map
Surface_emissivity = emissivity.map
Dry_Soil_Heat_Capacity = soilheatcap.map
Dry_Soil_Therm_Cond = soilthermalK.map
Damping_depth = dampdepth.map
Temp_at_damp_depth = temp_damp.map

Snow_rain_temp_threshold = SnowRainTemp.map
Snow_Melt_Coeff = snowmeltCoeff.map

channel_width = chanwidth.map
channel_gw_transfer_param_Layer1 = chanparam.map
channel_gw_transfer_param_Layer2 = chanparam.map
channel_gw_transfer_param_Layer3 = chanparam.map
mannings_n = chanmanningn.map

Streamflow = Init_streamflow.map
snow_water_equivalent = Init_SWE.map
Soil_moisture_1 = Init_soilmoisture.L1.map
Soil_moisture_2 = Init_soilmoisture.L2.map
Soil_moisture_3 = Init_soilmoisture.L3.map
Soil_temperature = Init_soiltemp.map

# -- Vegetation
Species_Parameters = SpeciesParams.tab
Number_of_Species = 3
ForestPatches = patches.map
Species_Proportion_Table = SpecsProp.tab
Species_StemDensity_Table = SpecsStemDens.tab
Species_LAI_Table = SpecsLAI.tab
Species_AGE_Table = SpecsAge.tab
Species_BasalArea_Table = SpeciesBasalArea.tab
Species_Height_table = SpeciesHeight.tab
Species_RootMass_table = SpecsRootDensity.tab

# -- Outputs
Report_Vegetation_Summary = 1
Report_Long_Rad_Down = 0
Report_Short_Rad_Down = 0
Report_Precip = 0
Report_Rel_Humidity = 0
Report_Wind_Speed = 0
Report_AvgAir_Temperature = 0
Report_MinAir_Temperature = 0
Report_MaxAir_Temperature = 0
Report_Irrig = 0

Report_Canopy_Water_Stor_sum = 0
Report_Canopy_Water_Stor = 0
Report_SWE = 1
Report_Saturation_Area = 0
Report_Ponding = 0
Report_Channel_Storage = 0
Report_Pore_Relative_Humidity_L1 = 0
Report_Soil_Water_Content_Average = 1
Report_Soil_Water_Content_Up = 0
Report_Soil_Water_Content_L1 = 0
Report_Soil_Water_Content_L2 = 0
Report_Soil_Water_Content_L3 = 0
Report_WaterTableDepth = 0
Report_WaterTableDepth_perched = 0
Report_WaterTableDepth_L1 = 0
Report_WaterTableDepth_L2 = 0
Report_WaterTableDepth_L3 = 0
Report_Soil_Sat_Deficit = 0
Report_Ground_Water = 0
Report_Field_Capacity_L1 = 0
Report_Field_Capacity_L2 = 0
Report_Field_Capacity_L3 = 0

Report_Streamflow = 1
Report_Total_ET = 1
Report_Transpiration_sum = 0
Report_Transpiration_Layer1 = 0
Report_Transpiration_Layer2 = 0
Report_Transpiration_Layer3 = 0
Report_Einterception_sum = 0
Report_Esoil_sum = 0
Report_species_ET = 0
Report_Transpiration = 0
Report_Einterception = 0
Report_Esoil = 0
Report_Leakage_Out_of_System = 0

Report_Throughfall = 0
Report_Snowmelt = 1
Report_Infiltration = 0
Report_Percolation_to_Layer2 = 0
Report_Percolation_to_Layer3 = 0
Report_Groundwater_Recharge = 0
Report_GWseepage_Layer1_to_Channel = 0
Report_GWseepage_Layer2_to_Channel = 0
Report_GWseepage_Layer3_to_Channel = 0
Report_Surface_to_Channel = 0
Report_Return_Flow_Surface = 0
Report_Return_Flow_to_Layer1 = 0
Report_Return_Flow_to_Layer2 = 0
Report_Overland_Inflow = 0
Report_Stream_Inflow = 0
Report_Groundwater_Inflow_Layer1 = 0
Report_Groundwater_Inflow_Layer2 = 0
Report_Groundwater_Inflow_Layer3 = 0
Report_Overland_Outflow = 0
Report_Stream_Outflow = 0
Report_Groundwater_Outflow_Layer1 = 0
Report_Groundwater_Outflow_Layer2 = 0
Report_Groundwater_Outflow_Layer3 = 0

Report_Transpiration_acc = 0
Report_Transpiration_Layer1_acc = 0
Report_Transpiration_Layer2_acc = 0
Report_Transpiration_Layer3_acc = 0
Report_E_Interception_acc = 0
Report_Soil_Evaporation_acc = 0
Report_Leakage_Out_of_System_acc = 0
Report_GWseepage_Layer1_to_Channel_acc = 0
Report_GWseepage_Layer2_to_Channel_acc = 0
Report_GWseepage_Layer3_to_Channel_acc = 0
Report_Surface_to_Channel_acc = 0
Report_Infiltration_acc = 0
Report_Percolation_to_Layer2_acc = 0
Report_Percolation_to_Layer3_acc = 0
Report_Groundwater_Recharge_acc = 0
Report_Return_Flow_Surface_acc = 0
Report_Return_Flow_to_Layer1_acc = 0
Report_Return_Flow_to_Layer2_acc = 0
Report_Overland_Inflow_acc = 0
Report_Stream_Inflow_acc = 0
Report_Groundwater_Inflow_Layer1_acc = 0
Report_Groundwater_Inflow_Layer2_acc = 0
Report_Groundwater_Inflow_Layer3_acc = 0
Report_Overland_Outflow_acc = 0
Report_Stream_Outflow_acc = 0
Report_Groundwater_Outflow_Layer1_acc = 0
Report_Groundwater_Outflow_Layer2_acc = 0
Report_Groundwater_Outflow_Layer3_acc = 0

Report_Surface_Net_Rad = 0
Report_Vegetation_Net_Rad = 0
Report_Total_Net_Rad = 0
Report_Surface_Latent_Heat = 0
Report_Vegetation_Latent_Heat = 0
Report_Total_Latent_Heat = 0
Report_Surface_Sens_Heat = 0
Report_Vegetation_Sens_Heat = 0
Report_Total_Sens_Heat = 0
Report_Grnd_Heat = 0
Report_Snow_Heat = 0
Report_Soil_Temperature = 0
Report_Skin_Temperature = 0
Report_Canopy_Temp = 0
Report_Canopy_NetR = 0
Report_Canopy_LE_E = 0
Report_Canopy_LE_T = 0
Report_Canopy_Sens_Heat = 0

Report_GPP_sum = 0
Report_NPP_sum = 0
Report_Root_Allocation_sum = 0
Report_Stem_Allocation_sum = 0
Report_Leaf_Allocation_sum = 0
Report_Root_Biomass_sum = 0
Report_Stem_Biomass_sum = 0
Report_Leaf_Biomass_sum = 0
Report_Root_Decay_sum = 0
Report_Leaf_Fall_sum = 0
Report_Veget_frac = 0
Report_Stem_Density = 0
Report_RootFracL1_species = 0
Report_RootFracL2_species = 0
Report_Leaf_Area_Index = 0
Report_Stand_Age = 0
Report_Canopy_Conductance = 0
Report_GPP = 0
Report_NPP = 0
Report_Basal_Area = 0
Report_Tree_Height = 0
Report_Root_Mass = 0
Report_RootZone_in_L1 = 0
Report_RootZone_in_L2 = 0
Report_RootZone_in_L3 = 0

# -- Time series outputs at TS_mask locations
TS_mask = Tsmask.map
Ts_OutletDischarge = 1
Ts_Long_Rad_Down = 0
Ts_Short_Rad_Down = 0
Ts_Precip = 1
Ts_Rel_Humidity = 0
Ts_Wind_Speed = 0
Ts_AvgAir_Temperature = 1
Ts_MinAir_Temperature = 0
Ts_MaxAir_Temperature = 0
Ts_Irrig = 0

Ts_SWE = 1
Ts_Snowmelt = 1
Ts_Streamflow = 1
Ts_Ponding = 0
Ts_Channel_Storage = 0
Ts_Pore_Relative_Humidity_L1 = 0
Ts_Soil_Water_Content_Average = 1
Ts_Soil_Water_Content_Up = 0
Ts_Soil_Water_Content_L1 = 1
Ts_Soil_Water_Content_L2 = 1
Ts_Soil_Water_Content_L3 = 1
Ts_WaterTableDepth = 1
Ts_WaterTableDepth_perched = 0
Ts_WaterTableDepth_L1 = 0
Ts_WaterTableDepth_L2 = 0
Ts_WaterTableDepth_L3 = 0
Ts_Field_Capacity_L1 = 0
Ts_Field_Capacity_L2 = 0
Ts_Field_Capacity_L3 = 0
Ts_Soil_Sat_Deficit = 0
Ts_Ground_Water = 0
Ts_Surface_Net_Rad = 0
Ts_Vegetation_Net_Rad = 0
Ts_Total_Net_Rad = 0
Ts_Surface_Latent_Heat = 0
Ts_Vegetation_Latent_Heat = 0
Ts_Total_Latent_Heat = 0
Ts_Surface_Sens_Heat = 0
Ts_Vegetation_Sens_Heat = 0
Ts_Total_Sens_Heat = 0
Ts_Grnd_Heat = 0
Ts_Snow_Heat = 0
Ts_Soil_Temperature = 0
Ts_Skin_Temperature = 0

Ts_Total_ET = 1
Ts_Transpiration_sum = 1
Ts_Transpiration_Layer1 = 0
Ts_Transpiration_Layer2 = 0
Ts_Transpiration_Layer3 = 0
Ts_Einterception_sum = 1
Ts_Esoil_sum = 1
Ts_Canopy_Water_Stor_sum = 0
Ts_GPP_sum = 0
Ts_NPP_sum = 0
Ts_Root_Allocation_sum = 0
Ts_Stem_Allocation_sum = 0
Ts_Leaf_Allocation_sum = 0
Ts_Root_Biomass_sum = 0
Ts_Stem_Biomass_sum = 0
Ts_Leaf_Biomass_sum = 0
Ts_Root_Decay_sum = 0
Ts_Leaf_Fall_sum = 0

Ts_Veget_frac = 0
Ts_Stem_Density = 0
Ts_RootFracL1_species = 0
Ts_RootFracL2_species = 0
Ts_Leaf_Area_Index = 1
Ts_Stand_Age = 0
Ts_Canopy_Conductance = 0
Ts_GPP = 0
Ts_NPP = 0
Ts_Basal_Area = 0
Ts_Tree_Height = 0
Ts_Root_Mass = 0
Ts_Canopy_Temp = 0
Ts_Canopy_NetR = 0
Ts_Canopy_LE_E = 0
Ts_Canopy_LE_T = 0
Ts_Canopy_Sens_Heat = 0
Ts_Canopy_Water_Stor = 0
Ts_species_ET = 0
Ts_Transpiration = 0
Ts_Einterception = 0
Ts_Esoil = 0

Ts_GWseepage_Layer1_to_Channel = 0
Ts_GWseepage_Layer2_to_Channel = 0
Ts_GWseepage_Layer3_to_Channel = 0
Ts_Surface_to_Channel = 0
Ts_Throughfall = 0
Ts_Infiltration = 0
Ts_Return_Flow_Surface = 0
Ts_Percolation_to_Layer2 = 0
Ts_Return_Flow_to_Layer1 = 0
Ts_Percolation_to_Layer3 = 0
Ts_Groundwater_Recharge = 0
Ts_Leakage_Out_of_System = 0
Ts_Return_Flow_to_Layer2 = 0
Ts_Overland_Inflow = 0
Ts_Stream_Inflow = 0
Ts_Groundwater_Inflow_Layer1 = 0
Ts_Groundwater_Inflow_Layer2 = 0
Ts_Groundwater_Inflow_Layer3 = 0
Ts_Overland_Outflow = 0
Ts_Stream_Outflow = 0
Ts_Groundwater_Outflow_Layer1 = 0
Ts_Groundwater_Outflow_Layer2 = 0
Ts_Groundwater_Outflow_Layer3 = 0
"""

    def tracer_report_block(
        prefix: str,
        trc: str,
        defaults: Dict[str, int],
        include_evap: bool = True,
        include_canopy: bool = True,
        include_precip: bool = False,
    ) -> str:
        lines = []
        if include_precip:
            lines.append(f"{prefix}_{trc}_precip = 0")
            lines.append(f"{prefix}_{trc}_air = 0")
        if include_canopy:
            lines.extend([
                f"{prefix}_{trc}_canopy = 0",
                f"{prefix}_{trc}_canopy_sum = 0",
                f"{prefix}_{trc}_snowpack = {defaults.get('snowpack', 0)}",
                f"{prefix}_{trc}_snowmelt = {defaults.get('snowmelt', 0)}",
            ])
        lines.extend([
            f"{prefix}_{trc}_ponding = 0",
            f"{prefix}_{trc}_channel = {defaults.get('channel', 0)}",
            f"{prefix}_{trc}_infilt = 0",
            f"{prefix}_{trc}_soil1 = {defaults.get('soil1', 0)}",
            f"{prefix}_{trc}_soil2 = {defaults.get('soil2', 0)}",
            f"{prefix}_{trc}_soilUp = 0",
            f"{prefix}_{trc}_soil3 = 0",
            f"{prefix}_{trc}_soilAv = 0",
            f"{prefix}_{trc}_groundwater = {defaults.get('groundwater', 0)}",
            f"{prefix}_{trc}_watertable = 0",
            f"{prefix}_{trc}_soil1_MobileWater = 0",
            f"{prefix}_{trc}_soil2_MobileWater = 0",
            f"{prefix}_{trc}_soil1_TightlyBound = 0",
            f"{prefix}_{trc}_soil2_TightlyBound = 0",
        ])
        if include_evap:
            lines.extend([
                f"{prefix}_{trc}_evapS = 0",
                f"{prefix}_{trc}_evapS_sum = 0",
            ])
            if include_canopy:
                lines.extend([
                    f"{prefix}_{trc}_evapI = 0",
                    f"{prefix}_{trc}_evapI_sum = 0",
                ])
            lines.extend([
                f"{prefix}_{trc}_evapT = 0",
                f"{prefix}_{trc}_evapT_sum = {defaults.get('evapT_sum', 0)}",
            ])
        lines.extend([
            f"{prefix}_{trc}_GWseepageL1toChn = 0",
            f"{prefix}_{trc}_GWseepageL2toChn = 0",
            f"{prefix}_{trc}_GWseepageL3toChn = 0",
            f"{prefix}_{trc}_SrftoChn = 0",
        ])
        return "\n".join(lines)

    # Enable channel, groundwater, and snowpack isotope map outputs so simulated maps
    # can be validated directly against the 489 spatial samples in Sikkim_database.xlsx
    rep_iso_defaults = {"channel": 1, "groundwater": 1, "snowpack": 1}
    ts_iso_defaults = {"channel": 1, "soil1": 1, "soil2": 1, "groundwater": 1, "snowmelt": 1, "evapT_sum": 1}

    config_trck = f"""# EcH2O-iso tracking configuration for Teesta basin

water_2H = 1
water_18O = 1
water_Cl = 0
water_Age = 1
water_fMelt = 1
water_fGWlat = 1
water_fGWlat1 = 0
water_fGWlat2 = 0
water_fGWlat3 = 0
water_fGWseep = 1
water_fGWseep1 = 0
water_fGWseep2 = 0
water_fGWseep3 = 0

water_frac = 1
water_two-pore_domain = 0
Mixing_mode = 1

Fractionation_surface_relhum = 1
Fractionation_turbulent_factor = 1
Fractionation_kinetic_diffusion = 0
Signature_air_moisture = 0

d2H_precip = d2H_precip.bin
d18O_precip = d18O_precip.bin
d2H_air = d2H_air.bin
d18O_air = d18O_air.bin
Age_Domain = AgeDomain.map

init_d2H_snowpack = d2H_snowpack.map
init_d2H_surface = d2H_surface.map
init_d2H_soil1 = d2H_soilL1.map
init_d2H_soil2 = d2H_soilL2.map
init_d2H_soil3 = d2H_soilL3.map

init_d18O_snowpack = d18O_snowpack.map
init_d18O_surface = d18O_surface.map
init_d18O_soil1 = d18O_soilL1.map
init_d18O_soil2 = d18O_soilL2.map
init_d18O_soil3 = d18O_soilL3.map

init_Age_snowpack = Age_snowpack.map
init_Age_surface = Age_surface.map
init_Age_soil1 = Age_soilL1.map
init_Age_soil2 = Age_soilL2.map
init_Age_soil3 = Age_soilL3.map

init_fMelt_snowpack = fMelt_snowpack.map
init_fMelt_surface = fMelt_surface.map
init_fMelt_soil1 = fMelt_soilL1.map
init_fMelt_soil2 = fMelt_soilL2.map
init_fMelt_soil3 = fMelt_soilL3.map

init_fGWlat_snowpack = fGWlat_snowpack.map
init_fGWlat_surface = fGWlat_surface.map
init_fGWlat_soil1 = fGWlat_soilL1.map
init_fGWlat_soil2 = fGWlat_soilL2.map
init_fGWlat_soil3 = fGWlat_soilL3.map

init_fGWseep_snowpack = fGWseep_snowpack.map
init_fGWseep_surface = fGWseep_surface.map
init_fGWseep_soil1 = fGWseep_soilL1.map
init_fGWseep_soil2 = fGWseep_soilL2.map
init_fGWseep_soil3 = fGWseep_soilL3.map

# -- Map reports
{tracer_report_block('Rep', 'd2H', rep_iso_defaults, include_precip=True)}

{tracer_report_block('Rep', 'd18O', rep_iso_defaults, include_precip=True)}

{tracer_report_block('Rep', 'Age', {}, include_precip=False)}

{tracer_report_block('Rep', 'fMelt', {}, include_canopy=False)}

{tracer_report_block('Rep', 'fGWlat', {}, include_canopy=False)}

Rep_fGWseep_channel = 0
Rep_fGWseep_GWseepageL1toChn = 0
Rep_fGWseep_GWseepageL2toChn = 0
Rep_fGWseep_GWseepageL3toChn = 0

# -- Time series reports
{tracer_report_block('Ts', 'd2H', ts_iso_defaults, include_precip=True)}

{tracer_report_block('Ts', 'd18O', ts_iso_defaults, include_precip=True)}

{tracer_report_block('Ts', 'Age', ts_iso_defaults, include_precip=False)}

{tracer_report_block('Ts', 'fMelt', {'channel': 1, 'soil1': 1, 'soil2': 1, 'groundwater': 1}, include_canopy=False)}

{tracer_report_block('Ts', 'fGWlat', {'channel': 1, 'soil1': 1, 'soil2': 1, 'groundwater': 1}, include_canopy=False)}

Ts_fGWseep_channel = 1
Ts_fGWseep_GWseepageL1toChn = 0
Ts_fGWseep_GWseepageL2toChn = 0
Ts_fGWseep_GWseepageL3toChn = 0
"""

    (cfg.base_dir / "config.ini").write_text(config_ini, encoding="ascii")
    (cfg.base_dir / "configTrck.ini").write_text(config_trck, encoding="ascii")


def run(
    cfg: TeestaConfig,
    iso_source: Optional[str] = None,
    field_csv: Optional[Path] = None,
    blend_zenodo: bool = False,
) -> None:
    cfg.ensure_dirs()
    bands = load_elevation_bands(cfg)
    zone_ids = bands["zone_id"].astype(int).tolist()
    days = pd.date_range(cfg.start_date, cfg.end_date, freq="D")

    if iso_source is None:
        iso_source = "sikkim" if cfg.sikkim_xlsx.exists() else "zenodo"

    sikkim_stats: Optional[Dict[str, Any]] = None
    if iso_source == "sikkim":
        d2h_2d, d18o_2d, sikkim_stats = sikkim_database_isotopes(days, bands, cfg, blend_zenodo=blend_zenodo)
    elif iso_source == "zenodo":
        d2h_2d, d18o_2d = zenodo_monthly_isotopes(days, bands, cfg)
    elif iso_source == "oipc":
        d2h_2d, d18o_2d = oipc_monthly_isotopes(days, bands, cfg)
    elif iso_source == "field":
        if field_csv is None:
            raise ValueError("--field-csv must be provided when --iso-source=field")
        d2h_2d, d18o_2d = field_csv_isotopes(field_csv, days, bands, cfg)
    elif iso_source == "synthetic":
        d2h_2d, d18o_2d = synthetic_himalayan_isotopes(days, bands, cfg)
    else:
        raise ValueError(f"Unknown iso_source: {iso_source}")

    # Always export Sikkim validation tables if Sikkim_database.xlsx exists even when using another forcing source
    if sikkim_stats is None and cfg.sikkim_xlsx.exists():
        df_sik = load_sikkim_dataframe(cfg.sikkim_xlsx)
        sikkim_stats = fit_sikkim_isotope_model(df_sik)
        export_sikkim_validation(cfg, df_sik, sikkim_stats)

    write_ech2o_bin(cfg.climate_dir / "d2H_precip.bin", f"Precipitation d2H ({iso_source}, permille)", zone_ids, d2h_2d)
    write_ech2o_bin(cfg.climate_dir / "d18O_precip.bin", f"Precipitation d18O ({iso_source}, permille)", zone_ids, d18o_2d)

    write_initial_tracer_maps(cfg, d2h_2d.mean(axis=0), d18o_2d.mean(axis=0), zone_ids, sikkim_stats=sikkim_stats)
    write_config_files(cfg, len(days))

    print(f"[done] Prepared isotope forcings ({iso_source}), initial tracer maps, config.ini, and configTrck.ini in {cfg.base_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare precipitation isotope forcings and EcH2O-iso configs.")
    parser.add_argument(
        "--iso-source",
        choices=["sikkim", "zenodo", "oipc", "field", "synthetic"],
        default=None,
        help="Isotope source (defaults to 'sikkim' if Sikkim_database.xlsx is present, else 'zenodo')",
    )
    parser.add_argument("--blend-zenodo", action="store_true", help="Blend Zenodo 2019-2023 monthly anomalies into Sikkim model")
    parser.add_argument("--field-csv", type=Path, default=None, help="Path to dated field/IAEA isotope CSV (when --iso-source=field)")
    args = parser.parse_args()
    run(TeestaConfig(), iso_source=args.iso_source, field_csv=args.field_csv, blend_zenodo=args.blend_zenodo)


if __name__ == "__main__":
    main()
