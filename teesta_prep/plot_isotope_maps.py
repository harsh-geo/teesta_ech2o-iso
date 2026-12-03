"""
Generate spatial del-18O and del-2H maps (PNG figures + GeoTIFF rasters) from
completed EcH2O-iso outputs in teesta_model/Outputs/.

Outputs written to teesta_model/maps/:
  - del18O_compartments_annual.png   (Channel, Groundwater, Snowpack + obs overlay)
  - del2H_compartments_annual.png    (Channel, Groundwater, Snowpack + obs overlay)
  - del18O_channel_seasonal.png      (Winter, Spring, Monsoon, Post-monsoon Channel)
  - del2H_channel_seasonal.png       (Winter, Spring, Monsoon, Post-monsoon Channel)
  - geotiff/*.tif                    (EPSG:32645 GeoTIFFs for QGIS/ArcGIS)
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer

from config_teesta_prep import TeestaConfig
from utils import read_domain_grid

SEASONS = ["Winter", "Spring", "Monsoon", "Post_monsoon"]


def step_to_season(step_int: int, start_date: str) -> str:
    month = (pd.Timestamp(start_date) + pd.Timedelta(days=step_int - 1)).month
    if month in (12, 1, 2):
        return "Winter"
    if month in (3, 4, 5):
        return "Spring"
    if month in (6, 7, 8, 9):
        return "Monsoon"
    return "Post_monsoon"


def load_masked_map(path: Path, valid_mask: np.ndarray) -> np.ndarray:
    with rasterio.open(path) as src:
        arr = src.read(1).astype(np.float32)
        nd = src.nodata
        if nd is not None:
            arr = np.where(np.isclose(arr, nd), np.nan, arr)
    arr = np.where(valid_mask & (np.abs(arr) < 500.0), arr, np.nan)
    return arr


def load_series_by_season(
    out_dir: Path,
    prefix: str,
    valid_mask: np.ndarray,
    start_date: str,
    min_step: int = 730,
    swe_prefix: Optional[str] = None,
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """Load post-spin-up maps for a given prefix and return (annual_mean, seasonal_means)."""
    all_maps: List[np.ndarray] = []
    by_ssn: Dict[str, List[np.ndarray]] = {s: [] for s in SEASONS}

    for p in sorted(out_dir.glob(f"{prefix}*")):
        tail = p.name[len(prefix):]
        digits = "".join(ch for ch in tail if ch.isdigit())
        if not digits:
            continue
        step = int(digits)
        if step < min_step:
            continue

        arr = load_masked_map(p, valid_mask)
        if swe_prefix is not None:
            swe_name = p.name.replace(prefix, swe_prefix)
            swe_path = out_dir / swe_name
            if swe_path.exists():
                swe = load_masked_map(swe_path, valid_mask)
                arr = np.where(swe > 0.005, arr, np.nan)

        all_maps.append(arr)
        by_ssn[step_to_season(step, start_date)].append(arr)

    if not all_maps:
        raise FileNotFoundError(f"No output maps found matching {prefix}* with step >= {min_step} in {out_dir}")

    annual = np.nanmean(np.stack(all_maps, axis=0), axis=0)
    seasonal = {
        s: (np.nanmean(np.stack(v, axis=0), axis=0) if v else np.full_like(annual, np.nan))
        for s, v in by_ssn.items()
    }
    return annual, seasonal


def export_geotiff(arr: np.ndarray, out_tif: Path, transform, crs: str) -> None:
    out_tif.parent.mkdir(parents=True, exist_ok=True)
    out = np.where(np.isfinite(arr), arr, -9999.0).astype(np.float32)
    with rasterio.open(
        out_tif,
        "w",
        driver="GTiff",
        height=arr.shape[0],
        width=arr.shape[1],
        count=1,
        dtype="float32",
        crs=crs,
        transform=transform,
        nodata=-9999.0,
        compress="LZW",
    ) as dst:
        dst.write(out, 1)


def get_extent_km(transform, shape: Tuple[int, int]) -> List[float]:
    nrows, ncols = shape
    xmin = transform.c / 1000.0
    ymax = transform.f / 1000.0
    xmax = (transform.c + ncols * abs(transform.a)) / 1000.0
    ymin = (transform.f - nrows * abs(transform.e)) / 1000.0
    return [xmin, xmax, ymin, ymax]


def compute_hillshade(dem: np.ndarray, valid: np.ndarray) -> np.ndarray:
    dem_clean = np.where(valid, dem, np.nanmedian(dem[valid]))
    ls = LightSource(azdeg=315, altdeg=45)
    hs = ls.hillshade(dem_clean, vert_exag=2.0, dx=500.0, dy=500.0)
    return np.where(valid, hs, np.nan)


def load_obs_utm(val_csv: Path, crs: str) -> Optional[pd.DataFrame]:
    if not val_csv.exists():
        return None
    df = pd.read_csv(val_csv)
    if "in_basin" in df.columns:
        df = df[df["in_basin"] == True].copy()
    if df.empty:
        return None
    to_utm = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    xs, ys = to_utm.transform(df["lon"].values, df["lat"].values)
    df["x_km"] = np.asarray(xs) / 1000.0
    df["y_km"] = np.asarray(ys) / 1000.0
    return df


def plot_compartments(
    iso_label: str,
    units_title: str,
    grids: Dict[str, np.ndarray],
    obs_dfs: Dict[str, Optional[pd.DataFrame]],
    obs_col: str,
    hillshade: np.ndarray,
    extent_km: List[float],
    gauges_km: List[Tuple[str, float, float]],
    vmin: float,
    vmax: float,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 6.2), constrained_layout=True)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(alpha=0.0)

    titles = {
        "Channel": f"Channel / Surface {units_title}",
        "Groundwater": f"Groundwater {units_title}",
        "Snowpack": f"Snowpack {units_title}",
    }
    im_ref = None
    for ax, key in zip(axes, ["Channel", "Groundwater", "Snowpack"]):
        ax.imshow(hillshade, extent=extent_km, origin="upper", cmap="gray", alpha=0.35, vmin=0, vmax=1)
        im_ref = ax.imshow(grids[key], extent=extent_km, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax, alpha=0.88)

        odf = obs_dfs.get(key)
        if odf is not None and not odf.empty:
            ax.scatter(
                odf["x_km"], odf["y_km"], c=odf[obs_col], cmap=cmap, vmin=vmin, vmax=vmax,
                s=22, edgecolors="white", linewidths=0.55, zorder=4, label=f"Observed ({len(odf)})"
            )
            ax.legend(loc="upper left", fontsize=8, framealpha=0.85)

        for gname, gx, gy in gauges_km:
            ax.plot(gx, gy, "^", color="red", markersize=6, markeredgecolor="black", markeredgewidth=0.6, zorder=5)
            ax.text(gx + 1.5, gy, gname, fontsize=7.5, fontweight="bold", color="#111111", zorder=6)

        ax.set_title(titles[key], fontsize=11, fontweight="bold")
        ax.set_xlabel("Easting (km, UTM 45N)", fontsize=9)
        ax.set_ylabel("Northing (km, UTM 45N)", fontsize=9)
        ax.tick_params(labelsize=8)

    cbar = fig.colorbar(im_ref, ax=axes, orientation="vertical", fraction=0.022, pad=0.02)
    cbar.set_label(f"{iso_label} (‰ VSMOW)", fontsize=10, fontweight="bold")
    fig.suptitle(f"Teesta Basin Simulated Annual Mean {iso_label} (2021–2023) vs. Field Observations", fontsize=13, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_seasonal(
    iso_label: str,
    units_title: str,
    ssn_grids: Dict[str, np.ndarray],
    obs_df: Optional[pd.DataFrame],
    obs_col: str,
    hillshade: np.ndarray,
    extent_km: List[float],
    gauges_km: List[Tuple[str, float, float]],
    vmin: float,
    vmax: float,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 11.0), constrained_layout=True)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(alpha=0.0)

    im_ref = None
    for ax, ssn in zip(axes.flat, SEASONS):
        ax.imshow(hillshade, extent=extent_km, origin="upper", cmap="gray", alpha=0.35, vmin=0, vmax=1)
        im_ref = ax.imshow(ssn_grids[ssn], extent=extent_km, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax, alpha=0.88)

        if obs_df is not None:
            sub = obs_df[obs_df["season"] == ssn]
            if not sub.empty:
                ax.scatter(
                    sub["x_km"], sub["y_km"], c=sub[obs_col], cmap=cmap, vmin=vmin, vmax=vmax,
                    s=26, edgecolors="white", linewidths=0.6, zorder=4, label=f"Observed ({len(sub)})"
                )
                ax.legend(loc="upper left", fontsize=8.5, framealpha=0.85)

        for gname, gx, gy in gauges_km:
            ax.plot(gx, gy, "^", color="red", markersize=6, markeredgecolor="black", markeredgewidth=0.6, zorder=5)
            ax.text(gx + 1.5, gy, gname, fontsize=7.5, fontweight="bold", color="#111111", zorder=6)

        ax.set_title(f"{ssn.replace('_', '-')} Channel {units_title}", fontsize=11, fontweight="bold")
        ax.set_xlabel("Easting (km, UTM 45N)", fontsize=9)
        ax.set_ylabel("Northing (km, UTM 45N)", fontsize=9)
        ax.tick_params(labelsize=8)

    cbar = fig.colorbar(im_ref, ax=axes.ravel().tolist(), orientation="vertical", fraction=0.025, pad=0.02)
    cbar.set_label(f"{iso_label} (‰ VSMOW)", fontsize=10, fontweight="bold")
    fig.suptitle(f"Teesta Basin Seasonal Channel {iso_label} (2021–2023) vs. Observed Stream/River Samples", fontsize=13, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def run(cfg: TeestaConfig) -> None:
    maps_dir = cfg.base_dir / "maps"
    tif_dir = maps_dir / "geotiff"
    maps_dir.mkdir(parents=True, exist_ok=True)
    tif_dir.mkdir(parents=True, exist_ok=True)

    dem, valid, transform, crs = read_domain_grid(cfg.spatial_dir / "DEM.map")
    extent_km = get_extent_km(transform, dem.shape)
    hillshade = compute_hillshade(dem, valid)

    to_utm = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    gauges_km: List[Tuple[str, float, float]] = []
    sx, sy = to_utm.transform(cfg.outlet_lon, cfg.outlet_lat)
    gauges_km.append(("Sevoke", sx / 1000.0, sy / 1000.0))
    for _, (gname, glat, glon) in cfg.extra_gauges.items():
        gx, gy = to_utm.transform(glon, glat)
        gauges_km.append((gname, gx / 1000.0, gy / 1000.0))

    # Load post-spin-up (day >= 730) annual & seasonal rasters
    o_chn_ann, o_chn_ssn = load_series_by_season(cfg.outputs_dir, "d18Ochn", valid, cfg.start_date)
    o_gw_ann, o_gw_ssn = load_series_by_season(cfg.outputs_dir, "d18Ogw0", valid, cfg.start_date)
    o_snw_ann, o_snw_ssn = load_series_by_season(cfg.outputs_dir, "d18Osnw", valid, cfg.start_date, swe_prefix="SWE0000")

    h_chn_ann, h_chn_ssn = load_series_by_season(cfg.outputs_dir, "d2Hchn0", valid, cfg.start_date)
    h_gw_ann, h_gw_ssn = load_series_by_season(cfg.outputs_dir, "d2Hgw00", valid, cfg.start_date)
    h_snw_ann, h_snw_ssn = load_series_by_season(cfg.outputs_dir, "d2Hsnw0", valid, cfg.start_date, swe_prefix="SWE0000")

    # Export GeoTIFFs for QGIS/ArcGIS
    exports = {
        "del18O_channel_annual.tif": o_chn_ann,
        "del18O_groundwater_annual.tif": o_gw_ann,
        "del18O_snowpack_annual.tif": o_snw_ann,
        "del2H_channel_annual.tif": h_chn_ann,
        "del2H_groundwater_annual.tif": h_gw_ann,
        "del2H_snowpack_annual.tif": h_snw_ann,
    }
    for s in SEASONS:
        exports[f"del18O_channel_{s}.tif"] = o_chn_ssn[s]
        exports[f"del2H_channel_{s}.tif"] = h_chn_ssn[s]
    for fname, grid_arr in exports.items():
        export_geotiff(grid_arr, tif_dir / fname, transform, crs)

    # Load validation observations
    obs_stream = load_obs_utm(cfg.validation_dir / "stream_river_obs.csv", crs)
    obs_gw = load_obs_utm(cfg.validation_dir / "groundwater_obs.csv", crs)
    obs_snow = load_obs_utm(cfg.validation_dir / "snow_glacier_obs.csv", crs)
    obs_map = {"Channel": obs_stream, "Groundwater": obs_gw, "Snowpack": obs_snow}

    # Shared color ranges (2nd-98th percentile across compartments)
    o_vals = np.concatenate([g[np.isfinite(g)] for g in (o_chn_ann, o_gw_ann, o_snw_ann)])
    o_vmin, o_vmax = float(np.percentile(o_vals, 2)), float(np.percentile(o_vals, 98))
    h_vals = np.concatenate([g[np.isfinite(g)] for g in (h_chn_ann, h_gw_ann, h_snw_ann)])
    h_vmin, h_vmax = float(np.percentile(h_vals, 2)), float(np.percentile(h_vals, 98))

    plot_compartments(
        "δ¹⁸O", "δ¹⁸O", {"Channel": o_chn_ann, "Groundwater": o_gw_ann, "Snowpack": o_snw_ann},
        obs_map, "d18O", hillshade, extent_km, gauges_km, o_vmin, o_vmax,
        maps_dir / "del18O_compartments_annual.png",
    )
    plot_compartments(
        "δ²H", "δ²H", {"Channel": h_chn_ann, "Groundwater": h_gw_ann, "Snowpack": h_snw_ann},
        obs_map, "d2H", hillshade, extent_km, gauges_km, h_vmin, h_vmax,
        maps_dir / "del2H_compartments_annual.png",
    )
    plot_seasonal(
        "δ¹⁸O", "δ¹⁸O", o_chn_ssn, obs_stream, "d18O", hillshade, extent_km, gauges_km,
        float(np.nanpercentile(o_chn_ann, 2)), float(np.nanpercentile(o_chn_ann, 98)),
        maps_dir / "del18O_channel_seasonal.png",
    )
    plot_seasonal(
        "δ²H", "δ²H", h_chn_ssn, obs_stream, "d2H", hillshade, extent_km, gauges_km,
        float(np.nanpercentile(h_chn_ann, 2)), float(np.nanpercentile(h_chn_ann, 98)),
        maps_dir / "del2H_channel_seasonal.png",
    )

    print(f"[done] Saved 4 PNG maps and {len(exports)} GeoTIFFs to {maps_dir}")


if __name__ == "__main__":
    run(TeestaConfig())
