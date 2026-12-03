"""
Generate spatial maps (PNG + GeoTIFF) for d-excess, SWE, snowmelt, and
stream-masked discharge from completed EcH2O-iso outputs, plus a spatial
gauge & basin compartment summary figure for snowmelt fraction (fMelt) and
water age (which only have gauge .tab and basin summary outputs in this run).

Outputs written to teesta_model/maps/ (+ geotiff/):
  - d_excess_compartments_annual.png
  - d_excess_streams_seasonal.png
  - SWE_seasonal.png
  - snowmelt_seasonal.png
  - discharge_streams_seasonal.png
  - fMelt_and_water_age_summary.png
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.patheffects as pe
from matplotlib.colors import LightSource, LogNorm
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer

from config_teesta_prep import TeestaConfig
from utils import read_domain_grid

SEASONS = ["Winter", "Spring", "Monsoon", "Post_monsoon"]
SEASON_TITLES = {
    "Winter": "Winter (DJF)",
    "Spring": "Spring (MAM)",
    "Monsoon": "Monsoon (JJAS)",
    "Post_monsoon": "Post-monsoon (ON)",
}


def step_to_season(step_int: int, start_date: str) -> str:
    month = (pd.Timestamp(start_date) + pd.Timedelta(days=step_int - 1)).month
    if month in (12, 1, 2):
        return "Winter"
    if month in (3, 4, 5):
        return "Spring"
    if month in (6, 7, 8, 9):
        return "Monsoon"
    return "Post_monsoon"


def load_series_means(
    out_dir: Path,
    prefix: str,
    valid: np.ndarray,
    start_date: str,
    min_step: int = 730,
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    all_maps: List[np.ndarray] = []
    by_s: Dict[str, List[np.ndarray]] = {s: [] for s in SEASONS}

    for p in sorted(out_dir.glob(f"{prefix}*")):
        digits = "".join(ch for ch in p.name[len(prefix):] if ch.isdigit())
        if not digits:
            continue
        step = int(digits)
        if step < min_step:
            continue
        with rasterio.open(p) as ds:
            arr = ds.read(1).astype(np.float32)
            nd = ds.nodata
            if nd is not None:
                arr = np.where(np.isclose(arr, nd), np.nan, arr)
        arr = np.where(valid & np.isfinite(arr), arr, np.nan)
        all_maps.append(arr)
        by_s[step_to_season(step, start_date)].append(arr)

    if not all_maps:
        raise FileNotFoundError(f"No {prefix}* maps found for step >= {min_step} in {out_dir}")

    annual = np.nanmean(np.stack(all_maps, axis=0), axis=0)
    seasonal = {
        s: (np.nanmean(np.stack(v, axis=0), axis=0) if v else np.full_like(annual, np.nan))
        for s, v in by_s.items()
    }
    return annual, seasonal


def load_geotiff(path: Path, valid: np.ndarray) -> np.ndarray:
    with rasterio.open(path) as ds:
        arr = ds.read(1).astype(np.float32)
        nd = ds.nodata
        if nd is not None:
            arr = np.where(np.isclose(arr, nd), np.nan, arr)
    return np.where(valid & np.isfinite(arr), arr, np.nan)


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


def read_tab(path: Path) -> pd.DataFrame:
    with open(path) as f:
        _ = f.readline()
        ncols = int(f.readline().strip())
        cols = [f.readline().strip() for _ in range(ncols)]
    rows = []
    with open(path) as f:
        for _ in range(2 + ncols):
            f.readline()
        for line in f:
            vals = [float(x) for x in line.strip().split("\t") if x != ""]
            if vals:
                rows.append(vals)
    return pd.DataFrame(rows, columns=cols)


def base_map_context(cfg: TeestaConfig):
    dem, valid, transform, crs = read_domain_grid(cfg.spatial_dir / "DEM.map")
    with rasterio.open(cfg.spatial_dir / "chanwidth.map") as ds:
        cw = ds.read(1)
        cw_nd = ds.nodata
    is_chn = valid & (cw != cw_nd) & (cw > 0)

    nrows, ncols = dem.shape
    extent_km = [
        transform.c / 1000.0,
        (transform.c + ncols * abs(transform.a)) / 1000.0,
        (transform.f - nrows * abs(transform.e)) / 1000.0,
        transform.f / 1000.0,
    ]
    dem_clean = np.where(valid, dem, np.nanmedian(dem[valid]))
    hillshade = LightSource(azdeg=315, altdeg=45).hillshade(dem_clean, vert_exag=2.0, dx=500.0, dy=500.0)
    hillshade = np.where(valid, hillshade, np.nan)

    to_utm = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    gauges = [("Sevoke", *to_utm.transform(cfg.outlet_lon, cfg.outlet_lat))]
    for _, (gn, glat, glon) in cfg.extra_gauges.items():
        gauges.append((gn, *to_utm.transform(glon, glat)))
    gauges_km = [(gn, gx / 1000.0, gy / 1000.0) for gn, gx, gy in gauges]

    obs_df = pd.read_csv(cfg.validation_dir / "sikkim_all_observations.csv")
    obs_df = obs_df[obs_df["in_basin"] == True].copy()
    ox, oy = to_utm.transform(obs_df["lon"].values, obs_df["lat"].values)
    obs_df["x_km"] = np.asarray(ox) / 1000.0
    obs_df["y_km"] = np.asarray(oy) / 1000.0
    obs_df["on_chn"] = is_chn[obs_df["row"].astype(int).values, obs_df["col"].astype(int).values]
    return dem, valid, is_chn, transform, crs, extent_km, hillshade, gauges_km, obs_df


def add_gauges(ax, gauges_km: List[Tuple[str, float, float]]) -> None:
    halo = [pe.withStroke(linewidth=2.5, foreground="white")]
    for gn, gx, gy in gauges_km:
        ax.plot(gx, gy, "D", color="#DC2626", markersize=5.2, markeredgecolor="black", markeredgewidth=0.6, zorder=7)
        ax.text(gx + 1.5, gy, gn, fontsize=7.5, fontweight="bold", color="#111827", path_effects=halo, zorder=8)


def plot_d_excess_compartments(
    grids: Dict[str, np.ndarray],
    obs_df: pd.DataFrame,
    hillshade: np.ndarray,
    extent_km: List[float],
    gauges_km: List[Tuple[str, float, float]],
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 6.2), constrained_layout=True)
    cmap = plt.get_cmap("RdYlBu").copy()
    cmap.set_bad(alpha=0.0)

    obs_map = {
        "Channel": obs_df[obs_df["water_class"].isin({"Stream", "River"})],
        "Groundwater": obs_df[obs_df["water_class"].isin({"Groundwater", "Hot Spring"})],
        "Snowpack": obs_df[obs_df["water_class"].isin({"Snow", "Glacier"})],
    }
    titles = {
        "Channel": "Channel d-excess (Streams >25 km²)",
        "Groundwater": "Groundwater d-excess",
        "Snowpack": "Snowpack d-excess (SWE > 5 mm)",
    }

    vmin, vmax = 8.0, 22.0
    im_ref = None
    for ax, key in zip(axes, ["Channel", "Groundwater", "Snowpack"]):
        ax.set_facecolor("#F8FAFC")
        ax.imshow(hillshade, extent=extent_km, origin="upper", cmap="gray", alpha=0.30, vmin=0, vmax=1)
        im_ref = ax.imshow(grids[key], extent=extent_km, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax, alpha=0.92, interpolation="nearest", zorder=3)

        odf = obs_map[key]
        if not odf.empty:
            ax.scatter(
                odf["x_km"], odf["y_km"], c=odf["d_excess"], cmap=cmap, vmin=vmin, vmax=vmax,
                s=26, edgecolors="black", linewidths=0.55, zorder=5, label=f"Observed ({len(odf)})",
            )
            ax.legend(loc="upper left", fontsize=8, framealpha=0.9)

        add_gauges(ax, gauges_km)
        ax.set_title(titles[key], fontsize=10.8, fontweight="bold")
        ax.set_xlabel("Easting (km, UTM 45N)", fontsize=9)
        ax.set_ylabel("Northing (km, UTM 45N)", fontsize=9)
        ax.tick_params(labelsize=8)

    cbar = fig.colorbar(im_ref, ax=axes, orientation="vertical", fraction=0.022, pad=0.02, extend="both")
    cbar.set_label("d-excess = δ²H − 8·δ¹⁸O (‰ VSMOW)", fontsize=10, fontweight="bold")
    fig.suptitle("Teesta Basin Annual Mean Deuterium Excess (d-excess, 2021–2023) vs. Field Samples", fontsize=13, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_seasonal_panel(
    grids: Dict[str, np.ndarray],
    title_main: str,
    cbar_label: str,
    cmap_name: str,
    hillshade: np.ndarray,
    extent_km: List[float],
    gauges_km: List[Tuple[str, float, float]],
    out_png: Path,
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
    norm: Optional[matplotlib.colors.Normalize] = None,
    extend: str = "neither",
    obs_df: Optional[pd.DataFrame] = None,
    obs_col: Optional[str] = None,
    bg_overlay: Optional[np.ndarray] = None,
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 11.2), constrained_layout=True)
    cmap = plt.get_cmap(cmap_name).copy()
    cmap.set_bad(alpha=0.0)

    im_ref = None
    for ax, ssn in zip(axes.flat, SEASONS):
        ax.set_facecolor("#F8FAFC")
        ax.imshow(hillshade, extent=extent_km, origin="upper", cmap="gray", alpha=0.28, vmin=0, vmax=1)
        if bg_overlay is not None:
            ax.imshow(bg_overlay, extent=extent_km, origin="upper", cmap="Greys", alpha=0.35, vmin=0, vmax=1, interpolation="nearest", zorder=2)

        if norm is not None:
            im_ref = ax.imshow(grids[ssn], extent=extent_km, origin="upper", cmap=cmap, norm=norm, interpolation="nearest", zorder=3)
        else:
            im_ref = ax.imshow(grids[ssn], extent=extent_km, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest", zorder=3)

        if obs_df is not None and not obs_df.empty and obs_col is not None:
            if "season" in obs_df.columns:
                sub = obs_df[obs_df["season"] == ssn]
            else:
                sub = obs_df
            if not sub.empty:
                if obs_col == "_marker_only":
                    ax.scatter(
                        sub["x_km"], sub["y_km"], s=24, marker="^", facecolor="#FACC15",
                        edgecolors="black", linewidths=0.6, zorder=5, label=f"Snow/Glacier Sites ({len(sub)})",
                    )
                else:
                    ax.scatter(
                        sub["x_km"], sub["y_km"], c=sub[obs_col], cmap=cmap, vmin=vmin, vmax=vmax,
                        s=28, edgecolors="black", linewidths=0.55, zorder=5, label=f"Observed ({len(sub)})",
                    )
                ax.legend(loc="upper left", fontsize=8, framealpha=0.9)

        add_gauges(ax, gauges_km)
        ax.set_title(SEASON_TITLES[ssn], fontsize=11, fontweight="bold")
        ax.set_xlabel("Easting (km, UTM 45N)", fontsize=9)
        ax.set_ylabel("Northing (km, UTM 45N)", fontsize=9)
        ax.tick_params(labelsize=8)

    cbar = fig.colorbar(im_ref, ax=axes.ravel().tolist(), orientation="vertical", fraction=0.024, pad=0.025, extend=extend)
    cbar.set_label(cbar_label, fontsize=10, fontweight="bold")
    fig.suptitle(title_main, fontsize=12.6, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_fmelt_and_age_summary(
    cfg: TeestaConfig,
    dem: np.ndarray,
    valid: np.ndarray,
    is_chn: np.ndarray,
    extent_km: List[float],
    hillshade: np.ndarray,
    gauges_km: List[Tuple[str, float, float]],
    out_png: Path,
) -> None:
    """Visualize gauge-scale and basin-compartment fMelt and Water Age from .tab and Basin*Summary.txt."""
    out_dir = cfg.outputs_dir
    df_fm = read_tab(out_dir / "fMelt_channel.tab")
    df_ac = read_tab(out_dir / "Age_channel.tab")
    df_ag = read_tab(out_dir / "Age_groundwater.tab")
    df_as1 = read_tab(out_dir / "Age_soilL1.tab")

    # Post-spin-up days >= 730 -> dates
    for df in (df_fm, df_ac, df_ag, df_as1):
        df["date"] = pd.Timestamp(cfg.start_date) + pd.to_timedelta(df["ReportTime"] - 1, unit="D")

    fm_sub = df_fm[df_fm["ReportTime"] >= 730]
    ac_sub = df_ac[df_ac["ReportTime"] >= 730]
    ag_sub = df_ag[df_ag["ReportTime"] >= 730]
    as1_sub = df_as1[df_as1["ReportTime"] >= 730]

    bfm = pd.read_csv(out_dir / "BasinfMeltSummary.txt", sep="\t").iloc[729:]
    bage = pd.read_csv(out_dir / "BasinAgeSummary.txt", sep="\t").iloc[729:]

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.2), constrained_layout=True)

    # (a) Basin gauge map with mean 2021-2023 fMelt & Age annotations
    ax = axes[0, 0]
    dem_masked = np.where(valid, dem, np.nan)
    cmap_dem = plt.get_cmap("terrain").copy()
    cmap_dem.set_bad(alpha=0.0)
    ax.set_facecolor("#F8FAFC")
    ax.imshow(hillshade, extent=extent_km, origin="upper", cmap="gray", alpha=0.45, vmin=0, vmax=1)
    ax.imshow(dem_masked, extent=extent_km, origin="upper", cmap=cmap_dem, alpha=0.55, vmin=140, vmax=8000)
    chn_overlay = np.where(is_chn, 1.0, np.nan)
    ax.imshow(chn_overlay, extent=extent_km, origin="upper", cmap="Blues", vmin=0, vmax=1.3, interpolation="nearest")

    gauge_stats = {
        "Chungthang": ("point# 3", 22.0, 26.0),
        "Singtam": ("point# 2", -34.0, 8.0),
        "Sevoke": ("point# 1", 18.0, 24.0),
    }
    for gn, gx, gy in gauges_km:
        col, dx, dy = gauge_stats[gn]
        fm_m = 100.0 * fm_sub[col].mean()
        ac_m = ac_sub[col].mean()
        ag_m = ag_sub[col].mean()
        ax.plot(gx, gy, "D", color="#DC2626", markersize=6.5, markeredgecolor="black", zorder=6)
        ax.annotate(
            f"{gn}\nfMelt: {fm_m:.1f}%\nAge ch/GW: {ac_m:.0f} / {ag_m:.0f} d",
            xy=(gx, gy), xytext=(gx + dx * 0.45, gy + dy * 0.35),
            fontsize=8, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#334155", alpha=0.94),
            arrowprops=dict(arrowstyle="->", color="#1E293B", lw=1.0),
            zorder=8,
        )
    ax.set_xlim(extent_km[0] - 4, extent_km[1] + 22)
    ax.set_ylim(extent_km[2] - 14, extent_km[3] + 2)
    ax.text(
        0.02, 0.015,
        "Note: Spatial grids (Rep_fMelt_*, Rep_Age_*) were OFF (0) in configTrck.ini;\nplot shows exact gauge .tab time series & basin summaries.",
        transform=ax.transAxes, va="bottom", ha="left", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF3C7", edgecolor="#D97706", alpha=0.95),
        zorder=9,
    )
    ax.set_title("(a) Gauge Locations: 2021–2023 Mean fMelt & Water Age", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Easting (km, UTM 45N)", fontsize=9)
    ax.set_ylabel("Northing (km, UTM 45N)", fontsize=9)

    # (b) Daily fMelt_channel time series (2021-2023)
    ax = axes[0, 1]
    palette = {"point# 3": ("Chungthang (Upper)", "#2563EB"), "point# 2": ("Singtam (Mid)", "#16A34A"), "point# 1": ("Sevoke (Outlet)", "#DC2626")}
    for col, (lbl, c) in palette.items():
        ax.plot(fm_sub["date"], 100.0 * fm_sub[col], color=c, lw=1.2, alpha=0.9, label=f"{lbl} (mean {100*fm_sub[col].mean():.1f}%)")
    ax.xaxis.set_major_locator(mdates.MonthLocator(interval=6))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Snowmelt Fraction in Channel, fMelt (%)", fontsize=9.5, fontweight="bold")
    ax.set_title("(b) Daily Channel Snowmelt Fraction Across Nested Gauges", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.2, framealpha=0.92)

    # (c) Daily Water Age time series (channel + GW)
    ax = axes[1, 0]
    for col, (lbl, c) in palette.items():
        ax.plot(ac_sub["date"], ac_sub[col], color=c, lw=1.1, alpha=0.9, label=f"Channel {lbl.split()[0]} (mean {ac_sub[col].mean():.0f} d)")
    ax.plot(ag_sub["date"], ag_sub["point# 1"], "--", color="#7C3AED", lw=1.6, label=f"GW at Sevoke (mean {ag_sub['point# 1'].mean():.0f} d)")
    ax.plot(ag_sub["date"], ag_sub["point# 3"], ":", color="#0891B2", lw=1.6, label=f"GW at Chungthang (mean {ag_sub['point# 3'].mean():.0f} d)")
    ax.xaxis.set_major_locator(mdates.MonthLocator(interval=6))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.set_ylabel("Mean Water Age (days)", fontsize=9.5, fontweight="bold")
    ax.set_title("(c) Daily Water Age Evolution (Channel vs. Groundwater)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    # (d) Basin-wide compartment means (2021-2023)
    ax = axes[1, 1]
    comps = ["Snpack", "SoilL3", "GrndW", "GW3toCh", "Surface", "SoilL2", "SoilL1", "EvapT", "SrftoCh"]
    age_vals = [bage[c].mean() for c in comps]
    fm_vals = [100.0 * bfm[c].mean() for c in comps]
    y = np.arange(len(comps))

    bars_age = ax.barh(y - 0.18, age_vals, height=0.35, color="#0284C7", edgecolor="black", linewidth=0.5, label="Mean Water Age (days)")
    ax2 = ax.twiny()
    bars_fm = ax2.barh(y + 0.18, fm_vals, height=0.35, color="#F59E0B", edgecolor="black", linewidth=0.5, label="Mean fMelt (%)")

    ax.set_yticks(y)
    ax.set_yticklabels(comps, fontsize=9, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Basin Compartment Mean Water Age (days)", fontsize=9, fontweight="bold", color="#0369A1")
    ax2.set_xlabel("Basin Compartment Mean Snowmelt Fraction, fMelt (%)", fontsize=9, fontweight="bold", color="#B45309")
    ax.grid(True, axis="x", linestyle=":", alpha=0.45)
    ax.set_title("(d) Basin Compartment Mean Age & fMelt (2021–2023)", fontsize=10.5, fontweight="bold", pad=14)

    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="lower right", fontsize=8, framealpha=0.92)

    fig.suptitle("Teesta Basin Snowmelt Fraction (fMelt) & Water Age: Gauges and Basin Compartments (2021–2023)", fontsize=13, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def run(cfg: TeestaConfig) -> None:
    maps_dir = cfg.base_dir / "maps"
    tif_dir = maps_dir / "geotiff"
    maps_dir.mkdir(parents=True, exist_ok=True)
    tif_dir.mkdir(parents=True, exist_ok=True)

    dem, valid, is_chn, transform, crs, extent_km, hillshade, gauges_km, obs_df = base_map_context(cfg)

    # 1. d-excess from post-spin-up d18O & d2H GeoTIFFs
    dex_grids: Dict[str, np.ndarray] = {}
    dex_chn_ssn: Dict[str, np.ndarray] = {}
    for comp, f18, f2, mask in [
        ("Channel", "del18O_channel_annual.tif", "del2H_channel_annual.tif", is_chn),
        ("Groundwater", "del18O_groundwater_annual.tif", "del2H_groundwater_annual.tif", valid),
        ("Snowpack", "del18O_snowpack_annual.tif", "del2H_snowpack_annual.tif", valid),
    ]:
        a18 = load_geotiff(tif_dir / f18, valid)
        a2 = load_geotiff(tif_dir / f2, valid)
        dex = np.where(mask & np.isfinite(a18) & np.isfinite(a2), a2 - 8.0 * a18, np.nan)
        dex_grids[comp] = dex
        export_geotiff(dex, tif_dir / f"d_excess_{comp.lower()}_annual.tif", transform, crs)

    for ssn in SEASONS:
        a18 = load_geotiff(tif_dir / f"del18O_channel_{ssn}.tif", valid)
        a2 = load_geotiff(tif_dir / f"del2H_channel_{ssn}.tif", valid)
        dex_s = np.where(is_chn & np.isfinite(a18) & np.isfinite(a2), a2 - 8.0 * a18, np.nan)
        dex_chn_ssn[ssn] = dex_s
        export_geotiff(dex_s, tif_dir / f"d_excess_channel_{ssn}.tif", transform, crs)

    plot_d_excess_compartments(dex_grids, obs_df, hillshade, extent_km, gauges_km, maps_dir / "d_excess_compartments_annual.png")

    sr_obs = obs_df[obs_df["water_class"].isin({"Stream", "River"})]
    plot_seasonal_panel(
        dex_chn_ssn,
        f"Teesta Stream-Masked Seasonal Deuterium Excess ({is_chn.sum():,} channel cells, 2021–2023)",
        "d-excess = δ²H − 8·δ¹⁸O (‰ VSMOW)",
        "RdYlBu",
        hillshade, extent_km, gauges_km,
        maps_dir / "d_excess_streams_seasonal.png",
        vmin=8.0, vmax=22.0, extend="both", obs_df=sr_obs, obs_col="d_excess",
    )

    # 2. SWE & Snowmelt spatial maps (m -> mm, m/s -> mm/d)
    swe_ann_m, swe_ssn_m = load_series_means(cfg.outputs_dir, "SWE0000", valid, cfg.start_date)
    melt_ann_ms, melt_ssn_ms = load_series_means(cfg.outputs_dir, "Melt000", valid, cfg.start_date)

    swe_ann_mm = np.where(swe_ann_m > 0.005, swe_ann_m * 1000.0, np.nan)
    export_geotiff(swe_ann_mm, tif_dir / "SWE_annual_mm.tif", transform, crs)
    swe_ssn_mm = {}
    for ssn in SEASONS:
        arr = np.where(swe_ssn_m[ssn] > 0.005, swe_ssn_m[ssn] * 1000.0, np.nan)
        swe_ssn_mm[ssn] = arr
        export_geotiff(arr, tif_dir / f"SWE_{ssn}_mm.tif", transform, crs)

    snow_obs = obs_df[obs_df["water_class"].isin({"Snow", "Glacier"})]
    plot_seasonal_panel(
        swe_ssn_mm,
        "Teesta Basin Seasonal Snow Water Equivalent (SWE > 5 mm, 2021–2023)",
        "Snow Water Equivalent (mm)",
        "YlGnBu",
        hillshade, extent_km, gauges_km,
        maps_dir / "SWE_seasonal.png",
        vmin=0.0, vmax=4500.0, extend="max", obs_df=snow_obs, obs_col="_marker_only",
    )

    melt_ann_mmd = np.where(melt_ann_ms * 86400.0 * 1000.0 > 0.01, melt_ann_ms * 86400.0 * 1000.0, np.nan)
    export_geotiff(melt_ann_mmd, tif_dir / "snowmelt_annual_mmd.tif", transform, crs)
    melt_ssn_mmd = {}
    for ssn in SEASONS:
        arr = np.where(melt_ssn_ms[ssn] * 86400.0 * 1000.0 > 0.01, melt_ssn_ms[ssn] * 86400.0 * 1000.0, np.nan)
        melt_ssn_mmd[ssn] = arr
        export_geotiff(arr, tif_dir / f"snowmelt_{ssn}_mmd.tif", transform, crs)

    plot_seasonal_panel(
        melt_ssn_mmd,
        "Teesta Basin Seasonal Snowmelt Flux (> 0.01 mm d⁻¹, 2021–2023)",
        "Snowmelt Rate (mm d⁻¹)",
        "magma_r",
        hillshade, extent_km, gauges_km,
        maps_dir / "snowmelt_seasonal.png",
        vmin=0.0, vmax=11.0, extend="max",
    )

    # 3. Discharge Q (stream-masked chanwidth > 0 on LogNorm)
    q_ann, q_ssn = load_series_means(cfg.outputs_dir, "Q000000", valid, cfg.start_date)
    q_ann_chn = np.where(is_chn, q_ann, np.nan)
    export_geotiff(q_ann_chn, tif_dir / "Q_channel_annual_m3s.tif", transform, crs)

    q_ssn_plot = {}
    for ssn in SEASONS:
        raw_chn = np.where(is_chn, q_ssn[ssn], np.nan)
        export_geotiff(raw_chn, tif_dir / f"Q_channel_{ssn}_m3s.tif", transform, crs)
        # Mask dry/zero-flow channels separately in light gray, color flows >= 1e-3 m3/s on log scale
        q_ssn_plot[ssn] = np.where(is_chn & (q_ssn[ssn] >= 1e-3), q_ssn[ssn], np.nan)

    dry_chn_bg = np.where(is_chn, 0.55, np.nan)
    plot_seasonal_panel(
        q_ssn_plot,
        "Teesta Stream-Masked Seasonal Channel Discharge (Q ≥ 0.001 m³ s⁻¹, 2021–2023; gray = near-dry)",
        "Stream Discharge Q (m³ s⁻¹, log scale)",
        "plasma",
        hillshade, extent_km, gauges_km,
        maps_dir / "discharge_streams_seasonal.png",
        norm=LogNorm(vmin=1e-3, vmax=600.0), extend="max", bg_overlay=dry_chn_bg,
    )

    # 4. fMelt & Water Age gauge + basin summary
    plot_fmelt_and_age_summary(cfg, dem, valid, is_chn, extent_km, hillshade, gauges_km, maps_dir / "fMelt_and_water_age_summary.png")

    print(f"[done] Generated 6 new PNG figures and GeoTIFFs in {maps_dir}")


if __name__ == "__main__":
    run(TeestaConfig())
