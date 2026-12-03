"""
Generate stream-masked channel isotope maps, 1:1 simulated-vs-observed
correspondence plots, and multi-diagnostic isotope validation figures.

Outputs in teesta_model/maps/:
  - del18O_streams_seasonal.png        (chanwidth > 0 masked streams + obs)
  - del2H_streams_seasonal.png         (chanwidth > 0 masked streams + obs)
  - isotope_1to1_correspondence.png    (1:1 plots for channels & all compartments)
  - isotope_alternative_diagnostics.png (elevation lapse, residuals, LMWL, seasonality)
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from scipy.ndimage import distance_transform_edt

from config_teesta_prep import TeestaConfig
from utils import read_domain_grid

SEASONS = ["Winter", "Spring", "Monsoon", "Post_monsoon"]
SEASON_COLORS = {
    "Winter": "#2563EB",
    "Spring": "#16A34A",
    "Monsoon": "#EA580C",
    "Post_monsoon": "#7C3AED",
}
SEASON_LABELS = {
    "Winter": "Winter (DJF)",
    "Spring": "Spring (MAM)",
    "Monsoon": "Monsoon (JJAS)",
    "Post_monsoon": "Post-monsoon (ON)",
}


def calc_metrics(obs: np.ndarray, sim: np.ndarray) -> Dict[str, float]:
    """Compute paired goodness-of-fit statistics (Bias, RMSE, MAE, r, R2, KGE, NSE)."""
    v = np.isfinite(obs) & np.isfinite(sim)
    o = obs[v]
    s = sim[v]
    n = len(o)
    if n < 2:
        return {"n": float(n)}
    r = float(np.corrcoef(o, s)[0, 1])
    alpha = float(s.std(ddof=1) / max(o.std(ddof=1), 1e-12))
    beta = float(s.mean() / o.mean()) if abs(o.mean()) > 1e-12 else np.nan
    kge = float(1.0 - np.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2))
    nse = float(1.0 - np.sum((s - o) ** 2) / max(np.sum((o - o.mean()) ** 2), 1e-12))
    slope, intercept = np.polyfit(o, s, 1)
    err = s - o
    return {
        "n": float(n),
        "obs_mean": float(o.mean()),
        "sim_mean": float(s.mean()),
        "bias": float(err.mean()),
        "rmse": float(np.sqrt(np.mean(err ** 2))),
        "mae": float(np.mean(np.abs(err))),
        "r": r,
        "r2": r ** 2,
        "kge": kge,
        "nse": nse,
        "slope": float(slope),
        "intercept": float(intercept),
    }


def format_stats_box(st: Dict[str, float], unit: str = "‰") -> str:
    return (
        f"n = {int(st['n'])}\n"
        f"Bias = {st['bias']:+.2f} {unit}\n"
        f"RMSE = {st['rmse']:.2f} {unit}\n"
        f"r = {st['r']:.2f}  (R² = {st['r2']:.2f})\n"
        f"KGE = {st['kge']:+.2f}  NSE = {st['nse']:+.2f}\n"
        f"Fit: y = {st['slope']:.2f}x {st['intercept']:+.2f}"
    )


def prepare_paired_dataframe(cfg: TeestaConfig) -> Tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray, rasterio.Affine, str]:
    """Load DEM/channel geometry and pair in-basin observations with post-spin-up GeoTIFFs."""
    dem, valid, transform, crs = read_domain_grid(cfg.spatial_dir / "DEM.map")
    with rasterio.open(cfg.spatial_dir / "chanwidth.map") as ds:
        cw = ds.read(1)
        cw_nd = ds.nodata
    is_chn = valid & (cw != cw_nd) & (cw > 0)

    df = pd.read_csv(cfg.validation_dir / "sikkim_all_observations.csv")
    df = df[df["in_basin"] == True].copy()

    to_utm = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    xs, ys = to_utm.transform(df["lon"].values, df["lat"].values)
    df["x_km"] = np.asarray(xs) / 1000.0
    df["y_km"] = np.asarray(ys) / 1000.0

    rows = df["row"].astype(int).values
    cols = df["col"].astype(int).values
    df["on_chn"] = is_chn[rows, cols]

    dist_pix, (nr, nc) = distance_transform_edt(~is_chn, return_indices=True)
    df["dist_m"] = dist_pix[rows, cols] * float(abs(transform.a))
    df["near_row"] = nr[rows, cols]
    df["near_col"] = nc[rows, cols]

    tif_dir = cfg.base_dir / "maps" / "geotiff"
    for iso in ("d18O", "d2H"):
        sim = np.full(len(df), np.nan)
        sim_near = np.full(len(df), np.nan)

        m_sr = df["water_class"].isin({"Stream", "River"}).values
        for ssn in df.loc[m_sr, "season"].dropna().unique():
            ms = m_sr & (df["season"].values == ssn)
            with rasterio.open(tif_dir / f"del{iso[1:]}_channel_{ssn}.tif") as ds:
                arr = ds.read(1)
                sim[ms] = arr[rows[ms], cols[ms]]
                sim_near[ms] = arr[df["near_row"].values[ms], df["near_col"].values[ms]]

        m_gw = df["water_class"].isin({"Groundwater", "Hot Spring"}).values
        with rasterio.open(tif_dir / f"del{iso[1:]}_groundwater_annual.tif") as ds:
            arr = ds.read(1)
            sim[m_gw] = arr[rows[m_gw], cols[m_gw]]

        m_sn = df["water_class"].isin({"Snow", "Glacier"}).values
        with rasterio.open(tif_dir / f"del{iso[1:]}_snowpack_annual.tif") as ds:
            arr = ds.read(1)
            sim[m_sn] = arr[rows[m_sn], cols[m_sn]]

        df[f"sim_{iso}"] = np.where(np.abs(sim) < 500.0, sim, np.nan)
        df[f"sim_near_{iso}"] = np.where(np.abs(sim_near) < 500.0, sim_near, np.nan)

    df["obs_dex"] = df["d2H"] - 8.0 * df["d18O"]
    df["sim_dex"] = df["sim_d2H"] - 8.0 * df["sim_d18O"]
    return df, dem, valid, is_chn, transform, crs


def plot_stream_masked_seasonal(
    iso: str,
    iso_label: str,
    df: pd.DataFrame,
    dem: np.ndarray,
    valid: np.ndarray,
    is_chn: np.ndarray,
    transform,
    crs: str,
    cfg: TeestaConfig,
    out_png: Path,
) -> None:
    """Plot ONLY chanwidth > 0 dynamic stream cells over subtle DEM hillshade + observations."""
    nrows, ncols = dem.shape
    extent_km = [
        transform.c / 1000.0,
        (transform.c + ncols * abs(transform.a)) / 1000.0,
        (transform.f - nrows * abs(transform.e)) / 1000.0,
        transform.f / 1000.0,
    ]

    dem_clean = np.where(valid, dem, np.nanmedian(dem[valid]))
    hs = LightSource(azdeg=315, altdeg=45).hillshade(dem_clean, vert_exag=2.0, dx=500.0, dy=500.0)
    hs = np.where(valid, hs, np.nan)

    tif_dir = cfg.base_dir / "maps" / "geotiff"
    chn_grids: Dict[str, np.ndarray] = {}
    all_chn_vals = []
    for ssn in SEASONS:
        with rasterio.open(tif_dir / f"del{iso[1:]}_channel_{ssn}.tif") as ds:
            arr = ds.read(1).astype(np.float32)
        masked = np.where(is_chn & (np.abs(arr) < 500.0), arr, np.nan)
        chn_grids[ssn] = masked
        all_chn_vals.append(masked[np.isfinite(masked)])

    sub_sr = df[df["water_class"].isin({"Stream", "River"})].copy()
    vcat = np.concatenate(all_chn_vals + [sub_sr[iso].dropna().values])
    vmin, vmax = float(np.percentile(vcat, 2)), float(np.percentile(vcat, 98))

    to_utm = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    gauges = [("Sevoke", *to_utm.transform(cfg.outlet_lon, cfg.outlet_lat))]
    for _, (gn, glat, glon) in cfg.extra_gauges.items():
        gauges.append((gn, *to_utm.transform(glon, glat)))
    gauges_km = [(gn, gx / 1000.0, gy / 1000.0) for gn, gx, gy in gauges]

    fig, axes = plt.subplots(2, 2, figsize=(11.6, 11.2), constrained_layout=True)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(alpha=0.0)

    im_ref = None
    for ax, ssn in zip(axes.flat, SEASONS):
        ax.set_facecolor("#F8FAFC")
        ax.imshow(hs, extent=extent_km, origin="upper", cmap="gray", alpha=0.28, vmin=0, vmax=1)
        im_ref = ax.imshow(chn_grids[ssn], extent=extent_km, origin="upper", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest", zorder=3)

        sub = sub_sr[sub_sr["season"] == ssn]
        on_m = sub["on_chn"].values
        if on_m.any():
            ax.scatter(
                sub.loc[on_m, "x_km"], sub.loc[on_m, "y_km"],
                c=sub.loc[on_m, iso], cmap=cmap, vmin=vmin, vmax=vmax,
                s=34, marker="o", edgecolors="black", linewidths=0.75, zorder=5,
                label=f"On-channel obs ({on_m.sum()})",
            )
        if (~on_m).any():
            ax.scatter(
                sub.loc[~on_m, "x_km"], sub.loc[~on_m, "y_km"],
                c=sub.loc[~on_m, iso], cmap=cmap, vmin=vmin, vmax=vmax,
                s=24, marker="^", edgecolors="white", linewidths=0.65, alpha=0.92, zorder=4,
                label=f"Headwater obs <25 km² ({(~on_m).sum()})",
            )
        ax.legend(loc="upper left", fontsize=8, framealpha=0.9)

        for gn, gx, gy in gauges_km:
            ax.plot(gx, gy, "D", color="#DC2626", markersize=5.5, markeredgecolor="black", markeredgewidth=0.6, zorder=6)
            ax.text(gx + 1.5, gy, gn, fontsize=7.5, fontweight="bold", color="#111827", zorder=7)

        ax.set_title(f"{SEASON_LABELS[ssn]}", fontsize=11, fontweight="bold")
        ax.set_xlabel("Easting (km, UTM 45N)", fontsize=9)
        ax.set_ylabel("Northing (km, UTM 45N)", fontsize=9)
        ax.tick_params(labelsize=8)

    cbar = fig.colorbar(im_ref, ax=axes.ravel().tolist(), orientation="vertical", fraction=0.024, pad=0.025)
    cbar.set_label(f"{iso_label} (‰ VSMOW)", fontsize=10, fontweight="bold")
    fig.suptitle(
        f"Teesta Stream-Masked Simulated {iso_label} ({is_chn.sum():,} channel cells, 2021–2023) vs. Field Samples",
        fontsize=12.5, fontweight="bold",
    )
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_1to1_correspondence(df: pd.DataFrame, out_png: Path) -> None:
    """Create 2x2 1:1 correspondence figure for dynamic channels and all compartments."""
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 11.0), constrained_layout=True)

    sub_sr = df[df["water_class"].isin({"Stream", "River"})].copy()
    on_chn = sub_sr[sub_sr["on_chn"]].copy()
    snapped = sub_sr[(~sub_sr["on_chn"]) & (sub_sr["dist_m"] <= 1500.0)].copy()

    # Row 1: Stream+River 1:1 (d18O and d2H), colored by season
    configs_row1 = [
        (axes[0, 0], "d18O", "sim_d18O", "sim_near_d18O", "δ¹⁸O (‰ VSMOW)", 2.0, "(a) Stream / River δ¹⁸O — Dynamic Channel vs. Snapped Headwaters"),
        (axes[0, 1], "d2H", "sim_d2H", "sim_near_d2H", "δ²H (‰ VSMOW)", 15.0, "(b) Stream / River δ²H — Dynamic Channel vs. Snapped Headwaters"),
    ]
    for ax, iso, col_exact, col_near, lbl, tol, title in configs_row1:
        x_on = on_chn[iso].values
        y_on = on_chn[col_exact].values
        x_sn = snapped[iso].values
        y_sn = snapped[col_near].values

        all_v = np.concatenate([x_on, y_on, x_sn, y_sn])
        all_v = all_v[np.isfinite(all_v)]
        lo, hi = float(np.min(all_v)), float(np.max(all_v))
        pad = 0.08 * (hi - lo)
        lim = [lo - pad, hi + pad]

        # Tolerance band & 1:1 line
        xx = np.linspace(lim[0], lim[1], 100)
        ax.fill_between(xx, xx - tol, xx + tol, color="#E2E8F0", alpha=0.65, label=f"±{tol:g} ‰ band", zorder=1)
        ax.plot(xx, xx, "--", color="#111827", linewidth=1.3, label="1:1 Perfect Fit", zorder=2)

        # Snapped off-channel tributaries (hollow triangles)
        ax.scatter(
            x_sn, y_sn, facecolors="none", edgecolors="#64748B", marker="^",
            s=26, linewidths=0.85, alpha=0.75, zorder=3,
            label=f"Headwaters snapped ≤1.5 km (n={np.isfinite(y_sn).sum()})",
        )

        # On-channel points colored by season
        for ssn in SEASONS:
            ms = on_chn["season"] == ssn
            if ms.any():
                ax.scatter(
                    on_chn.loc[ms, iso], on_chn.loc[ms, col_exact],
                    c=SEASON_COLORS[ssn], marker="o", s=34, edgecolors="black", linewidths=0.55, alpha=0.88, zorder=4,
                    label=f"On-channel {SEASON_LABELS[ssn]} ({ms.sum()})",
                )

        st_on = calc_metrics(x_on, y_on)
        ax.plot(xx, st_on["slope"] * xx + st_on["intercept"], "-", color="#B91C1C", linewidth=1.5, zorder=5, label="On-channel OLS fit")

        ax.text(
            0.03, 0.97, "Dynamic On-Channel:\n" + format_stats_box(st_on),
            transform=ax.transAxes, va="top", ha="left", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#94A3B8", alpha=0.92),
            zorder=6,
        )
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_aspect("equal", adjustable="box")
        ax.grid(True, linestyle=":", alpha=0.45)
        ax.set_xlabel(f"Observed {lbl}", fontsize=10, fontweight="bold")
        ax.set_ylabel(f"Simulated {lbl}", fontsize=10, fontweight="bold")
        ax.set_title(title, fontsize=10.2, fontweight="bold")
        ax.legend(loc="lower right", fontsize=7.3, framealpha=0.9)

    # Row 2: All compartments 1:1 comparison (d18O and d2H)
    gw = df[df["water_class"].isin({"Groundwater", "Hot Spring"})].copy()
    snow = df[df["water_class"].isin({"Snow", "Glacier"})].copy()

    configs_row2 = [
        (axes[1, 0], "d18O", "sim_d18O", "δ¹⁸O (‰ VSMOW)", 2.0, "(c) All Water Compartments — δ¹⁸O 1:1 Correspondence"),
        (axes[1, 1], "d2H", "sim_d2H", "δ²H (‰ VSMOW)", 15.0, "(d) All Water Compartments — δ²H 1:1 Correspondence"),
    ]
    for ax, iso, col_sim, lbl, tol, title in configs_row2:
        pts = [on_chn[iso].values, on_chn[col_sim].values, gw[iso].values, gw[col_sim].values, snow[iso].values, snow[col_sim].values]
        vcat = np.concatenate([p[np.isfinite(p)] for p in pts])
        lo, hi = float(np.min(vcat)), float(np.max(vcat))
        pad = 0.08 * (hi - lo)
        lim = [lo - pad, hi + pad]

        xx = np.linspace(lim[0], lim[1], 100)
        ax.fill_between(xx, xx - tol, xx + tol, color="#E2E8F0", alpha=0.6, zorder=1)
        ax.plot(xx, xx, "--", color="#111827", linewidth=1.3, label="1:1 Line", zorder=2)

        ax.scatter(on_chn[iso], on_chn[col_sim], c="#0284C7", marker="o", s=30, edgecolors="black", linewidths=0.45, alpha=0.82, zorder=3, label=f"On-channel Streams (n={len(on_chn)})")
        ax.scatter(gw[iso], gw[col_sim], c="#16A34A", marker="D", s=44, edgecolors="black", linewidths=0.7, alpha=0.92, zorder=4, label=f"Groundwater + Hot Spring (n={len(gw)})")
        ax.scatter(snow[iso], snow[col_sim], c="#DC2626", marker="^", s=46, edgecolors="black", linewidths=0.7, alpha=0.92, zorder=5, label=f"Snow + Glacier (n={len(snow)})")

        st_gw = calc_metrics(gw[iso].values, gw[col_sim].values)
        st_sn = calc_metrics(snow[iso].values, snow[col_sim].values)
        summary_txt = (
            f"GW+Spring (n={int(st_gw['n'])}): Bias={st_gw['bias']:+.2f}, RMSE={st_gw['rmse']:.2f}, r={st_gw['r']:.2f}\n"
            f"Snow+Glacier (n={int(st_sn['n'])}): Bias={st_sn['bias']:+.2f}, RMSE={st_sn['rmse']:.2f}, r={st_sn['r']:.2f}"
        )
        ax.text(
            0.03, 0.97, summary_txt,
            transform=ax.transAxes, va="top", ha="left", fontsize=8.0,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#94A3B8", alpha=0.92),
            zorder=6,
        )
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_aspect("equal", adjustable="box")
        ax.grid(True, linestyle=":", alpha=0.45)
        ax.set_xlabel(f"Observed {lbl}", fontsize=10, fontweight="bold")
        ax.set_ylabel(f"Simulated {lbl}", fontsize=10, fontweight="bold")
        ax.set_title(title, fontsize=10.2, fontweight="bold")
        ax.legend(loc="lower right", fontsize=8.0, framealpha=0.9)

    fig.suptitle("Teesta Basin EcH₂O-iso Simulated vs. Observed 1:1 Correspondence (2021–2023)", fontsize=13.5, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_alternative_diagnostics(df: pd.DataFrame, out_png: Path) -> None:
    """Create 2x2 complementary diagnostics: altitude lapse, error vs elevation, dual-isotope space, seasonal boxplots."""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 10.6), constrained_layout=True)

    on_chn = df[df["water_class"].isin({"Stream", "River"}) & df["on_chn"]].copy()
    gw = df[df["water_class"].isin({"Groundwater", "Hot Spring"})].copy()
    snow = df[df["water_class"].isin({"Snow", "Glacier"})].copy()

    # (a) Altitudinal lapse profile (d18O vs DEM elevation)
    ax = axes[0, 0]
    ax.scatter(on_chn["dem_elev_m"], on_chn["d18O"], c="#64748B", alpha=0.48, s=26, marker="o", label="Observed On-channel Stream/River")
    ax.scatter(on_chn["dem_elev_m"], on_chn["sim_d18O"], c="#0284C7", alpha=0.72, s=28, marker="o", edgecolors="black", linewidths=0.4, label="Simulated On-channel (2021–2023)")

    ez = np.linspace(on_chn["dem_elev_m"].min(), on_chn["dem_elev_m"].max(), 100)
    m_o, b_o = np.polyfit(on_chn["dem_elev_m"], on_chn["d18O"], 1)
    m_s, b_s = np.polyfit(on_chn["dem_elev_m"], on_chn["sim_d18O"], 1)
    ax.plot(ez, m_o * ez + b_o, "--", color="#1E293B", linewidth=1.8, label=f"Obs lapse: {m_o * 1000:.2f} ‰/km")
    ax.plot(ez, m_s * ez + b_s, "-", color="#0369A1", linewidth=2.0, label=f"Sim lapse: {m_s * 1000:.2f} ‰/km")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.set_xlabel("DEM Elevation (m a.s.l.)", fontsize=10, fontweight="bold")
    ax.set_ylabel("Channel δ¹⁸O (‰ VSMOW)", fontsize=10, fontweight="bold")
    ax.set_title("(a) Orographic Isotope Lapse Profile (Streams)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    # (b) Residuals (Sim - Obs d18O) vs Elevation across compartments
    ax = axes[0, 1]
    res_chn = on_chn["sim_d18O"] - on_chn["d18O"]
    res_gw = gw["sim_d18O"] - gw["d18O"]
    res_sn = snow["sim_d18O"] - snow["d18O"]

    ax.axhspan(-2.0, 2.0, color="#E2E8F0", alpha=0.65, label="±2 ‰ target zone")
    ax.axhline(0.0, color="#111827", linestyle="--", linewidth=1.3)
    ax.scatter(on_chn["dem_elev_m"], res_chn, c="#0284C7", marker="o", s=28, alpha=0.75, edgecolors="black", linewidths=0.4, label=f"On-channel (mean {res_chn.mean():+.2f} ‰)")
    ax.scatter(gw["dem_elev_m"], res_gw, c="#16A34A", marker="D", s=40, alpha=0.9, edgecolors="black", linewidths=0.6, label=f"Groundwater (mean {res_gw.mean():+.2f} ‰)")
    ax.scatter(snow["dem_elev_m"], res_sn, c="#DC2626", marker="^", s=44, alpha=0.9, edgecolors="black", linewidths=0.6, label=f"Snow/Glacier (mean {res_sn.mean():+.2f} ‰)")

    # Elevation-binned median trend for streams
    bins = np.linspace(300, 4800, 7)
    b_mid, b_med = [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        mb = (on_chn["dem_elev_m"] >= lo) & (on_chn["dem_elev_m"] < hi)
        if mb.sum() >= 3:
            b_mid.append(0.5 * (lo + hi))
            b_med.append(float(np.median(res_chn[mb])))
    if b_mid:
        ax.plot(b_mid, b_med, "-o", color="#1E3A8A", linewidth=2.0, markersize=5, label="Stream binned median bias")

    ax.grid(True, linestyle=":", alpha=0.45)
    ax.set_xlabel("DEM Elevation (m a.s.l.)", fontsize=10, fontweight="bold")
    ax.set_ylabel("Model Error: Sim − Obs δ¹⁸O (‰)", fontsize=10, fontweight="bold")
    ax.set_title("(b) Error Structure vs. Elevation & Compartment", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    # (c) Dual-isotope co-variation (d2H vs d18O space) & d-excess
    ax = axes[1, 0]
    x_grid = np.linspace(min(on_chn["d18O"].min(), on_chn["sim_d18O"].min()) - 1, max(on_chn["d18O"].max(), on_chn["sim_d18O"].max()) + 1, 100)
    ax.plot(x_grid, 8.0 * x_grid + 10.0, ":", color="#475569", linewidth=1.6, label="GMWL: δ²H = 8 δ¹⁸O + 10")
    ax.plot(x_grid, 8.222 * x_grid + 20.708, "--", color="#B45309", linewidth=1.6, label="Sikkim LMWL: δ²H = 8.22 δ¹⁸O + 20.71")
    ax.scatter(on_chn["d18O"], on_chn["d2H"], c="#64748B", alpha=0.50, s=26, label=f"Observed Streams (d-ex: {on_chn['obs_dex'].mean():.1f}±{on_chn['obs_dex'].std():.1f} ‰)")
    ax.scatter(on_chn["sim_d18O"], on_chn["sim_d2H"], c="#0284C7", alpha=0.75, s=26, edgecolors="black", linewidths=0.4, label=f"Simulated Streams (d-ex: {on_chn['sim_dex'].mean():.1f}±{on_chn['sim_dex'].std():.1f} ‰)")

    sl_o, ic_o = np.polyfit(on_chn["d18O"], on_chn["d2H"], 1)
    sl_s, ic_s = np.polyfit(on_chn["sim_d18O"], on_chn["sim_d2H"], 1)
    ax.text(
        0.03, 0.97,
        f"Obs Line: δ²H = {sl_o:.2f} δ¹⁸O {ic_o:+.2f}\nSim Line: δ²H = {sl_s:.2f} δ¹⁸O {ic_s:+.2f}",
        transform=ax.transAxes, va="top", ha="left", fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#94A3B8", alpha=0.92),
    )
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.set_xlabel("δ¹⁸O (‰ VSMOW)", fontsize=10, fontweight="bold")
    ax.set_ylabel("δ²H (‰ VSMOW)", fontsize=10, fontweight="bold")
    ax.set_title("(c) Dual-Isotope Co-Evolution & Meteoric Water Lines", fontsize=10.5, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    # (d) Seasonal distributions (Observed vs Simulated d18O grouped boxplots)
    ax = axes[1, 1]
    pos_obs, pos_sim, data_obs, data_sim, tick_pos, tick_lbl = [], [], [], [], [], []
    for idx, ssn in enumerate(SEASONS):
        sub_s = on_chn[on_chn["season"] == ssn]
        c_pos = idx * 2.4 + 1.0
        pos_obs.append(c_pos - 0.38)
        pos_sim.append(c_pos + 0.38)
        data_obs.append(sub_s["d18O"].dropna().values)
        data_sim.append(sub_s["sim_d18O"].dropna().values)
        tick_pos.append(c_pos)
        tick_lbl.append(f"{ssn.replace('_', '-')}\n(n={len(sub_s)})")

    bp_o = ax.boxplot(data_obs, positions=pos_obs, widths=0.62, patch_artist=True, showfliers=True, flierprops=dict(marker="o", markersize=3, alpha=0.45))
    bp_s = ax.boxplot(data_sim, positions=pos_sim, widths=0.62, patch_artist=True, showfliers=True, flierprops=dict(marker="o", markersize=3, alpha=0.45))
    for patch in bp_o["boxes"]:
        patch.set_facecolor("#CBD5E1")
        patch.set_edgecolor("#334155")
    for patch in bp_s["boxes"]:
        patch.set_facecolor("#38BDF8")
        patch.set_edgecolor("#0369A1")
    for median in bp_o["medians"] + bp_s["medians"]:
        median.set_color("#111827")
        median.set_linewidth(1.8)

    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_lbl, fontsize=9)
    ax.grid(True, axis="y", linestyle=":", alpha=0.45)
    ax.set_ylabel("Channel δ¹⁸O (‰ VSMOW)", fontsize=10, fontweight="bold")
    ax.set_title("(d) Seasonal Regime Comparison (On-Channel Streams)", fontsize=10.5, fontweight="bold")
    legend_handles = [
        Line2D([0], [0], color="#334155", lw=6, label="Observed Samples"),
        Line2D([0], [0], color="#38BDF8", lw=6, label="Simulated Channel"),
    ]
    ax.legend(handles=legend_handles, loc="lower left", fontsize=8.5, framealpha=0.92)

    fig.suptitle("Complementary Isotope Validation Diagnostics: Process Physics Beyond 1:1 Scatter", fontsize=13.2, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def run(cfg: TeestaConfig) -> None:
    maps_dir = cfg.base_dir / "maps"
    maps_dir.mkdir(parents=True, exist_ok=True)

    df, dem, valid, is_chn, transform, crs = prepare_paired_dataframe(cfg)

    plot_stream_masked_seasonal(
        "d18O", "δ¹⁸O", df, dem, valid, is_chn, transform, crs, cfg,
        maps_dir / "del18O_streams_seasonal.png",
    )
    plot_stream_masked_seasonal(
        "d2H", "δ²H", df, dem, valid, is_chn, transform, crs, cfg,
        maps_dir / "del2H_streams_seasonal.png",
    )
    plot_1to1_correspondence(df, maps_dir / "isotope_1to1_correspondence.png")
    plot_alternative_diagnostics(df, maps_dir / "isotope_alternative_diagnostics.png")

    print(f"[done] Saved stream-masked seasonal maps, 1:1 plot, and diagnostic alternatives to {maps_dir}")


if __name__ == "__main__":
    run(TeestaConfig())
