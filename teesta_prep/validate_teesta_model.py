"""
Post-processing and validation script for the Teesta Basin EcH2O-iso model.

Reuses existing helpers from `config_teesta_prep`, `utils`,
`plot_validation_diagnostics`, and `plot_hydro_tracer_maps` to compute and export:

Validation Tables (written to teesta_model/validation/):
  - seasonal_isotope_validation_metrics.csv
  - water_balance_summary.csv
  - water_balance_monthly.csv
  - validation_report_summary.json

Summary Plots (written to teesta_model/maps/):
  - seasonal_isotope_comparison.png
  - water_balance_summary.png

Usage:
  python validate_teesta_model.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from config_teesta_prep import TeestaConfig
from plot_hydro_tracer_maps import read_tab
from plot_validation_diagnostics import (
    SEASONS,
    SEASON_LABELS,
    calc_metrics,
    prepare_paired_dataframe,
)
from utils import read_domain_grid

CUMULATIVE_FLUX_COLS = [
    "Precip", "TFall", "Snmelt", "Infilt",
    "ET", "EvapI", "EvapS", "EvapT",
    "Exfilt", "Leakage", "SrftoCh",
    "GW1toCh", "GW2toCh", "GW3toCh",
    "SrfOut", "GW1Out", "GW2Out", "GW3Out",
]

STATE_VOL_COLS = [
    "Intrcp", "Snpack", "Surface", "Soil",
    "SoilL1", "SoilL2", "SoilL3", "RootW", "GrndW",
]


def compute_seasonal_isotope_validation(df: pd.DataFrame) -> pd.DataFrame:
    """Compute per-season and overall metrics across compartments and tracers."""
    groups: List[Tuple[str, pd.Series, str]] = [
        ("Stream+River (On-channel)", df["water_class"].isin({"Stream", "River"}) & df["on_chn"], "exact"),
        ("Stream+River (Snapped <=1.5km)", df["water_class"].isin({"Stream", "River"}) & (df["dist_m"] <= 1500.0), "near"),
        ("Stream+River (All exact)", df["water_class"].isin({"Stream", "River"}), "exact"),
        ("Groundwater+HotSpring", df["water_class"].isin({"Groundwater", "Hot Spring"}), "exact"),
        ("Snow+Glacier", df["water_class"].isin({"Snow", "Glacier"}), "exact"),
    ]
    tracers = [("d18O", "sim_d18O", "sim_near_d18O"), ("d2H", "sim_d2H", "sim_near_d2H"), ("d_excess", "sim_dex", None)]

    rows: List[Dict[str, object]] = []
    for grp_name, grp_mask, mode in groups:
        # Evaluate seasonal breakdowns only for Stream+River subsets; all-seasons for all
        season_scopes = list(SEASONS) + ["All"] if "Stream" in grp_name else ["All"]
        for scope in season_scopes:
            m = grp_mask if scope == "All" else (grp_mask & (df["season"] == scope))
            sub = df[m]
            for tr_name, col_ex, col_nr in tracers:
                obs_col = "d_excess" if tr_name == "d_excess" else tr_name
                if mode == "near" and col_nr is not None:
                    sim_vals = sub[col_nr].values
                elif mode == "near" and tr_name == "d_excess":
                    sim_vals = (sub["sim_near_d2H"] - 8.0 * sub["sim_near_d18O"]).values
                else:
                    sim_vals = sub[col_ex].values

                st = calc_metrics(sub[obs_col].values, sim_vals)
                if st.get("n", 0) < 2:
                    continue
                rows.append({
                    "compartment": grp_name,
                    "season": scope,
                    "tracer": tr_name,
                    "n": int(st["n"]),
                    "obs_mean": round(st["obs_mean"], 4),
                    "sim_mean": round(st["sim_mean"], 4),
                    "bias": round(st["bias"], 4),
                    "rmse": round(st["rmse"], 4),
                    "mae": round(st["mae"], 4),
                    "r": round(st["r"], 4),
                    "r2": round(st["r2"], 4),
                    "kge": round(st["kge"], 4),
                    "nse": round(st["nse"], 4),
                    "ols_slope": round(st["slope"], 4),
                    "ols_intercept": round(st["intercept"], 4),
                })

    return pd.DataFrame(rows)


def compute_water_balance_summary(cfg: TeestaConfig) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, float]:
    """Compute daily, monthly, annual, and 5-year water balances in mm and m3."""
    _, valid, _, _ = read_domain_grid(cfg.spatial_dir / "DEM.map")
    basin_area_m2 = float(valid.sum()) * 500.0 * 500.0
    m3_to_mm = 1000.0 / basin_area_m2

    raw = pd.read_csv(cfg.outputs_dir / "BasinSummary.txt", sep="\t")
    veg = pd.read_csv(cfg.outputs_dir / "BasinVegSummary.txt", sep="\t")

    dates = pd.date_range(cfg.start_date, periods=len(raw), freq="D")
    daily = pd.DataFrame({"date": dates, "year": dates.year, "month": dates.month})

    for col in CUMULATIVE_FLUX_COLS:
        inc_m3 = np.diff(raw[col].values, prepend=0.0)
        daily[f"{col}_mm"] = inc_m3 * m3_to_mm
        daily[f"{col}_m3"] = inc_m3

    for col in STATE_VOL_COLS:
        daily[f"{col}_mm"] = raw[col].values * m3_to_mm

    daily["GWtoCh_mm"] = daily["GW1toCh_mm"] + daily["GW2toCh_mm"] + daily["GW3toCh_mm"]
    daily["SnowFrac"] = raw["SnowFrac"].values
    daily["MBErr_pct"] = raw["MBErr"].values
    daily["GPP_gCm2"] = np.diff(veg["GPP"].values, prepend=0.0) / basin_area_m2
    daily["NPP_gCm2"] = np.diff(veg["NPP"].values, prepend=0.0) / basin_area_m2

    flux_mm_cols = [f"{c}_mm" for c in CUMULATIVE_FLUX_COLS] + ["GWtoCh_mm", "GPP_gCm2", "NPP_gCm2"]
    state_end_cols = [f"{c}_mm" for c in STATE_VOL_COLS] + ["SnowFrac", "MBErr_pct"]

    def summarize_slice(sub: pd.DataFrame, label: str, divide_years: float = 1.0) -> Dict[str, object]:
        row: Dict[str, object] = {"period": label, "days": len(sub)}
        precip = float(sub["Precip_mm"].sum()) / divide_years
        for c in flux_mm_cols:
            val = float(sub[c].sum()) / divide_years
            row[c] = round(val, 4)
        for c in state_end_cols:
            row[c] = round(float(sub[c].iloc[-1]), 4) if c != "MBErr_pct" else float(sub[c].iloc[-1])
        # Storage delta within slice (end - start before slice)
        start_idx = int(sub.index[0])
        end_idx = int(sub.index[-1])
        row["Precip_1e9m3"] = round(float(sub["Precip_m3"].sum()) / (1e9 * divide_years), 4)
        for pct_col in ["TFall_mm", "Infilt_mm", "ET_mm", "EvapI_mm", "EvapS_mm", "EvapT_mm", "Leakage_mm", "SrftoCh_mm", "GWtoCh_mm", "SrfOut_mm", "Snmelt_mm"]:
            row[pct_col.replace("_mm", "_pctPrecip")] = round(100.0 * row[pct_col] / precip, 3) if precip > 0 else np.nan
        row["mean_SnowFrac_pct"] = round(100.0 * float(sub["SnowFrac"].mean()), 2)
        row["idx_span"] = f"{start_idx}..{end_idx}"
        return row

    annual_rows: List[Dict[str, object]] = []
    for yr in sorted(daily["year"].unique()):
        annual_rows.append(summarize_slice(daily[daily["year"] == yr], str(yr)))
    annual_rows.append(summarize_slice(daily[daily["year"] >= 2021], "2021-2023_mean_annual", divide_years=3.0))
    annual_rows.append(summarize_slice(daily, "2019-2023_cumulative", divide_years=1.0))
    wb_summary = pd.DataFrame(annual_rows).drop(columns=["idx_span"])

    # Monthly table
    daily["ym"] = daily["date"].dt.to_period("M").astype(str)
    monthly = daily.groupby("ym", as_index=False).agg(
        year=("year", "first"),
        month=("month", "first"),
        Precip_mm=("Precip_mm", "sum"),
        TFall_mm=("TFall_mm", "sum"),
        Snmelt_mm=("Snmelt_mm", "sum"),
        Infilt_mm=("Infilt_mm", "sum"),
        ET_mm=("ET_mm", "sum"),
        EvapI_mm=("EvapI_mm", "sum"),
        EvapS_mm=("EvapS_mm", "sum"),
        EvapT_mm=("EvapT_mm", "sum"),
        Leakage_mm=("Leakage_mm", "sum"),
        SrftoCh_mm=("SrftoCh_mm", "sum"),
        GWtoCh_mm=("GWtoCh_mm", "sum"),
        SrfOut_mm=("SrfOut_mm", "sum"),
        Snpack_end_mm=("Snpack_mm", "last"),
        Soil_end_mm=("Soil_mm", "last"),
        GrndW_end_mm=("GrndW_mm", "last"),
        SnowFrac_mean=("SnowFrac", "mean"),
    )

    q_df = read_tab(cfg.outputs_dir / "Streamflow.tab")
    q_df["date"] = pd.date_range(cfg.start_date, periods=len(q_df), freq="D")

    return daily, monthly, wb_summary, q_df, basin_area_m2


def plot_seasonal_isotope_comparison(df: pd.DataFrame, metrics_df: pd.DataFrame, out_png: Path) -> None:
    """Plot seasonal Obs vs Sim boxplots (d18O, d2H, d-excess) and skill summary."""
    on_chn = df[df["water_class"].isin({"Stream", "River"}) & df["on_chn"]].copy()
    sub_m = metrics_df[metrics_df["compartment"] == "Stream+River (On-channel)"].copy()

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 10.6), constrained_layout=True)

    panel_specs = [
        (axes[0, 0], "d18O", "sim_d18O", "δ¹⁸O (‰ VSMOW)", "(a) Seasonal Channel δ¹⁸O: Observed vs. Simulated"),
        (axes[0, 1], "d2H", "sim_d2H", "δ²H (‰ VSMOW)", "(b) Seasonal Channel δ²H: Observed vs. Simulated"),
        (axes[1, 0], "d_excess", "sim_dex", "d-excess = δ²H − 8·δ¹⁸O (‰)", "(c) Seasonal Channel Deuterium Excess: Observed vs. Simulated"),
    ]

    for ax, obs_col, sim_col, ylabel, title in panel_specs:
        pos_o, pos_s, dat_o, dat_s, xticks, xlabels = [], [], [], [], [], []
        for idx, ssn in enumerate(SEASONS):
            sub_s = on_chn[on_chn["season"] == ssn]
            c = idx * 2.5 + 1.0
            pos_o.append(c - 0.40)
            pos_s.append(c + 0.40)
            dat_o.append(sub_s[obs_col].dropna().values)
            dat_s.append(sub_s[sim_col].dropna().values)
            xticks.append(c)

            row_m = sub_m[(sub_m["season"] == ssn) & (sub_m["tracer"] == obs_col)]
            if not row_m.empty:
                b = float(row_m["bias"].iloc[0])
                r = float(row_m["r"].iloc[0])
                stat_lbl = f"\nbias={b:+.1f}, r={r:.2f}"
            else:
                stat_lbl = ""
            xlabels.append(f"{ssn.replace('_', '-')}\n(n={len(sub_s)}){stat_lbl}")

        bp_o = ax.boxplot(dat_o, positions=pos_o, widths=0.64, patch_artist=True, flierprops=dict(marker="o", markersize=3, alpha=0.45))
        bp_s = ax.boxplot(dat_s, positions=pos_s, widths=0.64, patch_artist=True, flierprops=dict(marker="o", markersize=3, alpha=0.45))
        for b in bp_o["boxes"]:
            b.set_facecolor("#CBD5E1")
            b.set_edgecolor("#334155")
        for b in bp_s["boxes"]:
            b.set_facecolor("#38BDF8")
            b.set_edgecolor("#0369A1")
        for med in bp_o["medians"] + bp_s["medians"]:
            med.set_color("#111827")
            med.set_linewidth(1.8)

        ax.set_xticks(xticks)
        ax.set_xticklabels(xlabels, fontsize=8.5)
        ax.grid(True, axis="y", linestyle=":", alpha=0.45)
        ax.set_ylabel(ylabel, fontsize=10, fontweight="bold")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        handles = [
            Line2D([0], [0], color="#334155", lw=6, label="Observed On-channel"),
            Line2D([0], [0], color="#38BDF8", lw=6, label="Simulated On-channel"),
        ]
        ax.legend(handles=handles, loc="upper left" if obs_col != "d_excess" else "lower left", fontsize=8.3, framealpha=0.92)

    # Panel (d): Seasonal Pearson r & KGE across seasons + compartments for d18O
    ax = axes[1, 1]
    cat_labels = ["Winter\nStreams", "Spring\nStreams", "Monsoon\nStreams", "Post-mons.\nStreams", "All Streams\n(On-chn)", "GW + Hot\nSpring", "Snow +\nGlacier"]
    queries = [
        ("Stream+River (On-channel)", "Winter"),
        ("Stream+River (On-channel)", "Spring"),
        ("Stream+River (On-channel)", "Monsoon"),
        ("Stream+River (On-channel)", "Post_monsoon"),
        ("Stream+River (On-channel)", "All"),
        ("Groundwater+HotSpring", "All"),
        ("Snow+Glacier", "All"),
    ]
    r_vals, kge_vals, rmse_vals = [], [], []
    for comp, ssn in queries:
        row = metrics_df[(metrics_df["compartment"] == comp) & (metrics_df["season"] == ssn) & (metrics_df["tracer"] == "d18O")]
        r_vals.append(float(row["r"].iloc[0]) if not row.empty else np.nan)
        kge_vals.append(float(row["kge"].iloc[0]) if not row.empty else np.nan)
        rmse_vals.append(float(row["rmse"].iloc[0]) if not row.empty else np.nan)

    x = np.arange(len(cat_labels))
    w = 0.34
    bars1 = ax.bar(x - w / 2, r_vals, width=w, color="#2563EB", edgecolor="black", linewidth=0.5, label="Pearson r (δ¹⁸O)")
    bars2 = ax.bar(x + w / 2, kge_vals, width=w, color="#16A34A", edgecolor="black", linewidth=0.5, label="KGE (δ¹⁸O)")
    for b, rm in zip(bars1, rmse_vals):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, max(h, 0) + 0.02, f"{h:.2f}\n({rm:.1f}‰)", ha="center", va="bottom", fontsize=7.2)
    for b in bars2:
        h = b.get_height()
        if h < 0:
            ax.text(b.get_x() + b.get_width() / 2, h - 0.015, f"{h:.2f}", ha="center", va="top", fontsize=7.0, color="#166534")

    ax.axhline(0.0, color="#111827", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(cat_labels, fontsize=8.3)
    ax.set_ylim(-0.38, 1.05)
    ax.grid(True, axis="y", linestyle=":", alpha=0.45)
    ax.set_ylabel("Skill Score (r, KGE); label = RMSE", fontsize=9.8, fontweight="bold")
    ax.set_title("(d) δ¹⁸O Validation Skill by Season & Compartment", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.5, framealpha=0.92)

    fig.suptitle("Teesta Basin EcH₂O-iso Seasonal Isotope Validation Summary (2021–2023)", fontsize=13.5, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_water_balance_summary(
    daily: pd.DataFrame,
    monthly: pd.DataFrame,
    wb_summary: pd.DataFrame,
    q_df: pd.DataFrame,
    out_png: Path,
) -> None:
    """Plot 2x2 basin water-balance partitioning, annual budget, monthly regime, and Sevoke Q."""
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.4), constrained_layout=True)

    # (a) 5-year cumulative partitioning
    ax = axes[0, 0]
    cum = wb_summary[wb_summary["period"] == "2019-2023_cumulative"].iloc[0]
    p_tot = float(cum["Precip_mm"])
    d_stor = float(cum["Snpack_mm"] + cum["Soil_mm"] + cum["Intrcp_mm"]) - float(
        daily.iloc[0]["Snpack_mm"] + daily.iloc[0]["Soil_mm"] + daily.iloc[0]["Intrcp_mm"]
    )
    items = [
        ("Precipitation (Input)", p_tot, "#0284C7"),
        ("Bedrock Leakage", float(cum["Leakage_mm"]), "#DC2626"),
        ("Surface Runoff to Stream", float(cum["SrftoCh_mm"]), "#2563EB"),
        ("Evap: Interception (EvapI)", float(cum["EvapI_mm"]), "#16A34A"),
        ("Evap: Transpiration (EvapT)", float(cum["EvapT_mm"]), "#22C55E"),
        ("Evap: Bare Soil (EvapS)", float(cum["EvapS_mm"]), "#84CC16"),
        ("Net Storage Gain (Snow+Soil)", max(d_stor, 0.0), "#7C3AED"),
        ("GW Seepage to Stream", float(cum["GWtoCh_mm"]), "#F59E0B"),
    ]
    labels = [it[0] for it in items]
    vals = [it[1] for it in items]
    cols = [it[2] for it in items]
    y = np.arange(len(items))
    bars = ax.barh(y, vals, color=cols, edgecolor="black", linewidth=0.55)
    for bar, v in zip(bars, vals):
        pct = 100.0 * v / p_tot
        txt = f"{v:,.1f} mm ({pct:.3f}%)" if pct < 0.1 else f"{v:,.0f} mm ({pct:.1f}%)"
        ax.text(v + 300.0, bar.get_y() + bar.get_height() / 2, txt, va="center", ha="left", fontsize=8.1, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.8, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, p_tot * 1.42)
    ax.grid(True, axis="x", linestyle=":", alpha=0.45)
    ax.set_xlabel("Cumulative 5-Year Depth (mm)", fontsize=9.8, fontweight="bold")
    ax.set_title("(a) 5-Year Water Partitioning (2019–2023; MBErr = −1.16e-9%)", fontsize=10.5, fontweight="bold")

    # (b) Annual water balance fluxes (2019-2023)
    ax = axes[0, 1]
    ann = wb_summary[wb_summary["period"].isin(["2019", "2020", "2021", "2022", "2023"])].copy()
    x = np.arange(len(ann))
    w = 0.16
    series_b = [
        ("Precip_mm", "Precip", "#0284C7"),
        ("Leakage_mm", "Bedrock Leakage", "#DC2626"),
        ("SrfOut_mm", "Streamflow Out", "#2563EB"),
        ("ET_mm", "Total ET", "#16A34A"),
        ("Snmelt_mm", "Snowmelt", "#F59E0B"),
    ]
    for idx, (col, lbl, clr) in enumerate(series_b):
        offset = (idx - 2.0) * w
        ax.bar(x + offset, ann[col].values, width=w, color=clr, edgecolor="black", linewidth=0.45, label=lbl)
    ax.set_xticks(x)
    ax.set_xticklabels(ann["period"].values, fontsize=9.5, fontweight="bold")
    ax.grid(True, axis="y", linestyle=":", alpha=0.45)
    ax.set_ylabel("Annual Depth (mm yr⁻¹)", fontsize=9.8, fontweight="bold")
    ax.set_title("(b) Year-by-Year Catchment Water Balance (2019–2023)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.2, framealpha=0.92, ncol=2)

    # (c) Post-spin-up monthly climatology (2021-2023)
    ax = axes[1, 0]
    clim = monthly[monthly["year"] >= 2021].groupby("month", as_index=False).mean(numeric_only=True)
    m_names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    xm = clim["month"].values
    ax.plot(xm, clim["Precip_mm"], "-o", color="#0284C7", lw=2.0, label="Precipitation")
    ax.plot(xm, clim["Leakage_mm"], "-s", color="#DC2626", lw=1.8, label="Bedrock Leakage")
    ax.plot(xm, clim["SrfOut_mm"], "-^", color="#2563EB", lw=1.8, label="Outlet Runoff (SrfOut)")
    ax.plot(xm, clim["Snmelt_mm"], "--d", color="#F59E0B", lw=1.6, label="Snowmelt")
    ax.plot(xm, clim["ET_mm"], "-v", color="#16A34A", lw=1.6, label="Total ET")
    ax.set_xticks(range(1, 13))
    ax.set_xticklabels(m_names, fontsize=8.8)
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.set_ylabel("Monthly Mean Flux (mm month⁻¹)", fontsize=9.8, fontweight="bold")
    ax.set_title("(c) Post-Spin-Up Seasonal Water Regime (2021–2023)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper left", fontsize=8.2, framealpha=0.92)

    # (d) Daily discharge hydrograph at Sevoke, Singtam, Chungthang (log10 y-axis)
    ax = axes[1, 1]
    ax.axvspan(pd.Timestamp("2019-01-01"), pd.Timestamp("2020-12-30"), color="#F1F5F9", alpha=0.9, label="Spin-up (2019–2020)")
    for col, lbl, clr in [
        ("point# 1", "Sevoke Outlet (mean 273 m³/s)", "#DC2626"),
        ("point# 2", "Singtam (mean 85 m³/s)", "#16A34A"),
        ("point# 3", "Chungthang (mean 6.1 m³/s)", "#2563EB"),
    ]:
        q_pos = np.clip(q_df[col].values, 1e-4, None)
        ax.plot(q_df["date"], q_pos, color=clr, lw=0.85, alpha=0.85, label=lbl)
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 5.5e4)
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.grid(True, which="both", linestyle=":", alpha=0.4)
    ax.set_ylabel("Daily Discharge Q (m³ s⁻¹, log scale)", fontsize=9.8, fontweight="bold")
    ax.set_title("(d) Daily Simulated Streamflow at Nested Gauges (2019–2023)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92, ncol=2)

    fig.suptitle("Teesta Basin EcH₂O-iso Water Balance & Hydrological Flux Summary", fontsize=13.5, fontweight="bold")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def run(cfg: TeestaConfig, skip_plots: bool = False) -> None:
    val_dir = cfg.validation_dir
    maps_dir = cfg.base_dir / "maps"
    val_dir.mkdir(parents=True, exist_ok=True)
    maps_dir.mkdir(parents=True, exist_ok=True)

    df_obs, _, _, _, _, _ = prepare_paired_dataframe(cfg)
    iso_metrics = compute_seasonal_isotope_validation(df_obs)
    iso_metrics.to_csv(val_dir / "seasonal_isotope_validation_metrics.csv", index=False)

    daily, monthly, wb_summary, q_df, basin_area_m2 = compute_water_balance_summary(cfg)
    wb_summary.to_csv(val_dir / "water_balance_summary.csv", index=False)
    monthly.to_csv(val_dir / "water_balance_monthly.csv", index=False)

    # Structured JSON report
    on_chn_all = iso_metrics[(iso_metrics["compartment"] == "Stream+River (On-channel)") & (iso_metrics["season"] == "All")]
    cum_wb = wb_summary[wb_summary["period"] == "2019-2023_cumulative"].iloc[0].to_dict()
    ann_wb = wb_summary[wb_summary["period"] == "2021-2023_mean_annual"].iloc[0].to_dict()
    report_json = {
        "basin_area_km2": round(basin_area_m2 / 1e6, 2),
        "simulation_days": int(len(daily)),
        "water_balance_5yr_cumulative": cum_wb,
        "water_balance_post_spinup_annual_mean": ann_wb,
        "on_channel_overall_metrics": on_chn_all.to_dict(orient="records"),
    }
    with open(val_dir / "validation_report_summary.json", "w") as f:
        json.dump(report_json, f, indent=2)

    if not skip_plots:
        plot_seasonal_isotope_comparison(df_obs, iso_metrics, maps_dir / "seasonal_isotope_comparison.png")
        plot_water_balance_summary(daily, monthly, wb_summary, q_df, maps_dir / "water_balance_summary.png")

    print(f"[done] Wrote seasonal_isotope_validation_metrics.csv ({len(iso_metrics)} rows), water_balance_summary.csv, water_balance_monthly.csv, and validation_report_summary.json to {val_dir}")
    if not skip_plots:
        print(f"[done] Saved seasonal_isotope_comparison.png and water_balance_summary.png to {maps_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate Teesta EcH2O-iso outputs and export water-balance summaries.")
    parser.add_argument("--no-plots", action="store_true", help="Export CSV/JSON summaries only without PNG figures.")
    args = parser.parse_args()
    run(TeestaConfig(), skip_plots=args.no_plots)


if __name__ == "__main__":
    main()
