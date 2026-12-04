"""
Generate a clean, presentation-ready 4-panel slide figure summarizing why an
open-loop physical model (EcH2O-iso baseline) diverges from reality in the
Teesta Basin, designed for instant readability on a projector screen.

Outputs in teesta_model/maps/:
  - iaea_physical_model_limits.png (300 dpi, widescreen 16:9)
  - iaea_physical_model_limits.pdf (vector)
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import rasterio

from config_teesta_prep import TeestaConfig
from plot_validation_diagnostics import SEASONS, calc_metrics, prepare_paired_dataframe
from validate_teesta_model import compute_water_balance_summary


def _clean_spines(ax: plt.Axes) -> None:
    """Remove top/right spines for a clean presentation look."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#475569")
    ax.spines["bottom"].set_color("#475569")


def build_iaea_slide_figure(cfg: TeestaConfig) -> None:
    """Create a neat, uncluttered 4-panel IAEA presentation slide figure."""
    daily, _, wb_summary, q_df, _ = compute_water_balance_summary(cfg)
    df, dem, valid, _, _, _ = prepare_paired_dataframe(cfg)
    metrics_df = pd.read_csv(cfg.validation_dir / "seasonal_isotope_validation_metrics.csv")

    cum = wb_summary[wb_summary["period"] == "2019-2023_cumulative"].iloc[0]
    p_tot = float(cum["Precip_mm"])
    d_stor = float(cum["Snpack_mm"] + cum["Soil_mm"] + cum["Intrcp_mm"]) - float(
        daily.iloc[0]["Snpack_mm"] + daily.iloc[0]["Soil_mm"] + daily.iloc[0]["Intrcp_mm"]
    )
    q_sev = q_df["point# 1"].dropna().values

    plt.rcParams.update({
        "font.size": 11,
        "axes.titlesize": 13.5,
        "axes.labelsize": 11.5,
        "xtick.labelsize": 10.5,
        "ytick.labelsize": 10.5,
    })

    fig, axes = plt.subplots(2, 2, figsize=(16.0, 9.2), gridspec_kw={"hspace": 0.34, "wspace": 0.22})
    fig.patch.set_facecolor("white")

    # =========================================================================
    # Panel (a): Numerical Closure vs. Water Partitioning
    # =========================================================================
    ax = axes[0, 0]
    _clean_spines(ax)

    labels_a = [
        "GW Baseflow",
        "Storage Gain",
        "Evapotranspiration",
        "Surface Runoff",
        "Bedrock Leakage",
    ]
    vals_a = np.array([
        float(cum["GWtoCh_mm"]),
        d_stor,
        float(cum["ET_mm"]),
        float(cum["SrftoCh_mm"]),
        float(cum["Leakage_mm"]),
    ])
    pcts_a = 100.0 * vals_a / p_tot
    colors_a = ["#0F766E", "#7C3AED", "#16A34A", "#2563EB", "#DC2626"]

    y_pos = np.arange(len(labels_a))
    bars = ax.barh(y_pos, pcts_a, height=0.58, color=colors_a, edgecolor="#1E293B", linewidth=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_a, fontweight="bold", color="#0F172A")
    ax.set_xlabel("% of 5-Year Precipitation (21,078 mm)", fontweight="bold", color="#1E293B")
    ax.set_xlim(0, 72)
    ax.grid(True, axis="x", linestyle=":", alpha=0.45)

    for b, pct in zip(bars, pcts_a):
        txt = f"{pct:.3f}%" if pct < 0.1 else f"{pct:.1f}%"
        col = "#991B1B" if pct > 40 else ("#0F766E" if pct < 0.1 else "#0F172A")
        ax.text(pct + 1.2, b.get_y() + b.get_height() / 2.0, txt, va="center", ha="left", fontsize=11.5, fontweight="bold", color=col)

    ax.text(
        0.98, 0.08,
        f"Mass Error: {float(cum['MBErr_pct']):.1e}%\nSevoke median Q: {np.median(q_sev):.2f} m³/s",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=10.2, fontweight="bold", color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF2F2", edgecolor="#FCA5A5", linewidth=1.0),
    )
    ax.set_title("(a) Exact Equations ≠ Realistic Partitioning", fontweight="bold", pad=10, color="#0F172A")

    # =========================================================================
    # Panel (b): Runaway Snowpack Drift (2019–2023)
    # =========================================================================
    ax = axes[0, 1]
    _clean_spines(ax)

    dates = daily["date"]
    snpack = daily["Snpack_mm"].values

    ax.axvspan(pd.Timestamp("2019-01-01"), pd.Timestamp("2020-12-31"), color="#E2E8F0", alpha=0.55, label="Spin-up")
    ax.fill_between(dates, 0, snpack, color="#38BDF8", alpha=0.22)
    ax.plot(dates, snpack, color="#0369A1", linewidth=2.0, label="Daily SWE")

    yr_ends_x, yr_ends_y = [], []
    for yr in (2019, 2020, 2021, 2022, 2023):
        sub_y = daily[daily["year"] == yr].iloc[-1]
        yr_ends_x.append(sub_y["date"])
        yr_ends_y.append(float(sub_y["Snpack_mm"]))

    ax.scatter(yr_ends_x, yr_ends_y, color="#DC2626", s=64, zorder=5, edgecolor="black", linewidth=0.8, label="Year-end SWE")
    ax.plot(yr_ends_x, yr_ends_y, color="#DC2626", linestyle="--", linewidth=1.6, alpha=0.9)
    for dt_x, y_val in zip(yr_ends_x, yr_ends_y):
        ax.annotate(
            f"{y_val:,.0f}",
            xy=(dt_x, y_val),
            xytext=(0, -15),
            textcoords="offset points",
            ha="center", va="top", fontsize=10.5, fontweight="bold", color="#991B1B",
        )

    ax.set_ylabel("Basin-Mean SWE (mm)", fontweight="bold", color="#1E293B")
    ax.set_ylim(0, 1420)
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=10.0, frameon=True, framealpha=0.92, ncol=3)
    ax.set_title("(b) Unchecked Snow Drift (354 → 1,104 mm)", fontweight="bold", pad=10, color="#0F172A")

    # =========================================================================
    # Panel (c): Flat d-excess & Monsoon Collapse
    # =========================================================================
    ax = axes[1, 0]
    _clean_spines(ax)

    on_chn = df[df["water_class"].isin({"Stream", "River"}) & df["on_chn"]].copy()
    sub_o = metrics_df[(metrics_df["compartment"] == "Stream+River (On-channel)") & (metrics_df["tracer"] == "d18O")]
    overall_dex = metrics_df[
        (metrics_df["compartment"] == "Stream+River (On-channel)") & (metrics_df["season"] == "All") & (metrics_df["tracer"] == "d_excess")
    ].iloc[0]

    pos_o, pos_s, dat_o, dat_s, xticks, xlabels = [], [], [], [], [], []
    short_ssn = {"Winter": "Winter", "Spring": "Spring", "Monsoon": "Monsoon", "Post_monsoon": "Post-mons."}
    for idx, ssn in enumerate(SEASONS):
        sub_s = on_chn[on_chn["season"] == ssn]
        c = idx * 2.3 + 1.0
        pos_o.append(c - 0.36)
        pos_s.append(c + 0.36)
        dat_o.append(sub_s["obs_dex"].dropna().values)
        dat_s.append(sub_s["sim_dex"].dropna().values)
        xticks.append(c)

        row_o = sub_o[sub_o["season"] == ssn].iloc[0]
        xlabels.append(f"{short_ssn[ssn]}\n(δ¹⁸O r={row_o['r']:.2f})")

    bp_o = ax.boxplot(dat_o, positions=pos_o, widths=0.58, patch_artist=True, flierprops=dict(marker="o", markersize=3.5, alpha=0.45))
    bp_s = ax.boxplot(dat_s, positions=pos_s, widths=0.58, patch_artist=True, flierprops=dict(marker="o", markersize=3.5, alpha=0.45))
    for b in bp_o["boxes"]:
        b.set_facecolor("#CBD5E1")
        b.set_edgecolor("#334155")
        b.set_linewidth(1.1)
    for b in bp_s["boxes"]:
        b.set_facecolor("#38BDF8")
        b.set_edgecolor("#0369A1")
        b.set_linewidth(1.1)
    for med in bp_o["medians"] + bp_s["medians"]:
        med.set_color("#0F172A")
        med.set_linewidth(2.0)

    ax.axvspan(5.6 - 1.05, 5.6 + 1.05, color="#FEE2E2", alpha=0.50, zorder=0)
    ax.text(5.6, 25.0, "Monsoon\nKGE = -0.29", ha="center", va="top", fontsize=10.0, fontweight="bold", color="#991B1B")

    ax.text(
        0.03, 0.04,
        f"d-excess KGE = {overall_dex['kge']:+.2f} (r = {overall_dex['r']:.2f})",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=10.2, fontweight="bold", color="#9A3412",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FFF7ED", edgecolor="#FDBA74", linewidth=1.0),
    )

    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontweight="bold", color="#0F172A")
    ax.set_ylim(-2.8, 26.5)
    ax.set_ylabel("Stream d-excess (‰)", fontweight="bold", color="#1E293B")
    ax.grid(True, axis="y", linestyle=":", alpha=0.45)
    handles_c = [
        Line2D([0], [0], color="#475569", lw=7, label="Observed"),
        Line2D([0], [0], color="#38BDF8", lw=7, label="Simulated"),
    ]
    ax.legend(handles=handles_c, loc="upper left", fontsize=10.2, frameon=True, framealpha=0.92, ncol=2)
    ax.set_title("(c) Flat d-excess & Monsoon Collapse", fontweight="bold", pad=10, color="#0F172A")

    # =========================================================================
    # Panel (d): Cryosphere Mismatch (>4,000 m)
    # =========================================================================
    ax = axes[1, 1]
    _clean_spines(ax)

    snow = df[df["water_class"].isin({"Snow", "Glacier"})].copy()
    with rasterio.open(cfg.spatial_dir / "d18O_snowpack.map") as ds_init:
        init_snw = ds_init.read(1)
    with rasterio.open(cfg.base_dir / "maps" / "geotiff" / "del18O_snowpack_annual.tif") as ds_sim:
        sim_snw = ds_sim.read(1)

    elev_bins = np.arange(2400, 5600, 200)
    bin_centers, init_med, sim_med = [], [], []
    for e0 in elev_bins:
        m = valid & (dem >= e0) & (dem < e0 + 200) & np.isfinite(sim_snw) & (sim_snw > -500)
        if m.sum() >= 10:
            bin_centers.append(e0 + 100)
            init_med.append(float(np.nanmedian(init_snw[m])))
            sim_med.append(float(np.nanmedian(sim_snw[m])))

    ax.plot(bin_centers, init_med, color="#7C3AED", linestyle="--", linewidth=2.2, label="Day-0 Init")
    ax.plot(bin_centers, sim_med, color="#0284C7", linewidth=2.6, marker="s", markersize=5, label="Simulated")

    obs_snow = snow[snow["water_class"] == "Snow"]
    obs_glac = snow[snow["water_class"] == "Glacier"]
    ax.scatter(obs_snow["dem_elev_m"], obs_snow["d18O"], c="#DC2626", marker="^", s=72, edgecolor="black", linewidth=0.8, zorder=5, label="Obs. Snow")
    ax.scatter(obs_glac["dem_elev_m"], obs_glac["d18O"], c="#F59E0B", marker="D", s=64, edgecolor="black", linewidth=0.8, zorder=6, label="Obs. Glacier")

    st_sn = calc_metrics(snow["d18O"].values, snow["sim_d18O"].values)
    ax.annotate(
        "Obs. to -29.7‰",
        xy=(4115, -29.5),
        xytext=(3150, -25.5),
        arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.6),
        fontsize=10.5, fontweight="bold", color="#991B1B",
    )

    ax.text(
        0.98, 0.96,
        f"KGE = {st_sn['kge']:+.2f}  |  RMSE = {st_sn['rmse']:.1f}‰",
        transform=ax.transAxes, ha="right", va="top", fontsize=10.2, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F1F5F9", edgecolor="#94A3B8", linewidth=1.0),
    )

    ax.set_xlabel("Elevation (m a.s.l.)", fontweight="bold", color="#1E293B")
    ax.set_ylabel("Cryosphere δ¹⁸O (‰)", fontweight="bold", color="#1E293B")
    ax.set_xlim(2450, 5400)
    ax.set_ylim(-32.5, 2.0)
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower left", fontsize=10.0, frameon=True, framealpha=0.92, ncol=2)
    ax.set_title("(d) Cryosphere Mismatch (>4,000 m)", fontweight="bold", pad=10, color="#0F172A")

    fig.suptitle(
        "Why Open-Loop Physical Models Miss Reality — Teesta Basin",
        fontsize=16.5, fontweight="bold", y=0.975, color="#0F172A",
    )

    out_png = cfg.base_dir / "maps" / "iaea_physical_model_limits.png"
    out_pdf = cfg.base_dir / "maps" / "iaea_physical_model_limits.pdf"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"[done] Saved {out_png} and {out_pdf}")


if __name__ == "__main__":
    build_iaea_slide_figure(TeestaConfig())
