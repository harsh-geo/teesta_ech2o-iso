"""
Generate a presentation-ready 4-panel slide figure summarizing why an
open-loop physical model (EcH2O-iso baseline) diverges from hydrological
reality in the Teesta Basin, motivating a Digital Twin architecture.

Reuses existing outputs in teesta_model/Outputs/, validation/, and maps/
without modifying any simulation files.

Outputs in teesta_model/maps/:
  - iaea_physical_model_limits.png (300 dpi, widescreen 16:9)
  - iaea_physical_model_limits.pdf (vector)
"""

from __future__ import annotations

from pathlib import Path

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


def build_iaea_slide_figure(cfg: TeestaConfig) -> None:
    """Create the 4-panel IAEA Digital Twin presentation figure."""
    daily, _, wb_summary, q_df, _ = compute_water_balance_summary(cfg)
    df, dem, valid, _, _, _ = prepare_paired_dataframe(cfg)
    metrics_df = pd.read_csv(cfg.validation_dir / "seasonal_isotope_validation_metrics.csv")

    cum = wb_summary[wb_summary["period"] == "2019-2023_cumulative"].iloc[0]
    p_tot = float(cum["Precip_mm"])
    d_stor = float(cum["Snpack_mm"] + cum["Soil_mm"] + cum["Intrcp_mm"]) - float(
        daily.iloc[0]["Snpack_mm"] + daily.iloc[0]["Soil_mm"] + daily.iloc[0]["Intrcp_mm"]
    )
    q_sev = q_df["point# 1"].dropna().values

    fig, axes = plt.subplots(2, 2, figsize=(16.0, 9.4), gridspec_kw={"hspace": 0.34, "wspace": 0.22})
    fig.patch.set_facecolor("white")

    # =========================================================================
    # Panel (a): Numerical Precision vs. Unrealistic Water Partitioning
    # =========================================================================
    ax = axes[0, 0]
    labels_a = [
        "GW Seepage to Streams\n(Real Baseflow)",
        "Net Storage Gain\n(Snow + Soil)",
        "Total Evapotranspiration\n(Canopy + Soil + Transp)",
        "Surface Runoff\nto Streams",
        "Bedrock Leakage\n(Lost Below Grid)",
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
    bars = ax.barh(y_pos, pcts_a, height=0.60, color=colors_a, edgecolor="#111827", linewidth=0.7)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_a, fontsize=9.2, fontweight="bold")
    ax.set_xlabel("Share of 5-Year Precipitation Input (% of 21,078 mm)", fontsize=9.5, fontweight="bold")
    ax.set_xlim(0, 81)
    ax.grid(True, axis="x", linestyle=":", alpha=0.45)

    for b, v_mm, pct in zip(bars, vals_a, pcts_a):
        txt = f"{pct:.3f}% ({v_mm:.1f} mm)" if pct < 1.0 else f"{pct:.1f}% ({v_mm:,.0f} mm)"
        weight = "bold" if (pct > 40 or pct < 0.1) else "normal"
        col = "#991B1B" if pct > 40 else ("#0F766E" if pct < 0.1 else "#111827")
        ax.text(pct + 1.0, b.get_y() + b.get_height() / 2.0, txt, va="center", ha="left", fontsize=8.8, fontweight=weight, color=col)

    callout_a = (
        f"Solver Mass Error: {float(cum['MBErr_pct']):.2e} %\n"
        f"Yet >½ drains out bottom (leakance = 0.05)\n"
        f"Sevoke Q: mean {q_sev.mean():.0f} vs. median {np.median(q_sev):.2f} m³/s"
    )
    ax.text(
        0.97, 0.10, callout_a,
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#FEF2F2", edgecolor="#DC2626", linewidth=1.0),
    )
    ax.set_title("(a) Exact Equations ≠ Realistic Water Partitioning", fontsize=11.5, fontweight="bold", pad=8)

    # =========================================================================
    # Panel (b): Unbounded Cryosphere Drift (Daily Snowpack 2019–2023)
    # =========================================================================
    ax = axes[0, 1]
    dates = daily["date"]
    snpack = daily["Snpack_mm"].values

    ax.axvspan(pd.Timestamp("2019-01-01"), pd.Timestamp("2020-12-31"), color="#E2E8F0", alpha=0.55, label="Spin-up (2019–2020)")
    ax.fill_between(dates, 0, snpack, color="#38BDF8", alpha=0.22)
    ax.plot(dates, snpack, color="#0369A1", linewidth=1.7, label="Basin-mean SWE (mm)")

    yr_ends_x, yr_ends_y = [], []
    for yr in (2019, 2020, 2021, 2022, 2023):
        sub_y = daily[daily["year"] == yr].iloc[-1]
        yr_ends_x.append(sub_y["date"])
        yr_ends_y.append(float(sub_y["Snpack_mm"]))

    ax.scatter(yr_ends_x, yr_ends_y, color="#DC2626", s=52, zorder=5, edgecolor="black", linewidth=0.7, label="Year-end SWE residual")
    ax.plot(yr_ends_x, yr_ends_y, color="#DC2626", linestyle="--", linewidth=1.4, alpha=0.85)
    for dt_x, y_val in zip(yr_ends_x, yr_ends_y):
        ax.annotate(
            f"{y_val:,.0f}",
            xy=(dt_x, y_val),
            xytext=(0, -13),
            textcoords="offset points",
            ha="center", va="top", fontsize=8.6, fontweight="bold", color="#991B1B",
        )

    ax.text(
        0.03, 0.94,
        "Runaway SWE Accumulation: 354 → 1,104 mm (+212%)\n"
        f"Mean Snow Cover: {float(cum['mean_SnowFrac_pct']):.1f}% (even >4.5 m in Monsoon)\n"
        "Missing: glacier ice flow, avalanches & MODIS reset",
        transform=ax.transAxes, ha="left", va="top", fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#EFF6FF", edgecolor="#2563EB", linewidth=1.0),
    )
    ax.set_ylabel("Catchment-Mean Snowpack SWE (mm)", fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, 1450)
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", fontsize=8.2, framealpha=0.92)
    ax.set_title("(b) Unchecked State Drift: Perennial Snow-Tower Growth", fontsize=11.5, fontweight="bold", pad=8)

    # =========================================================================
    # Panel (c): Process Blindness — Flat d-excess & Monsoon Collapse
    # =========================================================================
    ax = axes[1, 0]
    on_chn = df[df["water_class"].isin({"Stream", "River"}) & df["on_chn"]].copy()
    sub_o = metrics_df[(metrics_df["compartment"] == "Stream+River (On-channel)") & (metrics_df["tracer"] == "d18O")]
    overall_dex = metrics_df[
        (metrics_df["compartment"] == "Stream+River (On-channel)") & (metrics_df["season"] == "All") & (metrics_df["tracer"] == "d_excess")
    ].iloc[0]

    pos_o, pos_s, dat_o, dat_s, xticks, xlabels = [], [], [], [], [], []
    short_ssn = {"Winter": "Winter\n(DJF)", "Spring": "Spring\n(MAM)", "Monsoon": "Monsoon\n(JJAS)", "Post_monsoon": "Post-mons.\n(ON)"}
    for idx, ssn in enumerate(SEASONS):
        sub_s = on_chn[on_chn["season"] == ssn]
        c = idx * 2.4 + 1.0
        pos_o.append(c - 0.36)
        pos_s.append(c + 0.36)
        dat_o.append(sub_s["obs_dex"].dropna().values)
        dat_s.append(sub_s["sim_dex"].dropna().values)
        xticks.append(c)

        row_o = sub_o[sub_o["season"] == ssn].iloc[0]
        badge = f"δ¹⁸O r={row_o['r']:.2f}\nKGE={row_o['kge']:+.2f}"
        xlabels.append(f"{short_ssn[ssn]} (n={int(row_o['n'])})\n{badge}")

    bp_o = ax.boxplot(dat_o, positions=pos_o, widths=0.58, patch_artist=True, flierprops=dict(marker="o", markersize=3, alpha=0.45))
    bp_s = ax.boxplot(dat_s, positions=pos_s, widths=0.58, patch_artist=True, flierprops=dict(marker="o", markersize=3, alpha=0.45))
    for b in bp_o["boxes"]:
        b.set_facecolor("#CBD5E1")
        b.set_edgecolor("#334155")
    for b in bp_s["boxes"]:
        b.set_facecolor("#38BDF8")
        b.set_edgecolor("#0369A1")
    for med in bp_o["medians"] + bp_s["medians"]:
        med.set_color("#111827")
        med.set_linewidth(1.8)

    # Highlight Monsoon failure explicitly
    ax.axvspan(5.8 - 1.12, 5.8 + 1.12, color="#FEE2E2", alpha=0.45, zorder=0)
    ax.text(5.8, 23.6, "Monsoon δ¹⁸O fails\n(r=0.04, KGE=-0.29)", ha="center", va="top", fontsize=8.1, fontweight="bold", color="#991B1B")

    ax.text(
        0.02, 0.03,
        f"On-channel d-excess (n={int(overall_dex['n'])}): Obs {overall_dex['obs_mean']:.1f}±{on_chn['obs_dex'].std():.1f}‰  vs.  Sim {overall_dex['sim_mean']:.1f}±{on_chn['sim_dex'].std():.1f}‰\n"
        f"d-excess Skill: r = {overall_dex['r']:.2f}, KGE = {overall_dex['kge']:+.2f} (only topsoil Esoil fractionates)",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.33", facecolor="#FFF7ED", edgecolor="#EA580C", linewidth=0.9),
    )

    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontsize=8.3)
    ax.set_ylim(-5.2, 24.8)
    ax.set_ylabel("Stream d-excess = δ²H − 8·δ¹⁸O (‰)", fontsize=9.5, fontweight="bold")
    ax.grid(True, axis="y", linestyle=":", alpha=0.45)
    handles_c = [
        Line2D([0], [0], color="#334155", lw=6, label="Observed Rivers (real vapor/evap signal)"),
        Line2D([0], [0], color="#38BDF8", lw=6, label="Simulated Channel (locked near LMWL)"),
    ]
    ax.legend(handles=handles_c, loc="upper left", fontsize=8.2, framealpha=0.92)
    ax.set_title("(c) Good Bulk r (+0.68) Hides Monsoon & d-excess Failure", fontsize=11.5, fontweight="bold", pad=8)

    # =========================================================================
    # Panel (d): Single-Bucket Snow Flushing & Missing Sub-Grid Cryosphere
    # =========================================================================
    ax = axes[1, 1]
    snow = df[df["water_class"].isin({"Snow", "Glacier"})].copy()
    with rasterio.open(cfg.spatial_dir / "d18O_snowpack.map") as ds_init:
        init_snw = ds_init.read(1)
    with rasterio.open(cfg.base_dir / "maps" / "geotiff" / "del18O_snowpack_annual.tif") as ds_sim:
        sim_snw = ds_sim.read(1)

    # Sample median simulated vs initial profile across elevation bins in snow-covered basin (2500..5500 m)
    elev_bins = np.arange(2400, 5600, 200)
    bin_centers, init_med, sim_med = [], [], []
    for e0 in elev_bins:
        m = valid & (dem >= e0) & (dem < e0 + 200) & np.isfinite(sim_snw) & (sim_snw > -500)
        if m.sum() >= 10:
            bin_centers.append(e0 + 100)
            init_med.append(float(np.nanmedian(init_snw[m])))
            sim_med.append(float(np.nanmedian(sim_snw[m])))

    ax.plot(bin_centers, init_med, color="#7C3AED", linestyle="--", linewidth=2.0, label="Day-0 Alpine Init (d18O_snowpack.map)")
    ax.plot(bin_centers, sim_med, color="#0284C7", linewidth=2.4, marker="s", markersize=4.5, label="Simulated Post-Spin-Up Snowpack (2021–2023)")

    obs_snow = snow[snow["water_class"] == "Snow"]
    obs_glac = snow[snow["water_class"] == "Glacier"]
    ax.scatter(obs_snow["dem_elev_m"], obs_snow["d18O"], c="#DC2626", marker="^", s=58, edgecolor="black", linewidth=0.7, zorder=5, label=f"Observed Snow (n={len(obs_snow)})")
    ax.scatter(obs_glac["dem_elev_m"], obs_glac["d18O"], c="#F59E0B", marker="D", s=52, edgecolor="black", linewidth=0.7, zorder=6, label=f"Observed Glacier (n={len(obs_glac)})")

    st_sn = calc_metrics(snow["d18O"].values, snow["sim_d18O"].values)
    # Annotate worst discrepancy above 4000m in wide-open left space above legend
    ax.annotate(
        "Model flushes init away;\nZone 8 pinned near -7.6‰\nvs. obs down to -29.7‰",
        xy=(4115, -29.3),
        xytext=(2550, -16.2),
        arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.35, connectionstyle="arc3,rad=0.12"),
        fontsize=8.3, fontweight="bold", color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#FEF2F2", edgecolor="#DC2626", linewidth=0.95),
    )

    ax.text(
        0.97, 0.96,
        f"Snow+Glacier (n={int(st_sn['n'])}): Bias={st_sn['bias']:+.2f}‰, RMSE={st_sn['rmse']:.2f}‰, KGE={st_sn['kge']:+.2f}\n"
        f"Plus scale limit: 94.2% of grid (251 headwaters <25 km²)\n"
        f"have chanwidth = 0 → stream isotopes frozen at Day 0",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#475569", linewidth=0.9),
    )

    ax.set_xlabel("DEM Elevation (m a.s.l.)", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Cryosphere δ¹⁸O (‰ VSMOW)", fontsize=9.5, fontweight="bold")
    ax.set_xlim(2450, 5400)
    ax.set_ylim(-32.5, 4.0)
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower left", fontsize=7.9, framealpha=0.92)
    ax.set_title("(d) Cryosphere Flushing & Unresolved Sub-Grid Scales", fontsize=11.5, fontweight="bold", pad=8)

    fig.suptitle(
        "Why Open-Loop Physical Models Alone Cannot Predict Reality — Teesta Basin EcH₂O-iso Diagnostics",
        fontsize=14.2, fontweight="bold", y=0.985,
    )
    fig.text(
        0.5, 0.946,
        "Uncalibrated global-dataset run (MBErr = -1.16×10⁻⁹ %): Exact differential equations still drift without continuous observation feedback (Digital Twin)",
        ha="center", va="center", fontsize=10.3, color="#334155", style="italic",
    )

    out_png = cfg.base_dir / "maps" / "iaea_physical_model_limits.png"
    out_pdf = cfg.base_dir / "maps" / "iaea_physical_model_limits.pdf"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"[done] Saved {out_png} and {out_pdf}")


if __name__ == "__main__":
    build_iaea_slide_figure(TeestaConfig())
