"""Generate a clear, detailed, novice-friendly workflow flowchart for the Teesta EcH2O-iso setup."""

from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


def add_box(
    ax, x, y, w, h, title, body,
    fc="#ffffff", ec="#2c3e50", title_fc="#1f4e79",
    lw=1.4, fs_title=8.9, fs_body=7.4,
):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.004,rounding_size=0.010",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2,
    )
    ax.add_patch(box)
    hdr_h = min(0.032, h * 0.25)
    hdr = FancyBboxPatch(
        (x, y + h - hdr_h), w, hdr_h,
        boxstyle="round,pad=0.004,rounding_size=0.008",
        facecolor=title_fc, edgecolor=ec, linewidth=lw * 0.8, zorder=3,
    )
    ax.add_patch(hdr)
    ax.text(
        x + w / 2.0, y + h - hdr_h / 2.0, title,
        ha="center", va="center", color="white",
        fontsize=fs_title, fontweight="bold", zorder=4,
    )
    ax.text(
        x + 0.007, y + (h - hdr_h) / 2.0, body,
        ha="left", va="center", color="#1b2631",
        fontsize=fs_body, linespacing=1.28, zorder=4,
    )


def add_arrow(ax, x0, y0, x1, y1, color="#2c3e50", lw=1.7, label=None, lx=None, ly=None):
    arr = FancyArrowPatch(
        (x0, y0), (x1, y1),
        connectionstyle="arc3,rad=0.0",
        arrowstyle="-|>,head_length=6.2,head_width=3.5",
        color=color, linewidth=lw, zorder=5,
    )
    ax.add_patch(arr)
    if label:
        tx = (x0 + x1) / 2.0 if lx is None else lx
        ty = (y0 + y1) / 2.0 if ly is None else ly
        ax.text(
            tx, ty, label, ha="center", va="center", fontsize=7.2,
            color=color, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=color, linewidth=0.6, alpha=0.96),
            zorder=6,
        )


def add_orthogonal_path(ax, pts, color="#2c3e50", lw=1.7, label=None, lx=None, ly=None):
    """Draw a multi-segment polyline ending with a crisp arrowhead."""
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    if len(pts) > 2:
        ax.plot(xs[:-1], ys[:-1], color=color, linewidth=lw, zorder=5)
    add_arrow(ax, xs[-2], ys[-2], xs[-1], ys[-1], color=color, lw=lw)
    if label and lx is not None and ly is not None:
        ax.text(
            lx, ly, label, ha="center", va="center", fontsize=7.2,
            color=color, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=color, linewidth=0.6, alpha=0.96),
            zorder=6,
        )


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "teesta_model" / "report"
    out_dir.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(22.0, 14.0), dpi=300)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Main Title & Plain-English Subtitle
    ax.text(
        0.5, 0.978,
        "How EcH₂O-iso V3.0 Simulates Water, Energy, Plants & Isotopes in the Teesta Basin",
        ha="center", va="center", fontsize=16.0, fontweight="bold", color="#0b2545",
    )
    ax.text(
        0.5, 0.954,
        "Basin split into 32,977 vertical grid columns (500 m × 500 m, 8,244.25 km², 142–8,315 m) | Runs 1,825 daily steps (2019–2023: 2-yr warm-up + 3-yr evaluation)",
        ha="center", va="center", fontsize=10.2, color="#34495e",
    )

    # Three Stage Containers with clean routing gutters
    stages = [
        (0.010, 0.022, 0.236, 0.910, "STAGE 1: PREPARE INPUTS (teesta_prep/01..05)", "#eef5fb", "#1b4f72"),
        (0.270, 0.022, 0.464, 0.910, "STAGE 2: DAILY WATER, ENERGY & ISOTOPE ENGINE (ech2o_iso)", "#f4f9f4", "#196f3d"),
        (0.762, 0.022, 0.228, 0.910, "STAGE 3: OUTPUTS, VALIDATION & TUNING", "#fef9e7", "#7d6608"),
    ]
    for sx, sy, sw, sh, stitle, sfc, sec in stages:
        panel = FancyBboxPatch(
            (sx, sy), sw, sh,
            boxstyle="round,pad=0.004,rounding_size=0.012",
            facecolor=sfc, edgecolor=sec, linewidth=1.6, zorder=0,
        )
        ax.add_patch(panel)
        ax.text(
            sx + sw / 2.0, sy + sh - 0.015, stitle,
            ha="center", va="center", fontsize=9.6, fontweight="bold", color=sec, zorder=1,
        )

    # ---- STAGE 1: DATA & PREPROCESSING (x=0.018, w=0.220) ----
    add_box(
        ax, 0.018, 0.746, 0.220, 0.152,
        "1A. Terrain & River Map (01_download_dem)",
        "• Source: Copernicus 30 m DEM -> resampled to 500 m grid\n"
        "• Removes pits so every pixel flows cleanly downhill (ldd.map)\n"
        "• Delineates basin above Sevoke (8,244.25 km²; 32,977 cells)\n"
        "• Marks rivers (area ≥ 25 km² -> 1,908 cells; width 2–92 m)\n"
        "• Sets 3 gauge points (Sevoke, Singtam, Chungthang) & 10 elev bands",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.568, 0.220, 0.154,
        "1B. Soil Layers & Bedrock (02_download_soilgrids)",
        "• Source: SoilGrids v2.0 (sand/clay/organic C) + bedrock depth\n"
        "• Splits soil into 3 vertical buckets per cell:\n"
        "  L1 topsoil (0.15 m), L2 rootzone (0.45 m), L3 subsoil (up to 5.4 m)\n"
        "• Uses Saxton-Rawls (2006) formulas for Ksat, porosity, & water storage\n"
        "• Sets bedrock leakance (0.05), rain/snow split (1.5°C) & melt factor",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.405, 0.220, 0.139,
        "1C. Land Cover & Vegetation (03_download_landcover)",
        "• Source: ESA WorldCover 10 m -> grouped into 6 cover patches\n"
        "• Assigns 3 active plant types + bare soil fraction per pixel:\n"
        "  Conifer forest, Broadleaf forest, & Alpine grass/shrub\n"
        "• Writes 41 plant traits (SpeciesParams.tab): max stomatal opening,\n"
        "  root depth profile exp(−Kroot·z), albedo, leaf storage capacity",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.232, 0.220, 0.149,
        "1D. Daily Weather Forcing (04_download_era5land)",
        "• Source: ERA5-Land hourly weather (2019-01-01 to 2023-12-31)\n"
        "• Adjusts air temp with elevation (−6.5°C per km climb)\n"
        "• Computes humidity (Magnus eq.), wind speed, rain & solar/LW heat\n"
        "• Saves 8 fast binary files (.bin) averaged over the 10 elev zones:\n"
        "  Precip, Tavg, Tmax, Tmin, RH, windspeed, Sdown, Ldown",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.038, 0.220, 0.170,
        "1E. Isotope Inputs & Configs (05_prepare_isotopes)",
        "• Source: Sikkim_database.xlsx (495 samples) + Zenodo monthly anomalies\n"
        "• Fits Sikkim meteoric water line (δ²H = 8.22·δ¹⁸O + 20.71‰) &\n"
        "  altitude depletion (−2.17‰/km δ¹⁸O) anchored to GW baseline\n"
        "• Creates daily rain/snow isotope files (d18O/d2H_precip.bin) +\n"
        "  starting day-0 maps (isotopes, Age 0–730 d, fMelt) & .ini configs\n"
        "• Field observations are NOT assimilated during the model run",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )

    # ---- STAGE 2: DAILY SOLVER (x=0.278..0.706, leaving x=0.714..0.730 right gutter for loop!) ----
    add_box(
        ax, 0.278, 0.818, 0.430, 0.080,
        "Initialization (Day 0, CreateWorld) & Daily Loop Control (ech2o.cpp)",
        "• Loads 77 .map grids + vegetation tables; sorts cells from peaks to outlet along ldd.map (SortGridLDD)\n"
        "• Opens 10 binary climate/isotope streams (.bin); repeats Steps 2.1 → 2.6 once per day (dt = 86,400 s)",
        fc="#ffffff", ec="#1e8449", title_fc="#145a32",
    )

    add_box(
        ax, 0.278, 0.635, 0.208, 0.160,
        "2.1 Canopy & Plants (SolveCanopyFluxes)",
        "• Leaves catch rain up to capacity (Smax = c·LAI);\n"
        "  excess water drips down to ground (throughfall D)\n"
        "• Leaf pores open via Jarvis control (sun, temp,\n"
        "  humidity, soil moisture) -> sets transpiration (EvapT)\n"
        "• Solves leaf energy balance (Rn + LE + H = 0)\n"
        "• Roots drink proportionally from soil L1–L3",
        fc="#ffffff", ec="#239b56", title_fc="#196f3d",
    )

    add_box(
        ax, 0.498, 0.635, 0.210, 0.160,
        "2.2 Snow, Surface & Vertical Soil",
        "• Below 1.5°C water falls as Snow (albedo 0.80);\n"
        "  above 0°C surface temp, snow melts (M·Ts)\n"
        "• Solves ground energy closure for surface temp Ts\n"
        "• Rain/melt infiltrates via Green-Ampt or ponds\n"
        "• Wet soil drains by gravity (θ > θ_fc: L1→L2→L3)\n"
        "  & exits bottom bedrock (Leakage = f_leak·Ksat3)",
        fc="#ffffff", ec="#239b56", title_fc="#196f3d",
    )

    add_box(
        ax, 0.278, 0.440, 0.208, 0.172,
        "2.3 Tracer & Isotope Physics (Tracking)",
        "• Mixes water concentrations weighted by volume\n"
        "  across every inflow/outflow step (Mixing_mode = 1)\n"
        "• Evaporative Fractionation (Frac_Esoil): light\n"
        "  ¹⁶O/¹H escapes soil L1 faster, enriching leftover\n"
        "  soil water via Craig–Gordon equations\n"
        "• Adds +1 day to active Water Age (IncrementAge)\n"
        "• Tracks snowmelt (fMelt) & GW shares (fGW)",
        fc="#ffffff", ec="#117864", title_fc="#0e6251",
    )

    add_box(
        ax, 0.498, 0.440, 0.210, 0.172,
        "2.4 Plant Growth & Carbon (GrowForest)",
        "• Sunlight (PAR) + plant transpiration (E_T)\n"
        "  drives photosynthesis (GPP = sqrt(α·PAR·WUE·E_T))\n"
        "• Subtracting plant respiration gives net growth\n"
        "  (NPP = GPP × NPP/GPP ratio)\n"
        "• Allocates new carbon to roots, stems, & leaves;\n"
        "  updates LAI for tomorrow's rainfall interception",
        fc="#ffffff", ec="#239b56", title_fc="#196f3d",
    )

    add_box(
        ax, 0.278, 0.236, 0.430, 0.178,
        "2.5 Downhill Water & River Routing (LateralRouting — Peaks to Outlet)",
        "• Walks cell-by-cell from high mountains down ldd.map towards Sevoke:\n"
        "  1) Ponded surface runoff can soak back into downhill topsoil (reinfiltration = 1)\n"
        "  2) Subsurface soil water moves laterally downhill through L3 → L2 → L1; if full, pops up (exfiltration)\n"
        "  3) Wherever a stream exists (chanwidth > 0), groundwater seeps into the river (qc = Ks·gw·(1 − e^(-c·gw)))\n"
        "• River discharge (Q) is routed via Kinematic Wave + Manning's n while mixing stream isotopes (1,908 cells;\n"
        "  note: off-channel hillslope d18Ochn pixels retain their Day-0 surface map because no stream water mixes there)",
        fc="#ffffff", ec="#1e8449", title_fc="#145a32",
    )

    add_box(
        ax, 0.278, 0.038, 0.430, 0.170,
        "2.6 Daily Conservation Check, Saving & Next Day (Report2* / ech2o.cpp)",
        "• Checks exact water conservation across the basin (Input Precip − Outflows − ΔStorage ≈ 0; Error = −1.16e-9%)\n"
        "• Appends 1 row/day to 8 basin summaries (Basin*.txt) and 46 gauge time series (.tab at Chungthang, Singtam, Sevoke)\n"
        "• Saves spatial snapshots (.map) on day 1 and every 30 days after 2-yr spin-up (days 730–1,810) → 418 grid files\n"
        "• Advances clock (dt = 1 day) and reads next day's weather & precipitation isotopes from the 10 .bin files",
        fc="#ffffff", ec="#1e8449", title_fc="#145a32",
    )

    # ---- STAGE 3: RESULTS, VALIDATION & TUNING (x=0.770, w=0.212) ----
    add_box(
        ax, 0.770, 0.706, 0.212, 0.192,
        "3A. 5-Year Water & Carbon Balance",
        "• Runtime: 02:45:18 (8 threads), 472 Outputs/\n"
        "• Precip = 21,078 mm (100%):\n"
        "  - Bedrock Leakage: 11,829 mm (56.1%)\n"
        "  - Surface Streamflow: 5,220 mm (24.8%)\n"
        "  - Evapotranspiration: 2,355 mm (11.2%)\n"
        "  - Net Storage Gain: +1,672 mm (7.9%)\n"
        "  - GW Seepage to River: 0.53 mm (0.003%)\n"
        "• Sevoke mean Q = 272.9 m³/s (med 0.88 m³/s)",
        fc="#ffffff", ec="#b7950b", title_fc="#9a7d0a",
    )
    add_box(
        ax, 0.770, 0.482, 0.212, 0.198,
        "3B. Validation vs. 491 Field Samples",
        "• Post-spin-up (2021–2023) vs Sikkim database:\n"
        "• Dynamic On-channel Streams (n=172):\n"
        "  δ¹⁸O r=0.68, KGE=+0.67, Bias=−1.05‰\n"
        "  River altitude lapse: −1.40 vs obs −1.37‰/km\n"
        "• Snapped ≤1.5 km (n=377): r=0.68, KGE=+0.67\n"
        "• Groundwater (n=18): r=0.65, Bias=+1.96‰\n"
        "• Snow/Glacier (n=27): r=0.53, Bias=+4.49‰\n"
        "  (Model lacks high-altitude >4km snow depletion)",
        fc="#ffffff", ec="#b7950b", title_fc="#9a7d0a",
    )
    add_box(
        ax, 0.770, 0.252, 0.212, 0.204,
        "3C. Post-Processing Maps & Metrics",
        "• Downstream day-1825 river gradient:\n"
        "  Chungthang (−12.5‰, 23% melt, Age 272 d)\n"
        "  → Sevoke (−9.0‰, 11% melt, Age 414 d)\n"
        "• 16 visual figures (maps/): stream-masked δ¹⁸O/\n"
        "  δ²H, d-excess, SWE, snowmelt, discharge, 1:1,\n"
        "  lapse/residuals, water budget & fMelt/Age\n"
        "• 36 GeoTIFFs + 11 CSV/JSON tables (validation/)",
        fc="#ffffff", ec="#b7950b", title_fc="#9a7d0a",
    )
    add_box(
        ax, 0.770, 0.038, 0.212, 0.188,
        "3D. Identified Calibration Priorities",
        "1. Reduce bedrock leakance (0.05 → ~0.001–0.01)\n"
        "   to stop losing 56% of rain out the bottom\n"
        "2. Tune chanparam & Ksat.L3 to increase GW\n"
        "   seepage and sustain dry-season river flow\n"
        "3. Adjust rain/snow threshold & snowmelt coeff\n"
        "   above 4,500 m (stop perpetual SWE growth)\n"
        "4. Add cold-region snowfall δ¹⁸O depletion\n"
        "   above 4,000 m + re-run for spatial Age/fMelt",
        fc="#fff8f6", ec="#b03a2e", title_fc="#922b21",
    )

    # ---- ARROWS (Clean orthogonal routing with dedicated inter-stage gutters) ----
    # Stage 1 internal top-to-bottom sequence
    add_arrow(ax, 0.128, 0.746, 0.128, 0.722, color="#1f618d")
    add_arrow(ax, 0.128, 0.568, 0.128, 0.544, color="#1f618d")
    add_arrow(ax, 0.128, 0.405, 0.128, 0.381, color="#1f618d")
    add_arrow(ax, 0.128, 0.232, 0.128, 0.208, color="#1f618d")

    # Stage 1 -> Stage 2 through dedicated left gutter x=0.252..0.258
    add_arrow(ax, 0.238, 0.858, 0.278, 0.858, color="#1b4f72", label="Maps & .ini", lx=0.258, ly=0.882)
    add_orthogonal_path(ax, [(0.238, 0.306), (0.253, 0.306), (0.253, 0.715), (0.278, 0.715)], color="#1b4f72")
    add_orthogonal_path(ax, [(0.238, 0.120), (0.259, 0.120), (0.259, 0.525), (0.278, 0.525)], color="#1b4f72")

    # Stage 2 physical daily flow
    add_arrow(ax, 0.382, 0.818, 0.382, 0.795, color="#145a32")
    add_arrow(ax, 0.486, 0.715, 0.498, 0.715, color="#145a32")
    add_arrow(ax, 0.382, 0.635, 0.382, 0.612, color="#145a32")
    add_arrow(ax, 0.603, 0.635, 0.603, 0.612, color="#145a32")
    add_arrow(ax, 0.486, 0.526, 0.498, 0.526, color="#145a32")
    add_arrow(ax, 0.382, 0.440, 0.382, 0.414, color="#145a32")
    add_arrow(ax, 0.603, 0.440, 0.603, 0.414, color="#145a32")
    add_arrow(ax, 0.493, 0.236, 0.493, 0.208, color="#145a32")

    # Stage 2 right gutter loop-back (x=0.722)
    add_orthogonal_path(
        ax, [(0.708, 0.122), (0.722, 0.122), (0.722, 0.858), (0.708, 0.858)],
        color="#196f3d", lw=1.7, label="Next day t+1", lx=0.722, ly=0.510,
    )

    # Stage 2 -> Stage 3 gutter (x=0.748)
    add_orthogonal_path(
        ax, [(0.708, 0.088), (0.748, 0.088), (0.748, 0.800), (0.770, 0.800)],
        color="#9a7d0a", lw=1.7, label="Outputs/", lx=0.748, ly=0.450,
    )
    add_orthogonal_path(ax, [(0.748, 0.580), (0.770, 0.580)], color="#9a7d0a")

    # Stage 3 vertical progression
    add_arrow(ax, 0.876, 0.706, 0.876, 0.680, color="#9a7d0a")
    add_arrow(ax, 0.876, 0.482, 0.876, 0.456, color="#9a7d0a")
    add_arrow(ax, 0.876, 0.252, 0.876, 0.226, color="#922b21")

    fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005)
    png_path = out_dir / "teesta_workflow_flowchart.png"
    pdf_path = out_dir / "teesta_workflow_flowchart.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"[done] Saved novice-friendly detailed flowchart to {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
