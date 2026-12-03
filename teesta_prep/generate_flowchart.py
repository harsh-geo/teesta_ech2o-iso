"""Generate a high-resolution, publication-quality workflow flowchart for the Teesta EcH2O-iso setup."""

from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


def add_box(ax, x, y, w, h, title, body, fc="#ffffff", ec="#2c3e50", title_fc="#1f4e79", lw=1.4, fs_title=8.6, fs_body=7.1):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.004,rounding_size=0.010",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2,
    )
    ax.add_patch(box)
    hdr_h = min(0.032, h * 0.28)
    hdr = FancyBboxPatch(
        (x, y + h - hdr_h), w, hdr_h,
        boxstyle="round,pad=0.004,rounding_size=0.008",
        facecolor=title_fc, edgecolor=ec, linewidth=lw * 0.8, zorder=3,
    )
    ax.add_patch(hdr)
    ax.text(x + w / 2.0, y + h - hdr_h / 2.0, title, ha="center", va="center",
            color="white", fontsize=fs_title, fontweight="bold", zorder=4)
    ax.text(x + 0.008, y + (h - hdr_h) / 2.0, body, ha="left", va="center",
            color="#1b2631", fontsize=fs_body, linespacing=1.26, zorder=4)


def add_arrow(ax, x0, y0, x1, y1, color="#2c3e50", lw=1.6, rad=0.0, label=None, lx=None, ly=None):
    arr = FancyArrowPatch(
        (x0, y0), (x1, y1),
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle="-|>,head_length=6.0,head_width=3.4",
        color=color, linewidth=lw, zorder=5,
    )
    ax.add_patch(arr)
    if label:
        tx = (x0 + x1) / 2.0 if lx is None else lx
        ty = (y0 + y1) / 2.0 if ly is None else ly
        ax.text(tx, ty, label, ha="center", va="center", fontsize=7.0,
                color=color, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=color, linewidth=0.5, alpha=0.95), zorder=6)


def add_orthogonal_path(ax, pts, color="#2c3e50", lw=1.6, label=None, lx=None, ly=None):
    """Draw a multi-segment polyline ending with an arrowhead."""
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    if len(pts) > 2:
        ax.plot(xs[:-1], ys[:-1], color=color, linewidth=lw, zorder=5)
    add_arrow(ax, xs[-2], ys[-2], xs[-1], ys[-1], color=color, lw=lw)
    if label and lx is not None and ly is not None:
        ax.text(lx, ly, label, ha="center", va="center", fontsize=7.0,
                color=color, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=color, linewidth=0.5, alpha=0.95), zorder=6)


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "teesta_model" / "report"
    out_dir.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(20.5, 12.2), dpi=300)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Main Title
    ax.text(
        0.5, 0.976,
        "End-to-End Modeling Workflow: EcH₂O-iso (V3.0) in the Sikkim / Upper–Mid Teesta Basin (500 m, 2019–2023)",
        ha="center", va="center", fontsize=15.0, fontweight="bold", color="#0b2545",
    )
    ax.text(
        0.5, 0.951,
        "Domain: 284 × 180 grid (32,977 active cells, 8,244.2 km², EPSG:32645) above Sevoke | 1,825 daily steps | Coupled water, energy, carbon & multi-tracer tracking",
        ha="center", va="center", fontsize=9.8, color="#34495e",
    )

    # Background stage containers with generous inter-stage gutters for clean routing arrows
    stages = [
        (0.010, 0.025, 0.228, 0.905, "STAGE 1: RAW INPUTS & PREPROCESSING", "#eef5fb", "#1b4f72"),
        (0.262, 0.025, 0.478, 0.905, "STAGE 2: EcH₂O-iso DAILY TIME-STEP ENGINE (t = 1 … 1,825)", "#f4f9f4", "#196f3d"),
        (0.770, 0.025, 0.220, 0.905, "STAGE 3: OUTPUTS & IAEA VALIDATION", "#fef9e7", "#7d6608"),
    ]
    for sx, sy, sw, sh, stitle, sfc, sec in stages:
        panel = FancyBboxPatch(
            (sx, sy), sw, sh,
            boxstyle="round,pad=0.004,rounding_size=0.012",
            facecolor=sfc, edgecolor=sec, linewidth=1.6, zorder=0,
        )
        ax.add_patch(panel)
        ax.text(sx + sw / 2.0, sy + sh - 0.016, stitle, ha="center", va="center",
                fontsize=9.3, fontweight="bold", color=sec, zorder=1)

    # ---- STAGE 1 BOXES (x=0.018, w=0.212) ----
    add_box(
        ax, 0.018, 0.752, 0.212, 0.145,
        "1A. Terrain & Drainage (01_download_dem)",
        "• Copernicus GLO-30 DEM (9 tiles -> 500 m UTM)\n"
        "• Priority-Flood + cycle-free D8 -> ldd.map\n"
        "• Snap Sevoke outlet (8,244.2 km²), 1-cell border\n"
        "• slope, chanwidth, Tsmask (1:Sevoke,\n"
        "  2:Singtam, 3:Chungthang), 10 ClimZones bands",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.580, 0.212, 0.148,
        "1B. Soils & Subsurface (02_download_soilgrids)",
        "• SoilGrids v2.0 (sand, silt, clay, bdod, soc)\n"
        "  at 6 depths + BDTICM bedrock depth\n"
        "• Saxton & Rawls (2006) 3-layer PTFs:\n"
        "  L1 (0.15 m), L2 (0.45 m), L3 (to bedrock)\n"
        "• Ksat, poros, theta_r, psi_ae, BClambda (>2)\n"
        "• Thermal, SnowRainTemp (1.5°C), Init_* maps",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.420, 0.212, 0.136,
        "1C. Land Cover & Veg (03_download_landcover)",
        "• ESA WorldCover 10m (2021) -> 6 patches.map\n"
        "• 3 species: Conifer (0), Broadleaf (2), Grass (1)\n"
        "• SpeciesParams.tab (41 cols) + 7 Specs*.tab\n"
        "• Surface albedo, emissivity, randrough maps",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.245, 0.212, 0.150,
        "1D. Climate Forcing (04_download_era5land)",
        "• ERA5-Land hourly (2019–2023 + 2024-01-01)\n"
        "• Temp lapse (-6.5°C/km) across 10 bands\n"
        "• Magnus RH, wind hypot(u,v), daily tp/ssrd/strd\n"
        "• 8 .bin files: Precip, Tavg, Tmax, Tmin, RH,\n"
        "  windspeed, Sdown, Ldown + isohyet.map",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )
    add_box(
        ax, 0.018, 0.045, 0.212, 0.176,
        "1E. Isotopes & Configs (05_prepare_isotopes)",
        "• Sikkim_database.xlsx (495 samples) +\n"
        "  Zenodo Monthly_194709_202403.nc anomalies\n"
        "• LMWL: d2H = 8.22·d18O + 20.71; lapse -2.17‰/km\n"
        "• Precip-weighted anchor to Sikkim Groundwater\n"
        "• d2H_precip.bin, d18O_precip.bin, initial maps\n"
        "  (2H, 18O, Age, fMelt, fGWlat, fGWseep) + .ini",
        fc="#ffffff", ec="#2874a6", title_fc="#1f618d",
    )

    # ---- STAGE 2 BOXES (x=0.272..0.706 so right gutter x=0.715..0.736 holds loop-back cleanly!) ----
    add_box(
        ax, 0.272, 0.808, 0.436, 0.088,
        "CreateWorld() & Daily Loop (ech2o.cpp / SolveTimeStep.cpp)",
        "• Read config.ini & configTrck.ini | Load 77 .map files | Sort drainage (SortGridLDD -> .svf)\n"
        "• Validate maps (CheckMaps, CheckMapsTrck) | Open 10 .bin streams | Step dt = 86,400 s",
        fc="#ffffff", ec="#1e8449", title_fc="#145a32",
    )

    add_box(
        ax, 0.272, 0.625, 0.212, 0.152,
        "Step 1: Canopy Fluxes & Interception",
        "• Rutter: S = c_max·LAI; D = max(0, C+Pp·dt−S)\n"
        "• Jarvis: gs = gsmax·LAI·f_L·f_T·f_VPD·f_ψ\n"
        "• Canopy energy balance -> Tc, EvapI, Transp E_T\n"
        "• Root uptake via exp(−Kroot·z) across L1–L3\n"
        "• Tracer mixing: MixingV_through",
        fc="#ffffff", ec="#239b56", title_fc="#196f3d",
    )

    add_box(
        ax, 0.496, 0.625, 0.212, 0.152,
        "Step 2: Surface, Snow & Vertical Soil",
        "• Rain/Snow at 1.5°C; Rn + H + LE + G + Hs + Hm = 0\n"
        "• Snowmelt: dh = min(SWE, −Hm·dt / (λ_f·ρ_w))\n"
        "• Green-Ampt infilt: f = Ks1·(ψ_ae·Δθ / F + 1)\n"
        "• SoilEvap: min(1/rs, LE/(ρ_w·λ)); Frac_Esoil\n"
        "• Gravity drainage (θ > θ_fc) + bedrock Leakage",
        fc="#ffffff", ec="#239b56", title_fc="#196f3d",
    )

    add_box(
        ax, 0.272, 0.430, 0.212, 0.165,
        "Step 3: Lateral Routing (SortGridLDD)",
        "• Overland/snowmelt reinfiltration (Green-Ampt)\n"
        "• Subsurface 1D kinematic wave (L3 -> L2 -> L1):\n"
        "  h_next = (dt/dx·q_in + h_old − def)/(1 + α·dt/dx)\n"
        "• GW seepage: qc = Ks·gw·(1 − exp(−c·gw))\n"
        "• Exfiltration / return flow when θ > porosity\n"
        "• Implicit MixingV_down, MixingV_latup",
        fc="#ffffff", ec="#239b56", title_fc="#196f3d",
    )

    add_box(
        ax, 0.496, 0.430, 0.212, 0.165,
        "Step 4: Channel Wave & Veg Growth",
        "• 1D Kinematic Wave + Manning (Newton-Raphson):\n"
        "  (dt/dx)·Q + α·Q^0.6 = (dt/dx)·Q_up + dt·q_lat\n"
        "• Channel MixingV_latup -> d18Ochn, d2Hchn\n"
        "• GrowForest: GPP = sqrt(α_q·PAR·WUE·E_T)·f_a·f_T/dt\n"
        "• NPP = GPP·(NPP/GPP); Root/Stem/Leaf C alloc\n"
        "• Update LAI & Beer's law canopy fractions",
        fc="#ffffff", ec="#239b56", title_fc="#196f3d",
    )

    add_box(
        ax, 0.272, 0.232, 0.436, 0.168,
        "Step 5: Isotope Fractionation, Mixing & Water Age Kernel",
        "• Implicit mixing (Mixing_mode = 1): C_new = [C_old·(H − 0.5·Q_in) + C_in·Q_in] / (H + 0.5·Q_in),\n"
        "  where H = 0.5·(V_old + Q_in + max(0, V_old − Q_out))\n"
        "• Craig-Gordon soil evaporation (Frac_Esoil): Horita & Wesolowski (1994) α+, equilibrium δ_air,\n"
        "  Mathieu & Bariac (1996) n, Merlivat (1978) ε_k -> d_new = δ* − (δ* − d_old)·f^m\n"
        "• Post-step: IncrementAge (+1 day across compartments), CalcTrcksoil_GW, CalculateBudgets",
        fc="#ffffff", ec="#117864", title_fc="#0e6251",
    )

    add_box(
        ax, 0.272, 0.045, 0.436, 0.155,
        "Step 6: Reporting & AdvanceClimateMaps() (ech2o.cpp)",
        "• Basin budgets -> BasinSummary.txt, BasinVegSummary.txt, Basind18O/d2H/Age/fMelt/fGW*\n"
        "• Station series at Tsmask (3:Chungthang, 2:Singtam, 1:Sevoke) -> 46 .tab files\n"
        "• Spatial PCRaster .map snapshots (30d post-spin-up after day 730) -> 418 .map files\n"
        "• AdvanceTimeStep() & AdvanceClimateMaps() read next record from 10 .bin streams",
        fc="#ffffff", ec="#1e8449", title_fc="#145a32",
    )

    # ---- STAGE 3 BOXES (x=0.778, w=0.204) ----
    add_box(
        ax, 0.778, 0.700, 0.204, 0.196,
        "3A. Completed Outputs (472 files)",
        "• Runtime: 02:45:18 (8 OpenMP threads)\n"
        "• Water Mass Balance Error: -1.16e-9%\n"
        "• 8 Basin*Summary.txt (1,825 daily rows)\n"
        "• 46 Gauge .tab files (Sevoke, Singtam,\n"
        "  Chungthang; mean Sevoke Q = 272.9 m³/s)\n"
        "• 418 PCRaster .map snapshots (30d step)",
        fc="#ffffff", ec="#b7950b", title_fc="#9a7d0a",
    )
    add_box(
        ax, 0.778, 0.470, 0.204, 0.200,
        "3B. IAEA Baseline Validation",
        "• Georeferenced 491/495 Sikkim samples\n"
        "  inside Sevoke watershed (validation/)\n"
        "• Seasonal map vs obs (2021–2023):\n"
        "  - Channel d18O (n=423): r=0.70, RMSE=2.25‰\n"
        "  - Channel d2H (n=423):  r=0.69, RMSE=17.58‰\n"
        "  - GW d18O (n=18):       r=0.62, RMSE=3.18‰\n"
        "  - Snow d18O (n=27):     r=0.57, bias=+4.56‰",
        fc="#ffffff", ec="#b7950b", title_fc="#9a7d0a",
    )
    add_box(
        ax, 0.778, 0.250, 0.204, 0.190,
        "3C. Tracer & GIS Products (maps/)",
        "• Day 1825 fMelt gradient in streams:\n"
        "  Chungthang 22.8% -> Singtam 14.1% ->\n"
        "  Sevoke 10.5% (Age: 272 -> 351 -> 414 d)\n"
        "• 4 PNG maps (annual + seasonal d18O/d2H)\n"
        "• 14 EPSG:32645 GeoTIFFs in maps/geotiff/",
        fc="#ffffff", ec="#b7950b", title_fc="#9a7d0a",
    )
    add_box(
        ax, 0.778, 0.045, 0.204, 0.175,
        "3D. Identified Calibration Steps",
        "• Lower bedrock leakance (0.05 -> ~0.001);\n"
        "  currently losing 56% precip (11,829 mm)\n"
        "• Increase chanparam to boost GW seepage\n"
        "  (currently 0.53 mm) & dry-season Q\n"
        "• Calibrate SnowRainTemp & melt vs MODIS\n"
        "• Loop 1–2 spin-up cycles for Age/SWE eq.",
        fc="#fff8f6", ec="#b03a2e", title_fc="#922b21",
    )

    # ---- CLEAN ORTHOGONAL & DIRECT ARROWS ----
    # Stage 1 internal vertical
    add_arrow(ax, 0.124, 0.752, 0.124, 0.728, color="#1f618d")
    add_arrow(ax, 0.124, 0.580, 0.124, 0.556, color="#1f618d")
    add_arrow(ax, 0.124, 0.420, 0.124, 0.395, color="#1f618d")
    add_arrow(ax, 0.124, 0.245, 0.124, 0.221, color="#1f618d")

    # Stage 1 -> Stage 2 through dedicated gutter x=0.248
    add_arrow(ax, 0.230, 0.850, 0.272, 0.850, color="#1b4f72", label="Maps & .ini", lx=0.251, ly=0.875)
    add_orthogonal_path(ax, [(0.230, 0.320), (0.248, 0.320), (0.248, 0.700), (0.272, 0.700)], color="#1b4f72")
    add_orthogonal_path(ax, [(0.230, 0.130), (0.254, 0.130), (0.254, 0.315), (0.272, 0.315)], color="#1b4f72")

    # Stage 2 internal flow
    add_arrow(ax, 0.378, 0.808, 0.378, 0.777, color="#145a32")
    add_arrow(ax, 0.484, 0.700, 0.496, 0.700, color="#145a32")
    add_orthogonal_path(ax, [(0.602, 0.625), (0.602, 0.610), (0.378, 0.610), (0.378, 0.595)], color="#145a32")
    add_arrow(ax, 0.484, 0.512, 0.496, 0.512, color="#145a32")
    add_arrow(ax, 0.602, 0.430, 0.602, 0.400, color="#145a32")
    add_arrow(ax, 0.490, 0.232, 0.490, 0.200, color="#145a32")

    # Clean loop-back arrow inside Stage 2 right gutter (x=0.724)
    add_orthogonal_path(
        ax, [(0.708, 0.120), (0.724, 0.120), (0.724, 0.852), (0.708, 0.852)],
        color="#196f3d", lw=1.6, label="Next day t+1", lx=0.724, ly=0.500,
    )

    # Clean Stage 2 -> Stage 3 arrow in inter-stage gutter (x=0.755)
    add_orthogonal_path(
        ax, [(0.708, 0.085), (0.755, 0.085), (0.755, 0.798), (0.778, 0.798)],
        color="#7d6608", lw=1.7, label="Outputs", lx=0.755, ly=0.450,
    )

    # Stage 3 internal vertical
    add_arrow(ax, 0.880, 0.700, 0.880, 0.670, color="#9a7d0a")
    add_arrow(ax, 0.880, 0.470, 0.880, 0.440, color="#9a7d0a")
    add_arrow(ax, 0.880, 0.250, 0.880, 0.220, color="#922b21")

    out_png = out_dir / "teesta_workflow_flowchart.png"
    out_pdf = out_dir / "teesta_workflow_flowchart.pdf"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"[done] Saved flowchart to {out_png} and {out_pdf}")


if __name__ == "__main__":
    main()
