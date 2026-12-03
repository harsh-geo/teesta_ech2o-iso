"""
Stream ISRIC SoilGrids v2.0 soil properties and SoilGrids 2017 BDTICM bedrock depth
via GDAL /vsicurl/ onto the Teesta DEM grid, apply Saxton & Rawls (2006) pedotransfer
functions, and export all EcH2O-iso subsurface, thermal, snow, and initial state maps.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import rasterio
from scipy.ndimage import distance_transform_edt

from config_teesta_prep import TeestaConfig
from utils import read_domain_grid, warp_to_reference, write_pcraster_map

SOILGRIDS_V2_BASE = "https://files.isric.org/soilgrids/latest/data"
BDTICM_URL = "https://files.isric.org/soilgrids/former/2017-03-10/data/BDTICM_M_250m_ll.tif"

DEPTHS = ["0-5cm", "5-15cm", "15-30cm", "30-60cm", "60-100cm", "100-200cm"]
PROPS = ["sand", "silt", "clay", "bdod", "soc"]


def fill_domain_gaps(arr: np.ndarray, valid_mask: np.ndarray, default_val: float) -> np.ndarray:
    """Fill any NoData holes inside valid_mask using nearest valid pixel (or default_val)."""
    out = arr.astype(np.float64, copy=True)
    good = valid_mask & np.isfinite(out) & (out > -9000.0)
    if not np.any(good):
        out[valid_mask] = default_val
        return out
    missing = valid_mask & (~good)
    if np.any(missing):
        _, indices = distance_transform_edt(~good, return_indices=True)
        out[missing] = out[indices[0][missing], indices[1][missing]]
    return out


def fetch_soil_layer(
    url: str,
    cache_tif: Path,
    ref_transform,
    ref_shape: Tuple[int, int],
    ref_crs: str,
    valid_mask: np.ndarray,
    scale: float,
    default_val: float,
) -> np.ndarray:
    """Clip/reproject a SoilGrids VRT/COG via /vsicurl/ (with local cache) and fill gaps."""
    if not cache_tif.exists():
        vsicurl = f"/vsicurl?max_retry=4&retry_delay=2&list_dir=no&url={url}"
        warp_to_reference(
            [vsicurl],
            cache_tif,
            ref_transform=ref_transform,
            ref_shape=ref_shape,
            ref_crs=ref_crs,
            resampling="bilinear",
            dst_nodata=-9999.0,
        )
    with rasterio.open(cache_tif) as src:
        raw = src.read(1).astype(np.float64)
        nd = src.nodata
        if nd is not None:
            raw = np.where(np.isclose(raw, nd), np.nan, raw)
        raw = np.where(raw <= 0, np.nan, raw) * scale
    return fill_domain_gaps(raw, valid_mask, default_val)


def saxton_rawls_ptf(
    sand_pct: np.ndarray,
    clay_pct: np.ndarray,
    om_pct: np.ndarray,
    bd_gcm3: np.ndarray,
) -> Dict[str, np.ndarray]:
    """
    Saxton & Rawls (2006) pedotransfer equations returning EcH2O-iso soil parameters:
      - porosity (m3 m-3)
      - theta_r (m3 m-3)
      - Ksat (m s-1)
      - psi_ae (m, positive bubbling pressure head as expected by CheckMaps.cpp)
      - BClambda (Campbell b = 1 / lambda_BC, strictly > 2.0 per CheckMaps.cpp)
    """
    S = np.clip(sand_pct / 100.0, 0.02, 0.92)
    C = np.clip(clay_pct / 100.0, 0.02, 0.65)
    OM = np.clip(om_pct, 0.1, 8.0)

    # Wilting point (1500 kPa) and field capacity (33 kPa)
    theta_1500t = -0.024 * S + 0.487 * C + 0.006 * OM + 0.005 * (S * OM) - 0.013 * (C * OM) + 0.068 * (S * C) + 0.031
    theta_1500 = np.clip(theta_1500t + (0.14 * theta_1500t - 0.02), 0.02, 0.45)

    theta_33t = -0.251 * S + 0.195 * C + 0.011 * OM + 0.006 * (S * OM) - 0.027 * (C * OM) + 0.452 * (S * C) + 0.299
    theta_33 = np.clip(theta_33t + (1.283 * theta_33t**2 - 0.374 * theta_33t - 0.015), theta_1500 + 0.03, 0.55)

    # Porosity from bulk density (particle density ~ 2.65 g/cm3) and Saxton-Rawls fallback
    poros_bd = 1.0 - np.clip(bd_gcm3, 0.65, 2.2) / 2.65
    theta_s33t = 0.278 * S + 0.034 * C + 0.022 * OM - 0.018 * (S * OM) - 0.027 * (C * OM) - 0.584 * (S * C) + 0.078
    theta_s33 = theta_s33t + (0.636 * theta_s33t - 0.107)
    poros_sr = theta_33 + theta_s33 - 0.097 * S + 0.043
    poros = np.clip(0.5 * (poros_bd + poros_sr), 0.22, 0.68)
    theta_33 = np.minimum(theta_33, poros - 0.03)
    theta_1500 = np.minimum(theta_1500, theta_33 - 0.02)

    # Moisture-tension slope B (= Campbell b = 1 / lambda_BC in EcH2O CalcSoilMoistureProfile.cpp)
    B = (np.log(1500.0) - np.log(33.0)) / np.maximum(np.log(theta_33) - np.log(theta_1500), 0.05)
    BClambda = np.clip(B, 2.2, 14.0)  # CheckMaps.cpp requires strictly > 2
    lam = 1.0 / BClambda

    # Air entry pressure head (kPa -> m of water, 1 kPa ~ 0.102 m)
    psi_et = -21.67 * S - 27.93 * C - 81.97 * theta_s33 + 71.12 * (S * theta_s33) + 8.29 * (C * theta_s33) + 14.05 * (S * C) + 27.16
    psi_e_kpa = np.clip(psi_et + (0.02 * psi_et**2 - 0.113 * psi_et - 0.70), 0.5, 25.0)
    psi_ae = np.clip(psi_e_kpa * 0.102, 0.05, 2.5)

    # Saturated hydraulic conductivity (mm/h -> m/s)
    ks_mm_h = 1930.0 * np.power(np.maximum(poros - theta_33, 0.01), 3.0 - lam)
    ksat = np.clip(ks_mm_h / 3.6e6, 1e-7, 5e-4)

    # Residual soil moisture (CheckMaps.cpp requires > 0 and <= 0.5 * porosity)
    theta_r = np.clip(0.5 * theta_1500, 0.01, 0.45 * poros)

    return {
        "porosity": poros,
        "theta_r": theta_r,
        "Ksat": ksat,
        "psi_ae": psi_ae,
        "BClambda": BClambda,
        "theta_fc": theta_33,
    }


def run(cfg: TeestaConfig) -> None:
    cfg.ensure_dirs()
    dem_map = cfg.spatial_dir / "DEM.map"
    if not dem_map.exists():
        raise FileNotFoundError(f"Missing {dem_map}; run 01_download_dem_and_delineate.py first.")

    dem, valid, transform, crs = read_domain_grid(dem_map)
    sg_cache = cfg.raw_dir / "soilgrids"
    sg_cache.mkdir(parents=True, exist_ok=True)

    # Scale factors from SoilGrids v2.0 native units to %, g/cm3, %
    scales = {"sand": 0.1, "silt": 0.1, "clay": 0.1, "bdod": 0.01, "soc": 0.01}
    defaults = {"sand": 42.0, "silt": 36.0, "clay": 22.0, "bdod": 1.35, "soc": 1.5}

    raw_layers: Dict[str, Dict[str, np.ndarray]] = {p: {} for p in PROPS}
    for prop in PROPS:
        for depth in DEPTHS:
            url = f"{SOILGRIDS_V2_BASE}/{prop}/{prop}_{depth}_mean.vrt"
            tif = sg_cache / f"{prop}_{depth}.tif"
            print(f"[soilgrids] Fetching {prop} {depth}...")
            raw_layers[prop][depth] = fetch_soil_layer(
                url, tif, transform, dem.shape, crs, valid, scales[prop], defaults[prop]
            )

    print("[soilgrids] Fetching BDTICM depth to bedrock...")
    soildepth_m = fetch_soil_layer(
        BDTICM_URL, sg_cache / "bdticm_m.tif", transform, dem.shape, crs, valid, 0.01, 2.5
    )
    min_d = max(cfg.min_total_soil_depth_m, cfg.soil_depth_l1_m + cfg.soil_depth_l2_m + 0.30)
    soildepth_m = np.clip(soildepth_m, min_d, cfg.max_total_soil_depth_m)

    # Aggregate into EcH2O-iso 3 hydrological layers:
    # L1: 0-15 cm (5 cm weight 1/3, 15 cm weight 2/3)
    # L2: 15-60 cm (15-30 weight 1/3, 30-60 weight 2/3)
    # L3: 60-200 cm (60-100 weight 40/140, 100-200 weight 100/140)
    def layer_avg(prop: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        d = raw_layers[prop]
        l1 = (5.0 * d["0-5cm"] + 10.0 * d["5-15cm"]) / 15.0
        l2 = (15.0 * d["15-30cm"] + 30.0 * d["30-60cm"]) / 45.0
        l3 = (40.0 * d["60-100cm"] + 100.0 * d["100-200cm"]) / 140.0
        return l1, l2, l3

    sand1, sand2, sand3 = layer_avg("sand")
    clay1, clay2, clay3 = layer_avg("clay")
    bd1, bd2, bd3 = layer_avg("bdod")
    soc1, soc2, soc3 = layer_avg("soc")

    ptf1 = saxton_rawls_ptf(sand1, clay1, 1.724 * soc1, bd1)
    ptf2 = saxton_rawls_ptf(sand2, clay2, 1.724 * soc2, bd2)
    ptf3 = saxton_rawls_ptf(sand3, clay3, 1.724 * soc3, bd3)

    # Export soil depths
    write_pcraster_map(soildepth_m, cfg.spatial_dir / "soildepth.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, cfg.soil_depth_l1_m), cfg.spatial_dir / "soildepth.L1.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, cfg.soil_depth_l2_m), cfg.spatial_dir / "soildepth.L2.map", transform, crs, "VS_SCALAR", valid)

    # Export layer-by-layer hydraulic properties (Hydraulic_Conductivity_profile=2, Porosity_profile=2, Pedotransfer=1)
    write_pcraster_map(ptf1["Ksat"], cfg.spatial_dir / "Ksat.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf2["Ksat"], cfg.spatial_dir / "Ksat.L2.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf3["Ksat"], cfg.spatial_dir / "Ksat.L3.map", transform, crs, "VS_SCALAR", valid)

    write_pcraster_map(ptf1["porosity"], cfg.spatial_dir / "poros.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf2["porosity"], cfg.spatial_dir / "poros.L2.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf3["porosity"], cfg.spatial_dir / "poros.L3.map", transform, crs, "VS_SCALAR", valid)

    write_pcraster_map(ptf1["theta_r"], cfg.spatial_dir / "theta_r.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf2["theta_r"], cfg.spatial_dir / "theta_r.L2.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf3["theta_r"], cfg.spatial_dir / "theta_r.L3.map", transform, crs, "VS_SCALAR", valid)

    write_pcraster_map(ptf1["psi_ae"], cfg.spatial_dir / "psi_ae.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf2["psi_ae"], cfg.spatial_dir / "psi_ae.L2.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf3["psi_ae"], cfg.spatial_dir / "psi_ae.L3.map", transform, crs, "VS_SCALAR", valid)

    write_pcraster_map(ptf1["BClambda"], cfg.spatial_dir / "BClambda.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf2["BClambda"], cfg.spatial_dir / "BClambda.L2.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(ptf3["BClambda"], cfg.spatial_dir / "BClambda.L3.map", transform, crs, "VS_SCALAR", valid)

    # Anisotropy, bedrock leakance, and vegetation water use parameters (Landsberg & Waring 1997)
    write_pcraster_map(np.full_like(dem, 0.4), cfg.spatial_dir / "KvKh.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, 0.05), cfg.spatial_dir / "leakance.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, 0.7), cfg.spatial_dir / "Wc.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, 9.0), cfg.spatial_dir / "Wp.map", transform, crs, "VS_SCALAR", valid)

    # Thermal properties (dry soil heat capacity J m-3 K-1, dry thermal cond W m-1 K-1)
    # Approximate mineral heat capacity ~ 2.0e6 J m-3 K-1 scaled by (1 - porosity)
    heatcap = np.clip(2.0e6 * (1.0 - ptf1["porosity"]) / 0.55, 1.2e6, 2.5e6)
    therm_k = np.clip(0.25 + 0.15 * (sand1 / 100.0), 0.20, 0.50)
    # Annual air/soil temperature proxy declining with elevation for deep thermal damping boundary
    temp_deep = np.clip(22.0 + cfg.temp_lapse_c_per_m * dem, -5.0, 22.0)

    write_pcraster_map(heatcap, cfg.spatial_dir / "soilheatcap.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(therm_k, cfg.spatial_dir / "soilthermalK.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, 2.0), cfg.spatial_dir / "dampdepth.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(temp_deep, cfg.spatial_dir / "temp_damp.map", transform, crs, "VS_SCALAR", valid)

    # Snow parameters (rain-snow threshold 1.5 degC, melt coeff ~ 4.1e-8 m degC-1 s-1)
    write_pcraster_map(np.full_like(dem, 1.5), cfg.spatial_dir / "SnowRainTemp.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, 4.1e-8), cfg.spatial_dir / "snowmeltCoeff.map", transform, crs, "VS_SCALAR", valid)

    # Initial hydrological & thermal states (spun up further during first 2 years of simulation)
    init_swe = np.where(dem > 4200.0, 0.15, 0.0)
    write_pcraster_map(init_swe, cfg.spatial_dir / "Init_SWE.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.full_like(dem, 0.0), cfg.spatial_dir / "Init_streamflow.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.clip(0.85 * ptf1["theta_fc"], ptf1["theta_r"] * 1.2, ptf1["porosity"] * 0.9), cfg.spatial_dir / "Init_soilmoisture.L1.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.clip(0.90 * ptf2["theta_fc"], ptf2["theta_r"] * 1.2, ptf2["porosity"] * 0.9), cfg.spatial_dir / "Init_soilmoisture.L2.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(np.clip(0.95 * ptf3["theta_fc"], ptf3["theta_r"] * 1.2, ptf3["porosity"] * 0.9), cfg.spatial_dir / "Init_soilmoisture.L3.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(temp_deep, cfg.spatial_dir / "Init_soiltemp.map", transform, crs, "VS_SCALAR", valid)

    print(f"[done] Exported SoilGrids-derived soil, thermal, snow, and initial hydro maps to {cfg.spatial_dir}")


if __name__ == "__main__":
    run(TeestaConfig())
