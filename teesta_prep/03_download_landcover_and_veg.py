"""
Stream ESA WorldCover 10m 2021 tiles via GDAL /vsicurl/ for Teesta,
reclassify into EcH2O-iso ForestPatches, generate surface optical/roughness maps,
and create valid 41-column SpeciesParams.tab and initial Specs*.tab tables.
"""

from __future__ import annotations

import math
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import rasterio
from pyproj import Transformer

from config_teesta_prep import TeestaConfig
from utils import read_domain_grid, write_pcraster_map

WORLDCOVER_BASE = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map"

# 41-column header expected by SetSpeciesParameters.cpp
SPECIES_PARAMS_COLS = [
    "SpeciesID", "NPP/GPPRatio", "gsmax(ms-1)", "CanopyQuantumEffic(gCJ-1)",
    "MaxForestAge(yrs)", "OptimalTemp(C)", "MaxTemp(C)", "MinTemp(C)",
    "FoliageAllocCoef_a", "FoliageAllocCoef_b", "StemAllocCoef_a", "StemAllocCoef_b",
    "gs_light_coeff(Wm-2)", "gs_vpd_coeff(m-1)", "gs_psi_low(m)", "gs_psi_high(m)",
    "WiltingPnt(m)", "SpecificLeafArea(m2g-1)", "SpecificRootArea(m2g-1)", "Crown2StemDRat",
    "TreeShapeParam", "WoodDens(gCm-3)", "Fhdmax", "Fhdmin",
    "LeafTurnoverRate(s-1)", "MaxLeafTurnoverWaterStress(s-1)", "LeafTurnoverWaterStressParam",
    "MaxLeafTurnoverTempStress(s-1)", "LeafTurnoverTempStressParam", "ColdStressParam(degC)",
    "RootTurnoverRate(s-1)", "MaxCanStorageParam(m)", "albedo", "emissivity",
    "KBeers", "CanopyWatEffic(gCm-1)", "Kroot(m-1)", "vegtype",
    "DeadGrassLeafTurnoverRate(s-1)", "DeadGrassLeafTurnoverTempAdjustment(degC)", "MaximumLAI(m2 m-2)",
]


def worldcover_vsicurl_urls(bbox_wgs84: Tuple[float, float, float, float]) -> List[str]:
    """ESA WorldCover tiles are 3x3 deg aligned to multiples of 3."""
    west, south, east, north = bbox_wgs84
    lat_start = int(math.floor(south / 3.0) * 3)
    lat_end = int(math.floor(north / 3.0) * 3)
    lon_start = int(math.floor(west / 3.0) * 3)
    lon_end = int(math.floor(east / 3.0) * 3)

    urls = []
    for lat in range(lat_start, lat_end + 1, 3):
        for lon in range(lon_start, lon_end + 1, 3):
            ns = f"N{abs(lat):02d}" if lat >= 0 else f"S{abs(lat):02d}"
            ew = f"E{abs(lon):03d}" if lon >= 0 else f"W{abs(lon):03d}"
            url = f"{WORLDCOVER_BASE}/ESA_WorldCover_10m_2021_v200_{ns}{ew}_Map.tif"
            urls.append(f"/vsicurl?max_retry=4&retry_delay=2&list_dir=no&url={url}")
    return urls


def write_ech2o_table(path: Path, rows: List[List[float]], col_names: List[str], row_header: str) -> None:
    """Write EcH2O tab-delimited table matching Table2grid.cpp / SpeciesParams.tab layout."""
    nrows = len(rows)
    ncols = len(rows[0])
    with open(path, "w", encoding="ascii") as f:
        f.write(f"{nrows}\t{ncols}\n")
        for row in rows:
            f.write("\t".join(f"{v:g}" if isinstance(v, (int, float)) else str(v) for v in row) + "\n")
        f.write(f"{row_header}\n")
        f.write("\t".join(col_names) + "\n")


def run(cfg: TeestaConfig) -> None:
    cfg.ensure_dirs()
    dem_map = cfg.spatial_dir / "DEM.map"
    if not dem_map.exists():
        raise FileNotFoundError(f"Missing {dem_map}; run 01_download_dem_and_delineate.py first.")

    dem, valid, transform, crs = read_domain_grid(dem_map)
    nrows, ncols = dem.shape
    lc_cache = cfg.raw_dir / "worldcover"
    lc_cache.mkdir(parents=True, exist_ok=True)

    # Warp ESA WorldCover 10m to 100m sub-grid (exact 5x5 subcells inside each 500m pixel)
    sub_factor = max(1, int(round(cfg.resolution_m / 100.0)))
    sub_tif = lc_cache / "worldcover_100m_subgrid.tif"
    if not sub_tif.exists():
        x_res = abs(transform.a)
        y_res = abs(transform.e)
        xmin = transform.c
        ymax = transform.f
        xmax = xmin + ncols * x_res
        ymin = ymax - nrows * y_res
        urls = worldcover_vsicurl_urls(cfg.bbox_wgs84)
        print(f"[worldcover] Streaming {len(urls)} ESA WorldCover tile(s) at sub-grid resolution...")
        cmd = [
            "gdalwarp", "-q", "-overwrite",
            "-t_srs", crs,
            "-te", str(xmin), str(ymin), str(xmax), str(ymax),
            "-ts", str(ncols * sub_factor), str(nrows * sub_factor),
            "-r", "mode",
            "-dstnodata", "0",
            "-co", "COMPRESS=LZW",
            *urls,
            str(sub_tif),
        ]
        subprocess.run(cmd, check=True)

    with rasterio.open(sub_tif) as src:
        wc_sub = src.read(1)

    # Reshape into (nrows, sub_factor, ncols, sub_factor) -> fractions per 500m cell
    blocks = wc_sub.reshape(nrows, sub_factor, ncols, sub_factor)
    f_tree = np.mean(blocks == 10, axis=(1, 3))
    f_shrub = np.mean(blocks == 20, axis=(1, 3))
    f_grass = np.mean(blocks == 30, axis=(1, 3))
    f_crop = np.mean(blocks == 40, axis=(1, 3))
    f_moss = np.mean(blocks == 100, axis=(1, 3))
    f_snow = np.mean(blocks == 70, axis=(1, 3))
    f_bare = np.mean((blocks == 50) | (blocks == 60) | (blocks == 80), axis=(1, 3))

    # Assign 6 ForestPatches classes reflecting Teesta eco-hydrological belts:
    # 1: Lower/mid broadleaf forest (<2200 m, tree dominated)
    # 2: Upper montane/subalpine conifer forest (>=2200 m, tree dominated)
    # 3: Shrubland / alpine meadow / moss-lichen
    # 4: Cropland / terraced agriculture
    # 5: High-elevation bare rock / built-up / water
    # 6: Perennial snow / glacier cover
    f_herb = f_shrub + f_grass + f_moss
    patches = np.ones((nrows, ncols), dtype=np.int32)
    dom_idx = np.argmax(np.stack([f_tree, f_herb, f_crop, f_bare, f_snow], axis=0), axis=0)
    patches[(dom_idx == 0) & (dem < 2200.0)] = 1
    patches[(dom_idx == 0) & (dem >= 2200.0)] = 2
    patches[dom_idx == 1] = 3
    patches[dom_idx == 2] = 4
    patches[dom_idx == 3] = 5
    patches[dom_idx == 4] = 6

    write_pcraster_map(patches, cfg.spatial_dir / "patches.map", transform, crs, "VS_NOMINAL", valid)

    # Surface optical & roughness maps conditioned on land cover
    albedo = np.clip(0.14 * f_tree + 0.20 * (f_herb + f_crop) + 0.26 * f_bare + 0.62 * f_snow, 0.12, 0.70)
    albedo = np.where((f_tree + f_herb + f_crop + f_bare + f_snow) < 0.1, 0.22, albedo)
    emissivity = np.clip(0.97 * (1.0 - f_snow) + 0.99 * f_snow, 0.92, 0.99)
    randrough = np.clip(0.08 * f_tree + 0.04 * (f_herb + f_crop) + 0.03 * f_bare + 0.01 * f_snow, 0.01, 0.15)

    write_pcraster_map(albedo, cfg.spatial_dir / "albedo.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(emissivity, cfg.spatial_dir / "emissivity.map", transform, crs, "VS_SCALAR", valid)
    write_pcraster_map(randrough, cfg.spatial_dir / "randrough.map", transform, crs, "VS_SCALAR", valid)

    # SpeciesParams.tab: 3 species (1=Subalpine Conifer [vegtype=0], 2=Broadleaf [vegtype=2], 3=Grass/Shrub/Crop [vegtype=1])
    # All 41 columns required by SetSpeciesParameters.cpp; TempMin < TempOpt < TempMax checked by checkForestDatabase.cpp
    species_rows = [
        # ID 1: Subalpine / Montane Conifer (vegtype=0)
        [1, 0.47, 0.008, 1.8e-6, 250, 15, 30, -2, 2.235, 0.006, 3.3, 6e-7, 280, 0.001, 160, 3.5, 160,
         0.004, 0.001, 4.0, 0.4, 220000, 100, 50, 8.5e-9, 1.8e-8, 0.2, 1.8e-8, 0.2, 0, 5.3e-9, 0.0006,
         0.10, 0.96, 0.55, 800, 4.5, 0, 0, 0, 6.5],
        # ID 2: Montane / Subtropical Broadleaf (vegtype=2)
        [2, 0.48, 0.010, 2.0e-6, 200, 20, 35, 2, 0.25, 0.20, 1.5, 0.0, 250, 0.001, 150, 3.2, 150,
         0.009, 0.002, 4.5, 0.45, 260000, 110, 55, 1.2e-8, 2.2e-8, 0.2, 3.5e-8, 0.2, 4, 6.0e-9, 0.0007,
         0.14, 0.96, 0.55, 750, 3.5, 2, 0, 0, 6.0],
        # ID 3: Alpine Meadow / Shrub / Crop Herb (vegtype=1)
        [3, 0.50, 0.012, 2.0e-6, 20, 16, 32, -2, 0.0, 0.0, 0.0, 0.0, 200, 0.001, 140, 2.8, 140,
         0.014, 0.003, 1.0, 0.5, 100000, 50, 20, 2.0e-8, 4.0e-8, 0.2, 4.0e-8, 0.2, -1, 1.2e-8, 0.0003,
         0.20, 0.96, 0.50, 650, 7.0, 1, 2.5e-8, 2.0, 3.5],
    ]
    write_ech2o_table(cfg.spatial_dir / "SpeciesParams.tab", species_rows, SPECIES_PARAMS_COLS, "numSpecs\tNumParams")

    # Initial vegetation state tables across the 6 ForestPatches
    patch_cols = ["PatchID", "Species1", "Species2", "Species3"]
    write_ech2o_table(
        cfg.spatial_dir / "SpecsProp.tab",
        [
            [1, 0.15, 0.70, 0.10],
            [2, 0.65, 0.15, 0.12],
            [3, 0.05, 0.05, 0.75],
            [4, 0.05, 0.15, 0.65],
            [5, 0.00, 0.00, 0.10],
            [6, 0.00, 0.00, 0.02],
        ],
        patch_cols, "NumPatches\tNumSpecies",
    )
    write_ech2o_table(
        cfg.spatial_dir / "SpecsLAI.tab",
        [
            [1, 3.5, 4.2, 2.0],
            [2, 3.8, 2.5, 1.5],
            [3, 2.0, 1.8, 1.8],
            [4, 2.5, 2.8, 2.2],
            [5, 0.5, 0.5, 0.4],
            [6, 0.2, 0.2, 0.2],
        ],
        patch_cols, "NumPatches\tNumSpecies",
    )
    write_ech2o_table(
        cfg.spatial_dir / "SpecsStemDens.tab",
        [
            [1, 0.08, 0.10, 0.0],
            [2, 0.12, 0.06, 0.0],
            [3, 0.04, 0.04, 0.0],
            [4, 0.04, 0.05, 0.0],
            [5, 0.01, 0.01, 0.0],
            [6, 0.01, 0.01, 0.0],
        ],
        patch_cols, "NumPatches\tNumSpecies",
    )
    write_ech2o_table(
        cfg.spatial_dir / "SpecsAge.tab",
        [
            [1, 60, 50, 2],
            [2, 80, 40, 2],
            [3, 30, 30, 2],
            [4, 20, 20, 1],
            [5, 10, 10, 1],
            [6, 10, 10, 1],
        ],
        patch_cols, "NumPatches\tNumSpecies",
    )
    write_ech2o_table(
        cfg.spatial_dir / "SpeciesBasalArea.tab",
        [
            [1, 0.04, 0.05, 0.0],
            [2, 0.05, 0.03, 0.0],
            [3, 0.02, 0.02, 0.0],
            [4, 0.02, 0.02, 0.0],
            [5, 0.005, 0.005, 0.0],
            [6, 0.005, 0.005, 0.0],
        ],
        patch_cols, "NumPatches\tNumSpecies",
    )
    write_ech2o_table(
        cfg.spatial_dir / "SpeciesHeight.tab",
        [
            [1, 18.0, 20.0, 0.6],
            [2, 22.0, 14.0, 0.4],
            [3, 10.0, 10.0, 0.4],
            [4, 12.0, 12.0, 0.8],
            [5, 3.0, 3.0, 0.2],
            [6, 2.0, 2.0, 0.1],
        ],
        patch_cols, "NumPatches\tNumSpecies",
    )
    write_ech2o_table(
        cfg.spatial_dir / "SpecsRootDensity.tab",
        [
            [1, 600, 650, 350],
            [2, 650, 450, 300],
            [3, 300, 300, 400],
            [4, 300, 350, 300],
            [5, 100, 100, 120],
            [6, 50, 50, 50],
        ],
        patch_cols, "NumPatches\tNumSpecies",
    )

    print(f"[done] Exported patches.map, surface maps, SpeciesParams.tab (3 species), and Specs*.tab to {cfg.spatial_dir}")


if __name__ == "__main__":
    run(TeestaConfig())
