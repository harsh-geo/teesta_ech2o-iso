"""
Download Copernicus GLO-30 DEM tiles for Sikkim / Upper-Mid Teesta,
reproject to UTM 45N at 500 m, delineate the watershed upstream of Sevoke,
and export core EcH2O-iso geometry, drainage, channel, gauge, and climate zone maps.
"""

from __future__ import annotations

import heapq
import math
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.transform import Affine, from_origin

from config_teesta_prep import TeestaConfig
from utils import download_file, write_pcraster_map

COPDEM_30M_BASE = "https://copernicus-dem-30m.s3.amazonaws.com"

# PCRaster LDD direction codes:
#   7  8  9
#   4  5  6
#   1  2  3
NEIGHBORS: List[Tuple[int, int, int, float]] = [
    (-1, -1, 7, math.sqrt(2.0)),
    (-1, 0, 8, 1.0),
    (-1, 1, 9, math.sqrt(2.0)),
    (0, -1, 4, 1.0),
    (0, 1, 6, 1.0),
    (1, -1, 1, math.sqrt(2.0)),
    (1, 0, 2, 1.0),
    (1, 1, 3, math.sqrt(2.0)),
]

LDD_TO_DELTA: Dict[int, Tuple[int, int]] = {code: (dr, dc) for dr, dc, code, _ in NEIGHBORS}
LDD_TO_DELTA[5] = (0, 0)


def copdem_tile_urls(bbox_wgs84: Tuple[float, float, float, float]) -> List[Tuple[str, str]]:
    """Return (tile_name, https_url) for 1x1 deg Copernicus GLO-30 DEM tiles intersecting bbox."""
    west, south, east, north = bbox_wgs84
    lat_min = math.floor(south)
    lat_max = math.floor(north)
    lon_min = math.floor(west)
    lon_max = math.floor(east)

    tiles = []
    for lat in range(lat_min, lat_max + 1):
        for lon in range(lon_min, lon_max + 1):
            ns = f"N{abs(lat):02d}" if lat >= 0 else f"S{abs(lat):02d}"
            ew = f"E{abs(lon):03d}" if lon >= 0 else f"W{abs(lon):03d}"
            stem = f"Copernicus_DSM_COG_10_{ns}_00_{ew}_00_DEM"
            url = f"{COPDEM_30M_BASE}/{stem}/{stem}.tif"
            tiles.append((f"{stem}.tif", url))
    return tiles


def priority_flood_and_d8(
    dem: np.ndarray, valid_mask: np.ndarray, cellsize: float
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Fill depressions with Priority-Flood and compute cycle-free PCRaster LDD (1..9)
    and upstream D8 flow accumulation (cell count).

    By assigning each cell a lexicographical potential (filled_elev, pop_rank)
    where pop_rank strictly increases in heap pop order, routing along steepest
    descent (or minimum pop_rank when flat) guarantees a strict DAG (zero cycles).
    """
    nrows, ncols = dem.shape
    filled = dem.astype(np.float64, copy=True)
    rank = np.full((nrows, ncols), -1, dtype=np.int64)
    visited = np.zeros((nrows, ncols), dtype=bool)
    heap: List[Tuple[float, int, int, int]] = []
    counter = 0

    # Seed Priority-Flood with valid cells bordering NoData or raster edge
    for r in range(nrows):
        for c in range(ncols):
            if not valid_mask[r, c]:
                continue
            is_edge = r == 0 or r == nrows - 1 or c == 0 or c == ncols - 1
            if not is_edge:
                for dr, dc, _, _ in NEIGHBORS:
                    if not valid_mask[r + dr, c + dc]:
                        is_edge = True
                        break
            if is_edge:
                visited[r, c] = True
                heapq.heappush(heap, (float(filled[r, c]), counter, r, c))
                counter += 1

    pop_seq = 0
    order_cells: List[Tuple[int, int]] = []

    while heap:
        elev, _, r, c = heapq.heappop(heap)
        filled[r, c] = elev
        rank[r, c] = pop_seq
        pop_seq += 1
        order_cells.append((r, c))

        for dr, dc, _, _ in NEIGHBORS:
            nr, nc = r + dr, c + dc
            if 0 <= nr < nrows and 0 <= nc < ncols and valid_mask[nr, nc] and not visited[nr, nc]:
                visited[nr, nc] = True
                ne = max(float(filled[nr, nc]), elev)
                heapq.heappush(heap, (ne, counter, nr, nc))
                counter += 1

    # Compute D8 flow direction using (filled_elev, rank)
    ldd = np.full((nrows, ncols), 255, dtype=np.uint8)
    for r, c in order_cells:
        best_code = 5
        best_slope = 0.0
        best_rank = rank[r, c]
        e0 = filled[r, c]

        # First look for strictly lower neighbors (steepest descent)
        for dr, dc, code, dist_mult in NEIGHBORS:
            nr, nc = r + dr, c + dc
            if 0 <= nr < nrows and 0 <= nc < ncols and valid_mask[nr, nc]:
                de = e0 - filled[nr, nc]
                if de > 0.0:
                    s = de / (cellsize * dist_mult)
                    if s > best_slope or (s == best_slope and rank[nr, nc] < best_rank):
                        best_slope = s
                        best_code = code
                        best_rank = rank[nr, nc]

        # If flat (best_slope == 0), drain to equal-elevation neighbor with lowest pop_rank
        if best_code == 5:
            for dr, dc, code, _ in NEIGHBORS:
                nr, nc = r + dr, c + dc
                if 0 <= nr < nrows and 0 <= nc < ncols and valid_mask[nr, nc]:
                    if filled[nr, nc] <= e0 and rank[nr, nc] < best_rank:
                        best_rank = rank[nr, nc]
                        best_code = code

        ldd[r, c] = best_code

    # Accumulate upstream cell counts from highest (last popped) to lowest (first popped)
    acc = np.zeros((nrows, ncols), dtype=np.int64)
    acc[valid_mask] = 1
    for r, c in reversed(order_cells):
        code = int(ldd[r, c])
        if code != 5 and code in LDD_TO_DELTA:
            dr, dc = LDD_TO_DELTA[code]
            nr, nc = r + dr, c + dc
            if 0 <= nr < nrows and 0 <= nc < ncols and valid_mask[nr, nc]:
                acc[nr, nc] += acc[r, c]

    return filled, ldd, acc, rank


def delineate_upstream(ldd: np.ndarray, valid_mask: np.ndarray, out_r: int, out_c: int) -> np.ndarray:
    """Trace all cells draining into (out_r, out_c) using reverse LDD adjacency."""
    nrows, ncols = ldd.shape
    children: Dict[Tuple[int, int], List[Tuple[int, int]]] = {}
    ys, xs = np.where(valid_mask)
    for r, c in zip(ys, xs):
        code = int(ldd[r, c])
        if code == 5 or code not in LDD_TO_DELTA:
            continue
        dr, dc = LDD_TO_DELTA[code]
        nr, nc = r + dr, c + dc
        if 0 <= nr < nrows and 0 <= nc < ncols and valid_mask[nr, nc]:
            children.setdefault((int(nr), int(nc)), []).append((int(r), int(c)))

    basin_mask = np.zeros((nrows, ncols), dtype=bool)
    stack = [(int(out_r), int(out_c))]
    basin_mask[out_r, out_c] = True
    while stack:
        cur = stack.pop()
        for ch in children.get(cur, []):
            if not basin_mask[ch]:
                basin_mask[ch] = True
                stack.append(ch)
    return basin_mask


def verify_ldd_acyclic(ldd: np.ndarray, mask: np.ndarray) -> None:
    """Sanity-check that SortGridLDD topological order finishes across all valid cells."""
    nrows, ncols = ldd.shape
    ys, xs = np.where(mask)
    remaining = set(zip(ys.tolist(), xs.tolist()))
    # Check 1-cell border is empty
    if np.any(mask[0, :]) or np.any(mask[-1, :]) or np.any(mask[:, 0]) or np.any(mask[:, -1]):
        raise RuntimeError("Watershed mask touches raster edge; 1-cell NoData buffer violated.")

    # Kahn's topological check
    indeg: Dict[Tuple[int, int], int] = {cell: 0 for cell in remaining}
    down: Dict[Tuple[int, int], Tuple[int, int]] = {}
    for r, c in remaining:
        code = int(ldd[r, c])
        if code < 1 or code > 9:
            raise RuntimeError(f"Invalid LDD code {code} at ({r}, {c})")
        if code == 5:
            continue
        dr, dc = LDD_TO_DELTA[code]
        nxt = (r + dr, c + dc)
        if nxt not in remaining:
            raise RuntimeError(f"LDD at ({r},{c}) points outside watershed mask to {nxt}")
        down[(r, c)] = nxt
        indeg[nxt] += 1

    q = [cell for cell, deg in indeg.items() if deg == 0]
    visited_cnt = 0
    while q:
        cur = q.pop()
        visited_cnt += 1
        nxt = down.get(cur)
        if nxt is not None:
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                q.append(nxt)
    if visited_cnt != len(remaining):
        raise RuntimeError(f"LDD cycle detected: sorted {visited_cnt} of {len(remaining)} cells")


def snap_to_stream(
    acc: np.ndarray, valid_mask: np.ndarray, transform: Affine, crs: str, lat: float, lon: float, radius_m: float
) -> Tuple[int, int]:
    """Project (lat, lon) to raster coordinates and snap to maximum accumulation cell within radius_m."""
    transformer = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    x, y = transformer.transform(lon, lat)
    col_f, row_f = ~transform * (x, y)
    r0, c0 = int(round(row_f)), int(round(col_f))
    rad_cells = max(1, int(math.ceil(radius_m / abs(transform.a))))

    nrows, ncols = acc.shape
    r_lo, r_hi = max(0, r0 - rad_cells), min(nrows, r0 + rad_cells + 1)
    c_lo, c_hi = max(0, c0 - rad_cells), min(ncols, c0 + rad_cells + 1)

    sub_acc = np.where(valid_mask[r_lo:r_hi, c_lo:c_hi], acc[r_lo:r_hi, c_lo:c_hi], -1)
    best_idx = np.unravel_index(np.argmax(sub_acc), sub_acc.shape)
    if sub_acc[best_idx] <= 0:
        raise RuntimeError(f"No valid DEM cells found within {radius_m} m of ({lat}, {lon})")
    return r_lo + int(best_idx[0]), c_lo + int(best_idx[1])


def compute_slope(dem: np.ndarray, mask: np.ndarray, cellsize: float) -> np.ndarray:
    """Compute local terrain slope (rise/run, m m-1) using central/one-sided differences."""
    dem_fill = dem.astype(np.float64, copy=True)
    # Fill immediate invalid neighbors with cell value to prevent artificial boundary cliffs
    nrows, ncols = dem.shape
    slope = np.full((nrows, ncols), np.nan, dtype=np.float32)

    for r in range(1, nrows - 1):
        for c in range(1, ncols - 1):
            if not mask[r, c]:
                continue
            zc = dem_fill[r, c]
            zw = dem_fill[r, c - 1] if mask[r, c - 1] else zc
            ze = dem_fill[r, c + 1] if mask[r, c + 1] else zc
            zn = dem_fill[r - 1, c] if mask[r - 1, c] else zc
            zs = dem_fill[r + 1, c] if mask[r + 1, c] else zc
            dx_w = 2.0 * cellsize if (mask[r, c - 1] and mask[r, c + 1]) else cellsize
            dy_h = 2.0 * cellsize if (mask[r - 1, c] and mask[r + 1, c]) else cellsize
            dzdx = (ze - zw) / dx_w if dx_w > 0 else 0.0
            dzdy = (zs - zn) / dy_h if dy_h > 0 else 0.0
            s = math.hypot(dzdx, dzdy)
            slope[r, c] = max(s, 1e-4)  # CheckMaps.cpp requires slope > 0
    return slope


def run(cfg: TeestaConfig) -> None:
    cfg.ensure_dirs()
    dem_raw_dir = cfg.raw_dir / "copdem_30m"
    dem_raw_dir.mkdir(parents=True, exist_ok=True)

    # 1. Download Copernicus GLO-30 tiles
    tile_paths: List[Path] = []
    for fname, url in copdem_tile_urls(cfg.bbox_wgs84):
        tile_paths.append(download_file(url, dem_raw_dir / fname))

    # 2. Mosaic & warp to target UTM grid (500 m, EPSG:32645)
    west, south, east, north = cfg.bbox_wgs84
    transformer = Transformer.from_crs("EPSG:4326", cfg.target_crs, always_xy=True)
    xs, ys = transformer.transform([west, east, west, east], [south, south, north, north])
    xmin = math.floor(min(xs) / cfg.resolution_m) * cfg.resolution_m
    xmax = math.ceil(max(xs) / cfg.resolution_m) * cfg.resolution_m
    ymin = math.floor(min(ys) / cfg.resolution_m) * cfg.resolution_m
    ymax = math.ceil(max(ys) / cfg.resolution_m) * cfg.resolution_m

    warped_dem_tif = cfg.raw_dir / "teesta_bbox_dem_500m.tif"
    if warped_dem_tif.exists():
        warped_dem_tif.unlink()

    cmd = [
        "gdalwarp",
        "-q",
        "-overwrite",
        "-t_srs",
        cfg.target_crs,
        "-te",
        str(xmin),
        str(ymin),
        str(xmax),
        str(ymax),
        "-tr",
        str(cfg.resolution_m),
        str(cfg.resolution_m),
        "-r",
        "bilinear",
        "-dstnodata",
        "-9999",
        "-co",
        "COMPRESS=LZW",
        *[str(p) for p in tile_paths],
        str(warped_dem_tif),
    ]
    subprocess.run(cmd, check=True)

    with rasterio.open(warped_dem_tif) as src:
        dem_full = src.read(1).astype(np.float64)
        transform_full = src.transform
        valid_full = np.isfinite(dem_full) & (~np.isclose(dem_full, -9999.0))

    # 3. Fill sinks, compute D8 LDD & accumulation, snap Sevoke outlet, delineate
    filled_full, ldd_full, acc_full, _ = priority_flood_and_d8(
        dem_full, valid_full, cfg.resolution_m
    )
    out_r, out_c = snap_to_stream(
        acc_full, valid_full, transform_full, cfg.target_crs,
        cfg.outlet_lat, cfg.outlet_lon, cfg.outlet_snap_radius_m,
    )
    print(
        f"[outlet] Snapped Sevoke outlet to row={out_r}, col={out_c}, "
        f"elev={dem_full[out_r, out_c]:.1f} m, area={acc_full[out_r, out_c] * (cfg.resolution_m**2) / 1e6:.1f} km^2"
    )

    basin_mask_full = delineate_upstream(ldd_full, valid_full, out_r, out_c)
    ldd_full[out_r, out_c] = 5  # Enforce Sevoke outlet as the sole domain pit

    # 4. Crop tightly around delineated basin + 2-cell NoData padding (>=1 cell required)
    ys, xs = np.where(basin_mask_full)
    pad = 2
    r_min = max(0, int(ys.min()) - pad)
    r_max = min(dem_full.shape[0], int(ys.max()) + pad + 1)
    c_min = max(0, int(xs.min()) - pad)
    c_max = min(dem_full.shape[1], int(xs.max()) + pad + 1)

    # If slice happened to hit edge of dem_full without 1-cell border, pad arrays by 1 cell
    mask = basin_mask_full[r_min:r_max, c_min:c_max]
    dem_crop = dem_full[r_min:r_max, c_min:c_max]
    ldd_crop = ldd_full[r_min:r_max, c_min:c_max]
    acc_crop = acc_full[r_min:r_max, c_min:c_max]

    ulx, uly = transform_full * (c_min, r_min)
    extra_top = 1 if np.any(mask[0, :]) else 0
    extra_bot = 1 if np.any(mask[-1, :]) else 0
    extra_left = 1 if np.any(mask[:, 0]) else 0
    extra_right = 1 if np.any(mask[:, -1]) else 0
    if extra_top or extra_bot or extra_left or extra_right:
        mask = np.pad(mask, ((extra_top, extra_bot), (extra_left, extra_right)), constant_values=False)
        dem_crop = np.pad(dem_crop, ((extra_top, extra_bot), (extra_left, extra_right)), constant_values=-9999.0)
        ldd_crop = np.pad(ldd_crop, ((extra_top, extra_bot), (extra_left, extra_right)), constant_values=255)
        acc_crop = np.pad(acc_crop, ((extra_top, extra_bot), (extra_left, extra_right)), constant_values=0)
        ulx -= extra_left * cfg.resolution_m
        uly += extra_top * cfg.resolution_m

    transform = from_origin(ulx, uly, cfg.resolution_m, cfg.resolution_m)
    verify_ldd_acyclic(ldd_crop, mask)

    # 5. Export DEM, slope, ldd, accuflux
    slope_crop = compute_slope(dem_crop, mask, cfg.resolution_m)
    write_pcraster_map(dem_crop, cfg.spatial_dir / "DEM.map", transform, cfg.target_crs, "VS_SCALAR", mask)
    write_pcraster_map(dem_crop, cfg.spatial_dir / "base.map", transform, cfg.target_crs, "VS_SCALAR", mask)
    write_pcraster_map(slope_crop, cfg.spatial_dir / "slope.map", transform, cfg.target_crs, "VS_SCALAR", mask)
    write_pcraster_map(ldd_crop, cfg.spatial_dir / "ldd.map", transform, cfg.target_crs, "VS_LDD", mask)
    write_pcraster_map(acc_crop.astype(np.float32), cfg.spatial_dir / "accuflux.map", transform, cfg.target_crs, "VS_SCALAR", mask)

    # 6. Channel maps (CheckMaps.cpp requires chanwidth >= 0; <=0 means non-channel)
    cell_area_km2 = (cfg.resolution_m ** 2) / 1e6
    up_area_km2 = acc_crop.astype(np.float64) * cell_area_km2
    is_channel = mask & (up_area_km2 >= cfg.channel_area_km2)
    chanwidth = np.zeros_like(dem_crop, dtype=np.float32)
    chanwidth[is_channel] = np.clip(2.5 * np.power(up_area_km2[is_channel], 0.4), 2.0, 250.0)
    write_pcraster_map(chanwidth, cfg.spatial_dir / "chanwidth.map", transform, cfg.target_crs, "VS_SCALAR", mask)
    write_pcraster_map(np.full_like(dem_crop, 0.045, dtype=np.float32), cfg.spatial_dir / "chanmanningn.map", transform, cfg.target_crs, "VS_SCALAR", mask)
    write_pcraster_map(np.full_like(dem_crop, 0.02, dtype=np.float32), cfg.spatial_dir / "chanparam.map", transform, cfg.target_crs, "VS_SCALAR", mask)

    # 7. TS_mask.map (1=Sevoke outlet, 2..N=extra gauges snapped within basin)
    tsmask = np.zeros_like(dem_crop, dtype=np.float32)
    out_r_c = out_r - r_min + extra_top
    out_c_c = out_c - c_min + extra_left
    tsmask[out_r_c, out_c_c] = 1.0
    for gid, (gname, glat, glon) in cfg.extra_gauges.items():
        if not (1 < gid <= 31):
            continue
        try:
            gr, gc = snap_to_stream(acc_crop, mask, transform, cfg.target_crs, glat, glon, cfg.outlet_snap_radius_m)
            if tsmask[gr, gc] == 0:
                tsmask[gr, gc] = float(gid)
                print(f"[gauge] {gid} ({gname}) -> row={gr}, col={gc}, area={up_area_km2[gr, gc]:.1f} km^2")
        except Exception as exc:
            print(f"[warn] Could not place gauge {gname}: {exc}")
    write_pcraster_map(tsmask, cfg.spatial_dir / "Tsmask.map", transform, cfg.target_crs, "VS_SCALAR", mask)

    # 8. Elevation-band ClimateZones.map + elev_bands.csv
    edges = cfg.elev_band_edges_m
    climzones = np.zeros(dem_crop.shape, dtype=np.int32)
    band_rows = []
    zone_counter = 1
    for b_idx in range(len(edges) - 1):
        lo, hi = edges[b_idx], edges[b_idx + 1]
        in_band = mask & (dem_crop >= lo) & (dem_crop < hi)
        if np.any(in_band):
            climzones[in_band] = zone_counter
            band_rows.append(
                {
                    "zone_id": zone_counter,
                    "elev_min_m": lo,
                    "elev_max_m": hi,
                    "elev_mean_m": float(np.mean(dem_crop[in_band])),
                    "cell_count": int(np.sum(in_band)),
                    "area_km2": float(np.sum(in_band) * cell_area_km2),
                }
            )
            zone_counter += 1

    write_pcraster_map(climzones, cfg.climate_dir / "ClimZones.map", transform, cfg.target_crs, "VS_NOMINAL", mask)
    pd.DataFrame(band_rows).to_csv(cfg.climate_dir / "elev_bands.csv", index=False)

    basin_area = int(np.sum(mask)) * cell_area_km2
    print(
        f"[done] Basin grid {dem_crop.shape[0]}x{dem_crop.shape[1]} ({int(np.sum(mask))} cells, "
        f"{basin_area:.1f} km^2), elev {dem_crop[mask].min():.0f}-{dem_crop[mask].max():.0f} m, "
        f"{zone_counter - 1} climate elevation zones."
    )


if __name__ == "__main__":
    run(TeestaConfig())
