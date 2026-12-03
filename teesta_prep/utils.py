"""Shared GIS, PCRaster CSF export, EcH2O binary climate writer, and download helpers."""

from __future__ import annotations

import os
import re
import struct
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Iterable, Optional, Sequence

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import Affine
import requests

PCRASTER_NODATA_SCALAR = -3.4028235e38
PCRASTER_NODATA_NOMINAL = -2147483647
PCRASTER_NODATA_LDD = 255


def download_file(url: str, dest: Path, chunk_size: int = 1024 * 1024, overwrite: bool = False) -> Path:
    """Stream-download a remote file to `dest` with atomic temp file handling."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and not overwrite and dest.stat().st_size > 0:
        print(f"[cache] Using existing {dest}")
        return dest

    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"[download] {url} -> {dest}")
    with requests.get(url, stream=True, timeout=120, headers={"User-Agent": "ech2o-iso-teesta-prep/1.0"}) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        written = 0
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(chunk_size=chunk_size):
                if chunk:
                    f.write(chunk)
                    written += len(chunk)
        if total > 0 and written < total:
            raise IOError(f"Incomplete download for {url}: got {written} of {total} bytes")
    tmp.replace(dest)
    return dest


def enforce_border_nodata(arr: np.ndarray, nodata_val) -> np.ndarray:
    """Enforce a 1-cell NoData border around the raster (required by EcH2O SortGridLDD)."""
    out = arr.copy()
    out[0, :] = nodata_val
    out[-1, :] = nodata_val
    out[:, 0] = nodata_val
    out[:, -1] = nodata_val
    return out


def write_pcraster_map(
    array: np.ndarray,
    out_path: Path,
    transform: Affine,
    crs: str,
    valuescale: str = "VS_SCALAR",
    valid_mask: Optional[np.ndarray] = None,
) -> Path:
    """
    Write a 2D NumPy array to a PCRaster CSF (.map) file using rasterio + gdal_translate.

    valuescale:
      - 'VS_SCALAR'  -> Float32 (for continuous physical maps & TS_mask)
      - 'VS_NOMINAL' -> Int32   (for ForestPatches, ClimZones)
      - 'VS_LDD'     -> Byte    (for ldd.map, values 1..9, 5=outlet)
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if valuescale == "VS_SCALAR":
        dtype, gdal_ot, nodata = np.float32, "Float32", np.float32(-9999.0)
    elif valuescale == "VS_NOMINAL":
        dtype, gdal_ot, nodata = np.int32, "Int32", np.int32(PCRASTER_NODATA_NOMINAL)
    elif valuescale == "VS_LDD":
        dtype, gdal_ot, nodata = np.uint8, "Byte", np.uint8(PCRASTER_NODATA_LDD)
    else:
        raise ValueError(f"Unsupported valuescale: {valuescale}")

    arr = np.asarray(array)
    if valid_mask is not None:
        out = np.full(arr.shape, nodata, dtype=dtype)
        out[valid_mask] = arr[valid_mask].astype(dtype)
    else:
        out = arr.astype(dtype, copy=True)

    out = enforce_border_nodata(out, nodata)

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_tif = Path(tmpdir) / "tmp.tif"
        with rasterio.open(
            tmp_tif,
            "w",
            driver="GTiff",
            height=out.shape[0],
            width=out.shape[1],
            count=1,
            dtype=dtype,
            crs=crs,
            transform=transform,
            nodata=float(nodata),
        ) as dst:
            dst.write(out, 1)

        cmd = [
            "gdal_translate",
            "-q",
            "-of",
            "PCRaster",
            "-ot",
            gdal_ot,
            "-mo",
            f"PCRASTER_VALUESCALE={valuescale}",
            str(tmp_tif),
            str(out_path),
        ]
        subprocess.run(cmd, check=True)

    return out_path


def read_domain_grid(dem_map: Path):
    """Read reference DEM.map metadata and valid-cell boolean mask."""
    with rasterio.open(dem_map) as src:
        dem = src.read(1)
        nodata = src.nodata
        if nodata is not None:
            valid = np.isfinite(dem) & (~np.isclose(dem, nodata))
        else:
            valid = np.isfinite(dem)
        # Ensure 1-cell border is never marked valid
        valid[0, :] = False
        valid[-1, :] = False
        valid[:, 0] = False
        valid[:, -1] = False
        return dem, valid, src.transform, src.crs.to_string() or "EPSG:32645"


def write_ech2o_bin(
    out_bin: Path,
    comment: str,
    zone_ids: Sequence[int],
    data_2d: np.ndarray,
    timesteps: Optional[Sequence[float]] = None,
    also_write_txt: bool = False,
) -> Path:
    """
    Write an EcH2O-iso climate/isotope binary file matching InitiateClimateMap.cpp
    and UpdateClimateMap.cpp byte-for-byte:
      - 256-byte comment header (padded with spaces/nulls)
      - int32 nTs
      - float32[nTs] timestamps
      - int32 nZones
      - uint32[nZones] zone IDs
      - float32[nTs * nZones] row-major data
    """
    out_bin = Path(out_bin)
    out_bin.parent.mkdir(parents=True, exist_ok=True)

    arr = np.asarray(data_2d, dtype=np.float32)
    if arr.ndim != 2:
        raise ValueError(f"Expected 2D array (nTs, nZones), got shape {arr.shape}")
    nts, nz = arr.shape
    if len(zone_ids) != nz:
        raise ValueError(f"zone_ids length ({len(zone_ids)}) != data columns ({nz})")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"Non-finite values found while writing {out_bin}")

    if timesteps is None:
        ts_arr = np.arange(1, nts + 1, dtype=np.float32)
    else:
        ts_arr = np.asarray(timesteps, dtype=np.float32)
        if len(ts_arr) != nts:
            raise ValueError("timesteps length mismatch")

    zids_arr = np.asarray(zone_ids, dtype=np.uint32)

    cmt_bytes = comment.encode("ascii", errors="replace")[:254] + b"\r\x00"
    cmt_padded = cmt_bytes.ljust(256, b" ")

    with open(out_bin, "wb") as f:
        f.write(cmt_padded)
        f.write(struct.pack("<i", nts))
        f.write(ts_arr.tobytes())
        f.write(struct.pack("<i", nz))
        f.write(zids_arr.tobytes())
        f.write(np.ascontiguousarray(arr, dtype="<f4").tobytes())

    if also_write_txt:
        txt_path = out_bin.with_suffix(".txt")
        with open(txt_path, "w", encoding="ascii") as tf:
            tf.write(comment[:255] + "\n")
            tf.write(f"{nts}\n")
            tf.write(" ".join(f"{v:g}" for v in ts_arr) + "\n")
            tf.write(f"{nz}\n")
            tf.write(" ".join(str(int(z)) for z in zids_arr) + "\n")
            for row in arr:
                tf.write("\t".join(f"{val:.6g}" for val in row) + "\n")

    return out_bin


def warp_to_reference(
    src_paths: Iterable[str | Path],
    dst_tif: Path,
    ref_transform: Affine,
    ref_shape: tuple[int, int],
    ref_crs: str,
    resampling: str = "bilinear",
    src_nodata: Optional[float] = None,
    dst_nodata: float = -9999.0,
) -> Path:
    """Warp one or more source rasters/VRTs onto the exact reference grid using gdalwarp."""
    dst_tif = Path(dst_tif)
    dst_tif.parent.mkdir(parents=True, exist_ok=True)
    if dst_tif.exists():
        dst_tif.unlink()

    nrows, ncols = ref_shape
    x_res = abs(ref_transform.a)
    y_res = abs(ref_transform.e)
    xmin = ref_transform.c
    ymax = ref_transform.f
    xmax = xmin + ncols * x_res
    ymin = ymax - nrows * y_res

    cmd = [
        "gdalwarp",
        "-q",
        "-overwrite",
        "-t_srs",
        ref_crs,
        "-te",
        str(xmin),
        str(ymin),
        str(xmax),
        str(ymax),
        "-ts",
        str(ncols),
        str(nrows),
        "-r",
        resampling,
        "-dstnodata",
        str(dst_nodata),
        "-co",
        "COMPRESS=LZW",
    ]
    if src_nodata is not None:
        cmd.extend(["-srcnodata", str(src_nodata)])
    cmd.extend([str(p) for p in src_paths])
    cmd.append(str(dst_tif))
    subprocess.run(cmd, check=True)
    return dst_tif


def read_xlsx_sheet(xlsx_path: Path, sheet_index: int = 0) -> pd.DataFrame:
    """
    Pure-stdlib XLSX reader (supports both sharedStrings and inlineStr cells)
    so no openpyxl dependency is required.
    """
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}

    def _col_idx(ref: str) -> int:
        m = re.match(r"([A-Z]+)", ref)
        idx = 0
        for ch in m.group(1):
            idx = idx * 26 + (ord(ch) - ord("A") + 1)
        return idx - 1

    with zipfile.ZipFile(xlsx_path, "r") as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            sroot = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in sroot.findall("m:si", ns):
                shared.append(
                    "".join(
                        t.text or ""
                        for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                    )
                )

        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rmap = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        sheets = wb.findall(".//m:sheet", ns)
        if sheet_index >= len(sheets):
            raise IndexError(f"Sheet index {sheet_index} out of range for {xlsx_path}")
        rid = sheets[sheet_index].attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
        target = "xl/" + rmap[rid].lstrip("/")
        if target.startswith("xl/xl/"):
            target = target[3:]

        ws_root = ET.fromstring(z.read(target))
        rows = []
        for row in ws_root.findall(".//m:sheetData/m:row", ns):
            rdict = {}
            for c in row.findall("m:c", ns):
                ci = _col_idx(c.attrib["r"])
                ctype = c.attrib.get("t", "")
                v = c.find("m:v", ns)
                if v is None or v.text is None:
                    ist = c.find("m:is", ns)
                    val = (
                        "".join(
                            x.text or ""
                            for x in ist.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                        )
                        if ist is not None
                        else ""
                    )
                elif ctype == "s":
                    val = shared[int(v.text)]
                else:
                    val = v.text
                rdict[ci] = val
            if rdict:
                rows.append([rdict.get(i, "") for i in range(max(rdict) + 1)])

    if len(rows) < 2:
        raise ValueError(f"Empty worksheet in {xlsx_path}")
    return pd.DataFrame(rows[1:], columns=rows[0])

