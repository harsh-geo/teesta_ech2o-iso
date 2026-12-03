"""End-to-end orchestrator to download and build the Teesta EcH2O-iso dataset."""

from __future__ import annotations

import argparse
import importlib
from pathlib import Path

from config_teesta_prep import TeestaConfig


def main() -> None:
    parser = argparse.ArgumentParser(description="Download and prepare all EcH2O-iso inputs for Teesta (500m, 2019-2023).")
    parser.add_argument("--base-dir", type=Path, default=None, help="Override output model directory")
    parser.add_argument("--start-date", default=None, help="Start date YYYY-MM-DD (default: 2019-01-01)")
    parser.add_argument("--end-date", default=None, help="End date YYYY-MM-DD (default: 2023-12-31)")
    parser.add_argument("--resolution-m", type=float, default=None, help="Grid resolution in meters (default: 500)")
    parser.add_argument(
        "--iso-source",
        choices=["sikkim", "zenodo", "oipc", "field", "synthetic"],
        default=None,
        help="Isotope source (auto-defaults to 'sikkim' if raw_data/Sikkim_database.xlsx exists)",
    )
    parser.add_argument("--blend-zenodo", action="store_true", help="Blend Zenodo 2019-2023 monthly anomalies into Sikkim model")
    parser.add_argument("--field-csv", type=Path, default=None, help="Dated field isotope CSV when --iso-source=field")
    parser.add_argument("--skip-era5", action="store_true", help="Skip ERA5-Land CDS download (e.g. before setting up ~/.cdsapirc)")
    args = parser.parse_args()

    cfg = TeestaConfig()
    if args.base_dir:
        cfg.base_dir = args.base_dir
    if args.start_date:
        cfg.start_date = args.start_date
    if args.end_date:
        cfg.end_date = args.end_date
    if args.resolution_m:
        cfg.resolution_m = args.resolution_m

    step1 = importlib.import_module("01_download_dem_and_delineate")
    step2 = importlib.import_module("02_download_soilgrids")
    step3 = importlib.import_module("03_download_landcover_and_veg")
    step4 = importlib.import_module("04_download_era5land")
    step5 = importlib.import_module("05_prepare_isotopes_and_configs")

    step1.run(cfg)
    step2.run(cfg)
    step3.run(cfg)
    if not args.skip_era5:
        step4.run(cfg)
    else:
        print("[skip] Skipping ERA5-Land download (--skip-era5).")
    step5.run(cfg, iso_source=args.iso_source, field_csv=args.field_csv, blend_zenodo=args.blend_zenodo)


if __name__ == "__main__":
    main()
