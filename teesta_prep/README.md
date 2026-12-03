# Teesta Basin Data Download, EcH2O-iso Preparation & Validation Pipeline

Scripts to download open geospatial/climate/isotope datasets, prepare a **500 m** **EcH₂O-iso V3.0** setup for the **Sikkim / Upper–Mid Teesta basin** (delineated upstream of Sevoke, `8,244.25 km²`) for **2019–2023**, and generate post-processing maps, validation metrics, and workflow documentation.

## 1. Collaborator Setup (Fresh Clone)

1. **Create the Python environment** from `environment.yml` at the repository root:
   ```bash
   conda env create -f ../environment.yml
   conda activate climate
   ```
   Requires `numpy`, `pandas`, `xarray`, `netCDF4`, `rasterio`, `pyproj`, `scipy`, `matplotlib`, `requests`, `cdsapi`, and `gdalwarp` / `gdal_translate` with PCRaster support.

2. **Compile the `ech2o_iso` executable** for your Linux machine:
   ```bash
   cd ../Release-Linux
   make -j8
   cd ../teesta_prep
   ```

3. **Run immediately with pre-built Teesta inputs (`Spatial/` + `Climate/`)**:
   All preprocessed 500 m spatial maps (`Spatial/`), ERA5-Land + isotope `.bin` forcings (`Climate/`), and configuration files (`config.ini`, `configTrck.ini`) are already included in `teesta_model/`.
   ```bash
   cd teesta_model
   OMP_NUM_THREADS=8 ../../Release-Linux/ech2o_iso config.ini
   ```
   *(Optional)* To inspect baseline plots/CSVs without waiting ~2.75 hours for a full 5-year simulation, download `teesta_baseline_Outputs.tar.gz` from the GitHub **Releases** page and extract it inside `teesta_prep/teesta_model/` (`tar -xzf teesta_baseline_Outputs.tar.gz`).

4. **Copernicus CDS API key** *(only needed if re-running `04_download_era5land.py`)*:
   Register at <https://cds.climate.copernicus.eu/>, accept the ERA5-Land terms, and save `~/.cdsapirc`:
   ```text
   url: https://cds.climate.copernicus.eu/api
   key: <YOUR-CDS-API-KEY>
   ```

## 2. Pipeline & Post-Processing Scripts

### Preprocessing (`01..05` or `run_all.py`)
1. **`01_download_dem_and_delineate.py`** — Copernicus GLO-30 DEM tiles → `EPSG:32645` 500 m grid (`284 × 180`), Priority-Flood sink fill, cycle-free D8 `ldd.map`, Sevoke (`8,244.25 km²`) / Singtam / Chungthang gauge masks (`Tsmask.map`), channel geometry, and 10 elevation bands (`ClimZones.map`).
2. **`02_download_soilgrids.py`** — ISRIC SoilGrids v2.0 + `BDTICM` via `/vsicurl/` + Saxton & Rawls (2006) PTFs → 3-layer soil hydraulics (`Ksat*.map`, `poros*.map`, `theta_r*.map`, `psi_ae*.map`, `BClambda*.map`), thermal, and snow rasters.
3. **`03_download_landcover_and_veg.py`** — ESA WorldCover 10m (2021) → `patches.map`, surface maps, 41-column `SpeciesParams.tab` (3 species), and `Specs*.tab`.
4. **`04_download_era5land.py`** — Hourly ERA5-Land (`2019–2023`) → 8 lapse-adjusted daily elevation-band `.bin` forcings + `isohyet.map`.
5. **`05_prepare_isotopes_and_configs.py`** — Uses `raw_data/Sikkim_database.xlsx` (`--iso-source sikkim`, or `--blend-zenodo` for Zenodo `18309766` anomalies) to prepare `d2H_precip.bin`, `d18O_precip.bin`, initial state maps, validation CSVs (`teesta_model/validation/`), and `config.ini` / `configTrck.ini`.

### Post-Processing, Validation & Reporting
* **`plot_isotope_maps.py`** — Generates annual compartment and seasonal channel δ¹⁸O / δ²H maps + `maps/geotiff/*.tif`.
* **`plot_validation_diagnostics.py`** — Generates stream-masked (`chanwidth > 0`) seasonal isotope maps (`del*_streams_seasonal.png`), `isotope_1to1_correspondence.png`, and `isotope_alternative_diagnostics.png`.
* **`plot_hydro_tracer_maps.py`** — Generates `d-excess`, `SWE`, `snowmelt`, stream-masked `discharge` maps + GeoTIFFs, and gauge/compartment `fMelt` + water age summary.
* **`validate_teesta_model.py`** — Exports `seasonal_isotope_validation_metrics.csv`, `water_balance_summary.csv`, `water_balance_monthly.csv`, `validation_report_summary.json`, plus `seasonal_isotope_comparison.png` and `water_balance_summary.png`.
* **`generate_flowchart.py`** — Generates the 3-stage modeling workflow diagram in `teesta_model/report/`.

## 3. Quick Usage

```bash
cd teesta_prep

# Full data download + setup from scratch (downloads raw_data/ into ignored folder):
python run_all.py

# Re-apply isotope configs without re-downloading climate:
python 05_prepare_isotopes_and_configs.py --iso-source sikkim

# Post-process completed Outputs/ into maps/, validation/, and metrics:
python plot_isotope_maps.py
python plot_validation_diagnostics.py
python plot_hydro_tracer_maps.py
python validate_teesta_model.py
```

## 4. Git Collaboration Guidelines

* Work on a dedicated feature/calibration branch (`git checkout -b calib/<experiment>`), never force-push `main`.
* `raw_data/` (except `Sikkim_database.xlsx`) and `Outputs/` are excluded by `.gitignore`. Commit updated configs, scripts, maps (`maps/`), validation summaries (`validation/`), and reports (`report/`), then open a Pull Request for review.
