"""Configuration for preparing EcH2O-iso inputs for the Sikkim / Upper-Mid Teesta basin."""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Tuple


@dataclass
class TeestaConfig:
    # Output directory (created inside workspace or custom path)
    base_dir: Path = Path(__file__).resolve().parent / "teesta_model"

    # Spatial extent & projection
    # EPSG:32645 = WGS 84 / UTM Zone 45N (covers 84E - 90E, meters)
    target_crs: str = "EPSG:32645"
    resolution_m: float = 500.0

    # Bounding box in WGS84 [west, south, east, north] covering Sikkim + Sevoke
    bbox_wgs84: Tuple[float, float, float, float] = (87.85, 26.75, 89.05, 28.25)

    # Outlet at Sevoke (Coronation Bridge / Sevoke gauge area on Teesta River)
    outlet_lat: float = 26.9029
    outlet_lon: float = 88.4733
    outlet_snap_radius_m: float = 3000.0

    # Stream threshold (minimum upstream contributing area in km^2 for channel network)
    channel_area_km2: float = 25.0

    # Simulation window (5 years: e.g. 2019-2020 spin-up + 2021-2023 evaluation)
    start_date: str = "2019-01-01"
    end_date: str = "2023-12-31"
    dt_seconds: int = 86400

    # Climate elevation bands (number of equal-elevation or custom bands across Teesta)
    # Using elevation bands ensures temperature, snow/rain, and isotopes follow topography.
    elev_band_edges_m: List[float] = field(
        default_factory=lambda: [0, 600, 1200, 1800, 2400, 3000, 3600, 4200, 4800, 5600, 9000]
    )

    # Temperature lapse rate (degC per m, negative = cooler with elevation)
    # Applied from ERA5-Land grid elevation to each elevation band mean elevation
    temp_lapse_c_per_m: float = -0.0065

    # Isotope altitude lapse rates (used for baseline downscaling across elevation bands)
    d18O_lapse_permil_per_m: float = -0.0022
    d2H_lapse_permil_per_m: float = -0.0176

    # Soil layer thicknesses (L1, L2 in m; L3 = Soil_depth - L1 - L2)
    soil_depth_l1_m: float = 0.15
    soil_depth_l2_m: float = 0.45
    min_total_soil_depth_m: float = 1.0
    max_total_soil_depth_m: float = 6.0

    # Optional additional gauge stations for TS_mask (label_id 2..31 -> (name, lat, lon))
    # ID 1 is automatically reserved for the Sevoke outlet.
    extra_gauges: Dict[int, Tuple[str, float, float]] = field(
        default_factory=lambda: {
            2: ("Singtam", 27.2340, 88.4980),
            3: ("Chungthang", 27.6040, 88.6450),
        }
    )

    @property
    def raw_dir(self) -> Path:
        return self.base_dir / "raw_data"

    @property
    def spatial_dir(self) -> Path:
        return self.base_dir / "Spatial"

    @property
    def climate_dir(self) -> Path:
        return self.base_dir / "Climate"

    @property
    def outputs_dir(self) -> Path:
        return self.base_dir / "Outputs"

    @property
    def validation_dir(self) -> Path:
        return self.base_dir / "validation"

    @property
    def sikkim_xlsx(self) -> Path:
        return self.raw_dir / "Sikkim_database.xlsx"

    def ensure_dirs(self) -> None:
        for d in (self.base_dir, self.raw_dir, self.spatial_dir, self.climate_dir, self.outputs_dir, self.validation_dir):
            d.mkdir(parents=True, exist_ok=True)
