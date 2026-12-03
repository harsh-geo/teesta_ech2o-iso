# EcH₂O-iso V3.0 Ecohydrological and Isotope Modeling Workflow in the Upper–Mid Teesta Basin (Sikkim)

**Model:** EcH₂O-iso V3.0 (`ech2o_iso`)  
**Study Domain:** Teesta River Basin upstream of Sevoke (`8,244.25 km²`, `142–8,315 m a.s.l.`)  
**Simulation Period:** 1 January 2019 – 30 December 2023 (`1,825` daily steps, `dt = 86,400 s`; 2-year spin-up `2019–2020`, 3-year evaluation `2021–2023`)  
**Grid & Projection:** `284 × 180` cells at `500 m × 500 m` resolution (`32,977` active cells), `EPSG:32645` (WGS 84 / UTM Zone 45N)

---

## 1. End-to-End Modeling Workflow

The Teesta Basin implementation connects automated data acquisition and physically based parameterization ([`teesta_prep/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep)) with the spatially distributed, dual-isotope-enabled ecohydrological simulator **EcH₂O-iso V3.0** ([`ech2o.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/ech2o.cpp)), followed by post-processing and validation against the Sikkim basin isotope field database (`491` in-basin observations from `Sikkim_database.xlsx`).

![Teesta EcH2O-iso Modeling Workflow](teesta_workflow_flowchart.png)

Every simulation day $t \in [1, 1825]$ executes the coupled solver sequence in [`SolveTimeStep.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/wrappers/SolveTimeStep.cpp):

1. **Canopy water & energy balance** (`SolveCanopyFluxes`): Interception capacity, throughfall $D$, leaf-level energy closure, Jarvis stomatal conductance $g_s$, root water uptake across soil layers L1–L3, and conservative canopy isotope mixing (`MixingV_canopy`).
2. **Surface energy balance, snow & vertical soil physics** (`SolveSurfaceFluxes`): Green-Ampt infiltration, cascading soil overflow, gravitational redistribution & bedrock leakage (`MixingV_down`), coupled surface energy closure (`Rn + LE + H + G + S + LM + R = 0`), soil evaporation with Craig-Gordon kinetic fractionation (`Frac_Esoil` / `MixingV_evapS`), and snowmelt generation (`SnowOutput` / `MixingV_snow`).
3. **Vegetation carbon assimilation & allocation** (`CalculateGrowForest`): Light- and water-use-efficiency GPP/NPP and foliage/stem/root turnover.
4. **Lateral subsurface & channel routing** (`LateralRouting`): Cell-by-cell top-to-bottom local drain direction (`ldd.map`) traversal coupling overland reinfiltration, three-layer kinematic subsurface lateral flow, capillary return flow, groundwater-to-channel seepage, kinematic-wave river discharge routing, and mixing of isotopes, age, and source fractions (`MixingV_latup`).
5. **Diagnostic updates & reporting** (`CalculateBudgets`, `Report2Ts`, `Report2Maps`): Saturated groundwater volume, perched/total water table depth, daily tracer age increment (`IncrementAge`), basin mass-balance checks, gauge time series, and monthly spatial PCRaster snapshots.

---

## 2. Inputs, Data Sources, and Preprocessing Pipeline

All spatial inputs reside in [`teesta_model/Spatial/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/Spatial) (PCRaster `.map` rasters and whitespace-delimited `.tab` tables), and all temporal forcings reside in [`teesta_model/Climate/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/Climate) as little-endian EcH₂O binary `.bin` files (`80,648 bytes` each). Each `.bin` file stores a 256-byte ASCII comment header, `int32 nTs = 1826`, `float32[1826]` daily timestamps, `int32 nZones = 10`, `uint32[10]` zone IDs, and `float32[1826 × 10]` row-major values matching [`utils.py`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/utils.py#L148-L195).

### 2.1 Topography, Hydrography, and Gauge Network (`01_download_dem_and_delineate.py`)

* **Primary Dataset:** 9 tiles of **Copernicus GLO-30 DEM** (`30 m` Cloud-Optimized GeoTIFFs, `N26–N28`, `E087–E089`) mosaicked and reprojected to `500 m` `EPSG:32645`.
* **Pit Filling & Cycle-Free D8 Flow Direction (`ldd.map`):** Priority-Flood depression filling coupled with lexicographic `(filled_elev, pop_rank)` tie-breaking guarantees every active cell drains monotonically to the Sevoke outlet without closed loops (`accuflux.map` verified all `32,977` cells accumulate at Sevoke).
* **Channel Network (`chanwidth.map`):** Defined where upstream contributing area $A \ge 25.0\text{ km}^2$:
  $$w_{\text{ch}} = \text{clip}\!\left(2.5 \, A_{\text{km}^2}^{0.4},\; 2.0,\; 250.0\right)\text{ m}$$
  yielding `0.00–92.13 m` channel widths, paired with uniform Manning's $n = 0.045$ (`chanmanningn.map`) and stream–aquifer transfer coefficient `chanparam = 0.02` (`chanparam.map`).
* **Nested Gauging Mask (`Tsmask.map`):**

| Mask ID | `.tab` Column | Station | Coordinates (WGS84) | Grid Cell `(row, col)` | Upstream Area (`km²`) |
| :---: | :---: | :--- | :---: | :---: | :---: |
| `1` | `point# 1` | **Sevoke** (Outlet) | `26.9029° N, 88.4733° E` | `(307, 127)` / outlet `(280, 99)`* | `8,244.25` |
| `2` | `point# 2` | **Singtam** | `27.2340° N, 88.4980° E` | `(207, 100)` | `4,882.75` |
| `3` | `point# 3` | **Chungthang** | `27.6040° N, 88.6450° E` | `(124, 132)` | `2,810.00` |

*\*Note: `(307, 127)` is the uncropped delineation coordinate during `01_download_dem_and_delineate.py` before cropping the bounding box to `284 × 180`; `OutletDisch.tab` logs the Sevoke outlet inside the cropped grid at `(row 280, col 99)`.*

* **Climate Elevation Bands (`ClimZones.map`, `elev_bands.csv`):** Ten elevation zones stratify meteorological and isotopic forcings across the `8,173 m` relief:

| Zone ID | Elevation Range (`m`) | Mean Elevation (`m`) | Active Cells | Area (`km²`) |
| :---: | :---: | :---: | :---: | :---: |
| `1` | `0 – 600` | `447.0` | `1,140` | `285.00` |
| `2` | `600 – 1,200` | `924.4` | `3,778` | `944.50` |
| `3` | `1,200 – 1,800` | `1,494.8` | `4,517` | `1,129.25` |
| `4` | `1,800 – 2,400` | `2,088.1` | `3,641` | `910.25` |
| `5` | `2,400 – 3,000` | `2,692.0` | `3,038` | `759.50` |
| `6` | `3,000 – 3,600` | `3,299.6` | `2,410` | `602.50` |
| `7` | `3,600 – 4,200` | `3,913.8` | `2,933` | `733.25` |
| `8` | `4,200 – 4,800` | `4,523.6` | `3,764` | `941.00` |
| `9` | `4,800 – 5,600` | `5,162.0` | `6,147` | `1,536.75` |
| `10` | `5,600 – 9,000` | `6,003.6` | `1,609` | `402.25` |

---

### 2.2 Soil Hydraulic, Thermal, and Snow Parameters (`02_download_soilgrids.py`)

* **Primary Datasets:** **ISRIC SoilGrids v2.0** (`sand`, `silt`, `clay`, bulk density `bdod`, soil organic carbon `soc` at six depth intervals: `0–5`, `5–15`, `15–30`, `30–60`, `60–100`, `100–200 cm`) and **SoilGrids 2017 `BDTICM`** depth-to-bedrock (`0.01 × cm`, clipped to `[1.0, 6.0] m`).
* **Vertical Discretization:** Fixed upper layers `L1 = 0.15 m` (averaged from `0–5` and `5–15 cm`), `L2 = 0.45 m` (`15–30` and `30–60 cm`), and variable deep layer `L3 = soildepth - 0.60 m` (`60–100` and `100–200 cm`).
* **Saxton & Rawls (2006) Pedotransfer Transformations:** From texture fractions and organic matter ($\text{OM} = 1.724\,\text{SOC}$), permanent wilting point ($\theta_{1500}$), field capacity ($\theta_{33}$), saturation porosity ($\phi_{\text{SR}}$), and air-entry suction ($\psi_{e,\text{kPa}}$) are computed and mapped to EcH₂O-iso parameters:
  $$\phi = \frac{1}{2}\left[\left(1 - \frac{\text{BD}}{2.65}\right) + \phi_{\text{SR}}\right], \qquad \lambda_{\text{BC}} = \text{clip}\!\left(\frac{\ln(1500) - \ln(33)}{\max(\ln\theta_{33} - \ln\theta_{1500},\; 0.05)},\; 2.2,\; 14.0\right)$$
  $$|\psi_{\text{ae}}| = 0.102\,\psi_{e,\text{kPa}}\text{ [m]}, \qquad K_{\text{sat}} = \text{clip}\!\left(\frac{1930\,(\phi - \theta_{33})^{3 - 1/\lambda_{\text{BC}}}}{3.6\times 10^{6}},\; 10^{-7},\; 5\times 10^{-4}\right)\text{ [m s}^{-1}\text{]}$$
  $$\theta_r = \text{clip}(0.5\,\theta_{1500},\; 0.01,\; 0.45\,\phi)$$

| Map File | Property | Units | Min | Median | Max |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `soildepth.map` | Total soil depth | `m` | `1.00` | `6.00` | `6.00` |
| `soildepth.L1/L2.map` | L1 / L2 layer thickness | `m` | `0.15 / 0.45` | `0.15 / 0.45` | `0.15 / 0.45` |
| `Ksat.map` (L1 / L2 / L3) | Saturated hydraulic conductivity | `m s⁻¹` | `3.63e-6 / 1.67e-6 / 1.18e-6` | `1.22e-5 / 9.15e-6 / 7.05e-6` | `2.70e-5 / 1.92e-5 / 1.76e-5` |
| `poros.map` (L1 / L2 / L3) | Effective porosity $\phi$ | `m³ m⁻³` | `0.499 / 0.461 / 0.437` | `0.589 / 0.513 / 0.484` | `0.638 / 0.586 / 0.536` |
| `theta_r.map` (L1) | Residual moisture $\theta_r$ | `m³ m⁻³` | `0.044` | `0.089` | `0.119` |
| `psi_ae.map` (L1) | Bubbling pressure $|\psi_{\text{ae}}|$ | `m` | `0.051` | `0.051` | `0.365` |
| `BClambda.map` (L1) | Campbell/Brooks-Corey $b$ | `—` | `4.69` | `6.01` | `8.13` |
| `leakance.map`, `KvKh.map` | Bedrock leakance, $K_v/K_h$ anisotropy | `—` | `0.05, 0.40` | `0.05, 0.40` | `0.05, 0.40` |
| `SnowRainTemp.map` | Rain–snow threshold $T_{\text{sr}}$ | `°C` | `1.50` | `1.50` | `1.50` |
| `snowmeltCoeff.map` | Degree-day snowmelt factor $M$ | `m °C⁻¹ s⁻¹` | `4.10e-8` | `4.10e-8` | `4.10e-8` |
| `Init_SWE.map`, `Init_soiltemp.map` | Initial SWE / soil temp | `m` / `°C` | `0.0 / -5.0` | `0.0 / 1.90` | `0.15 / 21.08` |

---

### 2.3 Land Cover and Vegetation Functional Types (`03_download_landcover_and_veg.py`)

* **Primary Dataset:** **ESA WorldCover 2021 v200** (`10 m` tiles `N24E087`, `N27E087`), streamed over a `100 m` subgrid (`5 × 5` blocks per `500 m` pixel) and combined with elevation (`2,200 m` broadleaf–conifer transition) to classify `patches.map` into 6 cover patches mapped to 3 active plant functional types (`SpeciesParams.tab`, `41` parameters per species) plus residual bare soil:

| Patch ID | Patch Description | Active Cells | Sp. 1 Conifer (`vegtype=0`) | Sp. 2 Broadleaf (`vegtype=2`) | Sp. 3 Alpine Grass (`vegtype=1`) | Bare Fraction |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `1` | Broadleaf forest (`< 2,200 m`) | `11,919` | `0.15` | `0.70` | `0.10` | `0.05` |
| `2` | Subalpine conifer (`≥ 2,200 m`) | `7,865` | `0.65` | `0.15` | `0.12` | `0.08` |
| `3` | Shrub / alpine meadow | `6,119` | `0.05` | `0.05` | `0.75` | `0.15` |
| `4` | Cropland | `4` | `0.05` | `0.15` | `0.65` | `0.15` |
| `5` | Bare / built-up / water | `3,206` | `0.00` | `0.00` | `0.10` | `0.90` |
| `6` | Snow & glacier ice | `3,864` | `0.00` | `0.00` | `0.02` | `0.98` |

* **Key Species Parameters (`SpeciesParams.tab`):** `NPP/GPPRatio` (`0.47, 0.48, 0.50`), $g_{s,\max}$ (`0.008, 0.010, 0.012 m s⁻¹`), quantum efficiency $\alpha_q$ (`1.8e-6, 2.0e-6, 2.0e-6 gC J⁻¹`), $T_{\text{opt}}$ (`15, 20, 16 °C`), $K_{\text{Beers}}$ (`0.55, 0.55, 0.50`), `WUE` (`800, 750, 650 gC m⁻¹`), root extinction $k_{\text{root}}$ (`4.5, 3.5, 7.0 m⁻¹`), and `MaxCanStorageParam` (`6e-4, 7e-4, 3e-4 m`).

---

### 2.4 Daily Meteorological Forcing (`04_download_era5land.py`)

* **Primary Dataset:** Hourly **ERA5-Land** (`2019-01-01 00:00 UTC` to `2024-01-01 00:00 UTC`) across `t2m`, `d2m`, `u10`, `v10`, `tp`, `ssrd`, `strd`.
* **Derived Daily Band Transformations & Ranges Across the 10 Elevation Zones:**
  * Air temperature lapse adjustment from ERA5 effective grid elevation: $\gamma_T = -0.0065\text{ °C m}^{-1}$ (`Tavg`: `-24.42` to `29.10 °C`; `Tmax`: `-22.02` to `33.34 °C`; `Tmin`: `-27.03` to `25.33 °C`).
  * Magnus-formula relative humidity clipped to `[0.05, 1.0]`:
    $$\text{RH} = \text{clip}\!\left(\frac{\exp\!\left(\frac{17.625\,T_d}{243.04 + T_d}\right)}{\exp\!\left(\frac{17.625\,T_a}{243.04 + T_a}\right)},\; 0.05,\; 1.0\right), \quad \text{observed: } 0.1638\text{–}0.9942$$
  * Wind speed floored at `0.1 m s⁻¹`: $u = \max\!\left(\sqrt{u_{10}^2 + v_{10}^2},\; 0.1\right)$ (`0.2967–2.424 m s⁻¹`).
  * Daily de-accumulated fluxes read at `D+1 00:00 UTC` and divided by `86,400 s`: `Precip` (`0–2.848e-6 m s⁻¹`), `Sdown` (`18.36–372.6 W m⁻²`), `Ldown` (`117.1–424.6 W m⁻²`).

---

### 2.5 Precipitation Isotopes, Initial Signatures & Field Validation (`05_prepare_isotopes_and_configs.py`)

* **Primary Datasets:** Field isotope observations in `Sikkim_database.xlsx` (`495` total samples; `491` within the Sevoke mask: `277 Stream`, `146 River`, `23 Snow`, `15 Groundwater`, `14 Lake`, `9 Rainfall`, `4 Glacier`, `3 Hot Spring`) combined with **Zenodo `18309766`** (`Monthly_194709_202403.nc`) monthly precipitation isotope climatology/anomalies.
* **Precipitation Isotope Downscaling:**
  * Local Meteoric Water Line (LMWL, `Rainfall + Snow`, $n = 32$): $\delta^2\text{H} = 8.222\,\delta^{18}\text{O} + 20.708\text{ ‰}$.
  * Observed meteoric altitude lapse: $-2.166\text{ ‰ km}^{-1}$ for $\delta^{18}\text{O}$ and $-17.712\text{ ‰ km}^{-1}$ for $\delta^2\text{H}$.
  * Zenodo monthly seasonal anomalies are precipitation-weighted with `Precip.bin` and anchored to the Sikkim Groundwater altitude baseline ($\delta^{18}\text{O}_{\text{gw}}(z) = -0.001144\,z - 6.520\text{ ‰}$), yielding `d18O_precip.bin` (`-26.21` to `+4.153 ‰`) and `d2H_precip.bin` (`-194.8` to `+54.86 ‰`).
* **Initial Compartment Tracer Fields:**
  * `snowpack`: Snow/Glacier regression ($n = 27$, $-7.188\text{ ‰ km}^{-1}\;\delta^{18}\text{O}$, clamped `[-26, -4] ‰`).
  * `surface`: Stream/River/Lake regression ($n = 441$, $-1.514\text{ ‰ km}^{-1}\;\delta^{18}\text{O}$, clamped `[-22, -3] ‰`).
  * `soilL3`: Groundwater regression ($n = 15$, $-1.144\text{ ‰ km}^{-1}\;\delta^{18}\text{O}$, clamped `[-22, -3] ‰`).
  * `soilL1 = 0.7 * surface + 0.3 * soilL3`, `soilL2 = 0.3 * surface + 0.7 * soilL3`.
  * Initial water ages (`Age_*.map`): `0, 0, 30, 180, 730 days` for `snowpack`, `surface`, `soilL1`, `soilL2`, and `soilL3`, respectively; initial `fMelt`, `fGWlat`, and `fGWseep` set to `0` (`1` only in initial `snowpack` for `fMelt`).

---

## 3. Governing Equations in EcH₂O-iso V3.0

Configuration switches active in [`config.ini`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/config.ini) and [`configTrck.ini`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/configTrck.ini): `Tracking = 1`, `Reinfiltration = 1`, `Channel = 1`, `Channel_Infiltration = 0`, `Lateral_Exit = 1`, `Vegetation_dynamics = 1`, `Aerodyn_resist_opt = 0` (Penman-Monteith log wind profile), `Soil_resistance_opt = 3` (Sakaguchi & Zeng, 2009), `Hydraulic_Conductivity_profile = 2`, `Porosity_profile = 2`, `Pedotransfer_Parameters_profile = 1`, `Uptake_Profile_opt = 0`, `Mixing_mode = 1`, `water_frac = 1`, `water_two-pore_domain = 0`, `Fractionation_surface_relhum = 1`, and `Fractionation_turbulent_factor = 1`.

### 3.1 Atmospheric Thermodynamics ([`ConstAndFuncs.h`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/includes/ConstAndFuncs.h), [`ConstAndFuncs.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Functions/ConstAndFuncs.cpp))

$$\lambda_v(T_a) = 2.501\times 10^6 - 2361\,T_a\;\text{[J kg}^{-1}\text{]}, \qquad \rho_a(T_a) = \frac{101325}{R_a\,(T_a + 273.2)}\;\text{[kg m}^{-3}\text{]}$$
$$e_s(T) = 611\,\exp\!\left(\frac{17.3\,T}{T + 237.3}\right)\;\text{[Pa]}, \qquad \gamma(z, T_a) = \frac{c_{p,a}\,P_0\,(1 - 0.0065\,z/293)^{5.26}}{0.622\,\lambda_v(T_a)}\;\text{[Pa K}^{-1}\text{]}$$
where $R_a = 287.05\text{ J kg}^{-1}\text{K}^{-1}$, $c_{p,a} = 1005\text{ J kg}^{-1}\text{K}^{-1}$, $P_0 = 101325\text{ Pa}$, $\rho_w = 1000\text{ kg m}^{-3}$, $\lambda_f = 334000\text{ J kg}^{-1}$, and $\sigma = 5.67040040\times 10^{-8}\text{ W m}^{-2}\text{K}^{-4}$.

### 3.2 Canopy Interception, Stomatal Conductance, Roots & Growth

* **Rutter-Style Interception ([`CanopyInterception.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/CanopyInterception.cpp)):** Given canopy capacity $S_{\max} = \text{MaxCanStorageParam}\cdot\text{LAI}$, throughfall rate $D$ and net interception change $\Delta C$ are:
  $$D = \frac{\max(0,\; C + P_p\,\Delta t - S_{\max})}{\Delta t}, \qquad \Delta C = (P_p - D)\,\Delta t$$
* **Jarvis Canopy Conductance ([`CalculateCanopyConduct.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/CalculateCanopyConduct.cpp)):**
  $$g_s = \max\!\left(10^{-14},\; g_{s,\max}\cdot\text{LAI}\cdot f_{\text{light}}\cdot f_{\text{temp}}\cdot f_{\text{vpd}}\cdot f_{\psi}\right)$$
  with:
  $$f_{\text{light}} = \frac{R_s}{c_L + R_s}, \qquad f_{\text{temp}} = \left[\left(\frac{T_a - T_{\min}}{T_{\text{opt}} - T_{\min}}\right)\left(\frac{T_{\max} - T_a}{T_{\max} - T_{\text{opt}}}\right)\right]^{\frac{T_{\max} - T_{\text{opt}}}{T_{\text{opt}} - T_{\min}}}$$
  $$f_{\text{vpd}} = \exp(-c_{\text{vpd}}\,\text{VPD}), \qquad f_{\psi} = \text{clip}\!\left(\frac{\psi_{\text{low}} - \psi_l}{\psi_{\text{low}} - \psi_{\text{high}}},\; 0,\; 1\right)$$
* **Exponential Root Profile ([`CalcRootDistrib.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/CalcRootDistrib.cpp)):**
  $$f_1 = \frac{1 - e^{-k_{\text{root}} d_1}}{1 - e^{-k_{\text{root}} d}}, \qquad f_2 = \frac{e^{-k_{\text{root}} d_1} - e^{-k_{\text{root}} (d_1+d_2)}}{1 - e^{-k_{\text{root}} d}}, \qquad f_3 = 1 - f_1 - f_2$$
* **Aerodynamic & Canopy Energy Closure ([`CalcAerodynResist.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/CalcAerodynResist.cpp), [`NetRadCanopy.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/NetRadCanopy.cpp), [`LatHeatCanopy.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/LatHeatCanopy.cpp), [`SolveCanopyEnergyBalance.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/SolveCanopyEnergyBalance.cpp)):**  
  With `Aerodyn_resist_opt = 0`, logarithmic wind resistance above displacement height $z_d$ and roughness length $z_0$ is $r_{\text{log}} = [\ln((z_a - z_d)/z_0)]^2 / (\kappa^2 \max(u, 0.01))$ ($\kappa = 0.4$), summed with the Campbell–Norman within-canopy exponential resistance $r_{\text{exp}}$ for vegetated cells ($r_a = r_{\text{log},u} + r_{\text{exp}} + r_{\text{log},o}$). Canopy temperature $T_c$ solves $R_{n,c} + \text{LE}_c + H_c = 0$:
  $$R_{n,c} = R_s(1 - \alpha_c)\left(1 - e^{-K_{\text{Beers}}\,\text{LAI}}\right) + \varepsilon_c R_{l,\downarrow} - \varepsilon_c \sigma (T_c + 273.2)^4$$
  $$\text{LE}_c = \frac{\rho_a c_{p,a}}{r_a\,\gamma}\left(e_a - e_s(T_c)\,\text{RH}_{\text{leaf}}\right), \qquad H_c = \frac{\rho_a c_{p,a}}{r_a}(T_a - T_c)$$
  coupled to soil moisture availability $S_{\text{old}}$ across $(f_1, f_2, f_3)$ and maximum root uptake $\text{RWU}_{\max}$ in [`NoSperryEnergyWaterBalance.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/NoSperryEnergyWaterBalance.cpp).
* **Primary Production ([`GrowForest.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/GrowForest.cpp)):** Using $\text{PAR} = 0.47\,R_s\,\Delta t$:
  $$\text{GPP} = \frac{\sqrt{\alpha_q\,\text{PAR}\cdot\text{WUE}\cdot E_T}}{\Delta t}\,f_a\,f_t, \qquad \text{NPP} = \text{GPP}\cdot r_{\text{NPP/GPP}}$$

### 3.3 Surface Energy Balance, Soil Evaporation Resistance & Snowmelt

For each land cover species fraction $p_s$, [`SolveSurfaceEnergyBalance.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/SolveSurfaceEnergyBalance.cpp) solves the surface temperature $T_s$ by Newton–Raphson iteration ($|\Delta T_s| \le 10^{-5}\text{ °C}$):

$$R_{n,s} + \text{LE}_s + H_s + G_s + S_{\text{snow}} + L_M + R_{\text{rain}} = 0$$

* **Surface Net Radiation ([`NetRad.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/NetRad.cpp)):**
  $$R_{n,s} = R_s(1 - \alpha_s)e^{-K_{\text{Beers}}\,\text{LAI}} + \varepsilon_s(1 - \varepsilon_c)R_{l,\downarrow} + \varepsilon_s\varepsilon_c\sigma(T_c+273.2)^4 - \varepsilon_s\sigma(T_s+273.2)^4$$
  where $\alpha_s = \text{max\_snow\_albedo} = 0.8$ whenever SWE $> 0$.
* **Latent, Sensible, Ground & Snow Heat Fluxes ([`LatHeat.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/LatHeat.cpp), [`SensHeat.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/SensHeat.cpp), [`GrndHeat.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/GrndHeat.cpp), [`snowheat.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/snowheat.cpp), [`MeltHeat.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/MeltHeat.cpp), [`RainHeat.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/RainHeat.cpp)):**
  $$\text{LE}_s = \frac{\rho_a c_{p,a}}{\gamma}\left(\frac{1}{r_a + r_s} + r_c\right)\beta\,(e_a - e_s(T_s)), \qquad H_s = \frac{\rho_a c_{p,a}}{r_a}(T_a - T_s)$$
  $$G_s = C\,d_{\text{th}}\frac{T_{s,\text{old}} - T_s}{\Delta t} + C\,d_{\text{th}}\frac{2\pi(T_d - T_s)}{P_e}, \qquad S_{\text{snow}} = -c_{\text{ice}}\rho_w h_{\text{SWE}}\frac{T_s - T_{s,\text{old}}}{\Delta t}, \qquad R_{\text{rain}} = \rho_w c_{p,w} R\,T_a$$
  When SWE exceeds $5\text{ mm}$ ($h > 0.005\text{ m}$), the snowpack insulates the soil ($G_s = 0$, $\text{LE}_s = 0$, $\beta = 1$). Otherwise, wetness factor $\beta = 1$ for $\theta_1 \ge \theta_{\text{fc}}$ and $\beta = 0.25[1 - \cos(\pi\theta_1/\theta_{\text{fc}})]^2$ for $\theta_1 < \theta_{\text{fc}}$.
* **Sakaguchi & Zeng (2009) Soil Resistance (`Soil_resistance_opt = 3`, [`CalcSoilResist.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/CalcSoilResist.cpp)):**
  $$L_{\text{dry}} = d_1\,\frac{\exp\!\left[\left(1 - \theta_1/\phi_1\right)^5\right] - 1}{e - 1}, \qquad D_v = D_0\,\phi_1^2\left(1 - \frac{\theta_{r,1}}{\phi_1}\right)^{2 + 3\lambda_{\text{BC},1}}, \qquad r_s = \frac{L_{\text{dry}}}{D_v}$$
  with molecular diffusivity $D_0 = 2.2\times 10^{-5}\text{ m}^2\text{ s}^{-1}$.
* **Snowmelt ([`MeltHeat.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/MeltHeat.cpp), [`SnowOutputPhase.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/SnowOutputPhase.cpp)):** For $T_s \ge 0$, $L_M = -\min(\rho_w\lambda_f\,\text{SWE}/\Delta t,\; \rho_w\lambda_f M T_s)$ and daily melt depth $\Delta h_{\text{melt}} = \min(\text{SWE},\; -L_M \Delta t / (\lambda_f \rho_w))$.

### 3.4 Infiltration, Vertical Redistribution & Soil Evaporation

* **Green–Ampt Infiltration ([`Infilt_GreenAmpt.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/Infilt_GreenAmpt.cpp)):** Potential infiltration capacity $f$ and ponding time $t_p$ when input rate $i > K_{\text{sat},1}$:
  $$f = K_{\text{sat},1}\left(\frac{|\psi_{\text{ae},1}|\,\Delta\theta}{F} + 1\right), \qquad t_p = \frac{K_{\text{sat},1}\,|\psi_{\text{ae},1}|\,\Delta\theta}{i\,(i - K_{\text{sat},1})}$$
  Excess beyond layer porosity cascades sequentially from L1 $\to$ L2 $\to$ L3, with saturation excess above L3 returning as surface ponding (`exc3`).
* **Gravitational Drainage & Bedrock Leakance ([`SoilWaterRedistribution.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/SoilWaterRedistribution.cpp)):** When $V_i / d_i > \theta_{\text{fc},i}$, implicit drainage updates storage using $a_i = \Delta t\,K_{\text{sat},i}/(\phi_i - \theta_{r,i})$:
  $$V_{i,\text{new}} = \max\!\left(\frac{V_i + a_i\,\theta_{r,i}}{1 + a_i/d_i},\; \theta_{\text{fc},i}\,d_i\right)$$
  and in deep layer L3, bottom boundary leakage uses $a_3 = \Delta t\,K_{\text{sat},3}\,f_{\text{leak}}/(\phi_3 - \theta_{r,3})$, routing deep storage out of the control volume (`Leakage`).
* **Bare/Understory Soil Evaporation ([`SoilEvapotranspiration.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/SoilEvapotranspiration.cpp)):** Potential soil ET rate $E_{\text{soil}} = \min(1/r_s,\; -\text{LE}_s / (\rho_w\lambda))$ capped by available moisture $(\theta_1 - \theta_{r,1})d_1/\Delta t$.

### 3.5 Subsurface Lateral Flow, Seepage & Channel Routing

Traversing active cells downstream along `ldd.map` ([`LateralRouting.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/LateralRouting.cpp), [`KinematicWave.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/KinematicWave.cpp)):

* **Groundwater-to-Channel Seepage** (from layers $l \in \{1, 2, 3\}$ when `chanwidth > 0`):
  $$q_{c,l} = K_{\text{sat},l}\,\text{gw}_l\left(1 - e^{-\text{chanparam}_l\,\text{gw}_l}\right)$$
* **Kinematic Subsurface Head Routing** (`L3 → L2 → L1`):
  $$h_{j+1}^{i+1} = \frac{\frac{\Delta t}{\Delta x}\,q_{j+1}^i + h_j^{i+1} + R - \text{ret} - \text{def}}{1 + \alpha_l\,\frac{\Delta t}{\Delta x}}, \qquad \alpha_l = K_{\text{sat},l}\sin(\arctan(\text{slope}))$$
  where excess gravitational water above porosity returns upward (`L3 → L2 → L1 → surface` exfiltration).
* **Kinematic-Wave Streamflow Routing:** Open-channel discharge $Q$ solves:
  $$\frac{\Delta t}{\Delta x}\,Q_{k+1} + a\,Q_{k+1}^{0.6} = \frac{\Delta t}{\Delta x}\,Q_{i,j+1} + \Delta t\,q_{\text{all}}, \qquad a = \left(\frac{w_{\text{ch}}^{0.67}\,n}{\sqrt{\text{slope}}}\right)^{0.6}$$
  by Newton–Raphson iteration at every channel cell.

### 3.6 Isotope Mixing, Craig–Gordon Fractionation & Age Tracking

* **Box-Model Tracer Mixing ([`Tracking.h`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/includes/Tracking.h)):** Pure inflow mixing (`InputMix`) and explicit–implicit inflow/outflow mixing (`InOutMix`, `Mixing_mode = 1`):
  $$C_{\text{new}} = \frac{C_{\text{old}}\left(h_{\text{sum}} - \tfrac{1}{2}q_{\text{in}}\right) + C_{\text{in}}\,q_{\text{in}}}{h_{\text{sum}} + \tfrac{1}{2}q_{\text{in}}}, \qquad h_{\text{sum}} = \frac{1}{2}\left[h_{\text{old}} + q_{\text{in}} + \max(0,\; h_{\text{old}} - q_{\text{out}})\right]$$
* **Craig–Gordon Evaporative Fractionation in Layer L1 ([`Fractionation_Esoil.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Tracking/Fractionation_Esoil.cpp), [`MixingV_evapS.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Tracking/MixingV_evapS.cpp)):** Executed whenever soil evaporation shrinks L1 volume ($V_{\text{new}} / V_{\text{old}} < 0.999$):
  1. Surface-normalized air RH and pore RH (`Fractionation_surface_relhum = 1`): $h_a' = h_a\,\frac{e_s(T_a)}{e_s(T_s)}$, $h_s = \beta + (1 - \beta)\,h_a'$.
  2. Equilibrium fractionation $\alpha^+$ (Horita & Wesolowski, 1994), $\varepsilon^+ = (1 - 1/\alpha^+)\times 10^3$, and atmospheric vapor $\delta_a = (\delta_{\text{precip}} - \varepsilon^+)/\alpha^+$ (`Signature_air_moisture = 0`).
  3. Mathieu & Bariac (1996) turbulence exponent $n = 1 - 0.5\,\frac{\theta_1 - \theta_{r,1}}{\phi_1 - \theta_{r,1}}$ (`Fractionation_turbulent_factor = 1`).
  4. Merlivat (1978) kinetic enrichment factor $\varepsilon_k = (h_s - h_a')(1 - D_i/D)\times 10^3\,n$ using diffusivity ratios $D_i/D = 0.9757$ (`δ²H`) and $0.9727$ (`δ¹⁸O`).
  5. Total enrichment $\varepsilon = h_s\varepsilon^+ + \varepsilon_k$, limiting isotopic composition $\delta_s$, and enrichment slope $m$ (Good et al., 2014):
     $$\delta_s = \frac{h_a'\,\delta_a + \varepsilon}{h_a' - \varepsilon/1000}, \qquad m = \frac{h_a' - \varepsilon/1000}{h_s - h_a' + \varepsilon_k/1000}$$
  6. Remaining L1 porewater and evaporated vapor composition for residual fraction $f = V_{\text{new}}/V_{\text{old}}$:
     $$\delta_{\text{new}} = \delta_s - (\delta_s - \delta_{\text{old}})\,f^m, \qquad \delta_{\text{evap}} = \max\!\left(-1000,\; \frac{h_s\,\alpha^+\,\delta_{\text{new}} - h_a'\,\delta_a - \varepsilon}{h_s - h_a' + \varepsilon_k/1000}\right)$$
* **Water Age & Source Fractions ([`IncrementAge.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Tracking/IncrementAge.cpp)):** Every timestep adds $\Delta t / 86400\text{ d}$ to active water stores inside `AgeDomain.map`; `fMelt`, `fGWlat`, and `fGWseep` mix conservatively as `[0, 1]` mass-weighted tracers.

---

## 4. Outputs Generated and File Structure

Running [`./ech2o_iso config.ini`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/config.ini) (8 OpenMP threads, wall time `02:45:18`) produced **`472` files** in [`teesta_model/Outputs/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/Outputs), post-processed by [`plot_isotope_maps.py`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/plot_isotope_maps.py) into `14` GeoTIFFs and `4` figures in [`teesta_model/maps/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/maps):

| Output Category | File Names | Frequency / Coverage | Format & Units |
| :--- | :--- | :--- | :--- |
| **Basin Mass & Tracer Summaries** (`8`) | `BasinSummary.txt`, `BasinVegSummary.txt`, `Basind18OSummary.txt`, `Basind2HSummary.txt`, `BasinAgeSummary.txt`, `BasinfMeltSummary.txt`, `BasinfGWlatSummary.txt`, `BasinfGWseepSummary.txt` | Daily (`1,825` rows) | Tab-separated text; water volumes (`m³`), biomass/GPP/NPP (`gC`), `SnowFrac` (`0–1`), `MBErr` (`%`), tracers (`‰`, `days`, `0–1`) |
| **Gauge Time Series** (`46`) | `Streamflow.tab`, `OutletDisch.tab`, `Precip.tab`, `AvgTemp.tab`, `SWE.tab`, `Snowmelt.tab`, `Evap*.tab`, `SoilMoisture*.tab`, `WaterTableDepth.tab`, `lai_0..2.tab`, `d18O_*.tab`, `d2H_*.tab`, `Age_*.tab`, `fMelt_*.tab`, `fGWlat_*.tab`, `fGWseep_*.tab`, `IsoFractionation_TurbulentFactor.tab` | Daily (`1,825` rows) at `point# 3` (Chungthang), `point# 2` (Singtam), `point# 1` (Sevoke) | Xhydro `.tab` ASCII; `Q` (`m³ s⁻¹`), `SWE`/`Soil` (`m`/`m³ m⁻³`), `d18O`/`d2H` (`‰`), `Age` (`d`), `f*` (`0–1`) |
| **Spatial Snapshots** (`418`) | `Q0000000.*`, `SWE00000.*`, `Evap0000.*`, `Melt0000.*`, `SWCav000.*`, `d18Ochn0.*`, `d18Ogw00.*`, `d18Osnw0.*`, `d2Hchn00.*`, `d2Hgw000.*`, `d2Hsnw00.*` | Day `.001` plus every 30 d post-spin-up (`.730` to `.1.810`; `38` timestamps × `11` vars) | PCRaster CSF v2 binary grids (`284 × 180`, `EPSG:32645`); `Q` (`m³ s⁻¹`), `d18O`/`d2H` (`‰ VSMOW`) |
| **GIS Rasters & Figures** (`18`) | `geotiff/del18O_*.tif`, `geotiff/del2H_*.tif` (`annual` + 4 seasons), `del18O_compartments_annual.png`, `del2H_compartments_annual.png`, `del18O_channel_seasonal.png`, `del2H_channel_seasonal.png` | `2021–2023` post-spin-up means (`.730`–`.1.810`) | GeoTIFF (`Float32`, `EPSG:32645`, `NoData = NaN`) & 300 dpi PNG |

---

## 5. Baseline Simulation Results and Validation Diagnostics

### 5.1 5-Year Basin Water & Carbon Balance (Day `1,825`, `8,244.25 km²`)

| Water / Carbon Term | Basin Volume (`m³`) | Depth Equivalent (`mm`) | Share of Precipitation | Physical Interpretation |
| :--- | :---: | :---: | :---: | :--- |
| **Precipitation (`Precip`)** | `1.73770e+11` | `21,077.7` | `100.0 %` | Mean `~4,215 mm yr⁻¹` across ERA5-Land elevation zones |
| **Throughfall (`TFall`)** | `1.62053e+11` | `19,656.5` | `93.3 %` | Canopy interception loss `EvapI = 1,421.2 mm` |
| **Infiltration (`Infilt`)** | `1.10564e+11` | `13,411.0` | `63.6 %` | Remaining precip forms snow (`SnowFrac = 43.99%`) & overland runoff |
| **Snow Storage (`Snpack`) / Melt (`Snmelt`)** | `9.10336e+09` / `2.32002e+10` | `1,104.2` / `2,814.1` | `5.2 %` / `13.4 %` | Residual high-elevation perennial SWE accumulation (`> 4,800 m`) |
| **Total ET (`EvapI + EvapS + EvapT`)** | `1.94115e+10` | `2,354.6` | `11.2 %` | `EvapI = 1,421.2`, `EvapS = 346.3`, `EvapT = 587.1 mm` |
| **Surface Runoff to Channel (`SrftoCh`)** | `4.30341e+10` | `5,219.9` | `24.8 %` | Dominates stream discharge (`SrfOut = 5,220.4 mm`) |
| **GW Seepage to Channel (`GW1/2/3toCh`)** | `4.349e+06` | `0.528` | `0.0025 %` | `GW1 = 0.0007`, `GW2 = 0.0027`, `GW3 = 0.5241 mm` |
| **Bottom Bedrock Leakage (`Leakage`)** | `9.75180e+10` | `11,828.6` | `56.1 %` | Major sink from uncalibrated `leakance = 0.05` & `Ksat.L3` |
| **Soil Storage (`SoilL1+L2+L3`)** | `1.78230e+10` | `2,161.9` | `10.3 %` | Incl. `129.2 mm` saturated `GrndW`; mass balance error `-1.165e-9 %` |
| **Cumulative Carbon (`GPP` / `NPP`)** | `—` | `1,962.17 / 942.75 gC m⁻²` | `—` | Final root / stem / leaf biomass: `281.49 / 5,421.61 / 195.57 gC m⁻²` |

### 5.2 Nested Gauge Hydrological and Tracer Summary (`Days 1–1,825`)

| Gauge (`point#`) | Mean $Q$ (`m³ s⁻¹`) | Median $Q$ (`m³ s⁻¹`) | Max $Q$ (`m³ s⁻¹`) | Day 1825 $Q$ | Mean / Day 1825 $\delta^{18}\text{O}_{\text{ch}}$ (`‰`) | Mean / Day 1825 $\delta^2\text{H}_{\text{ch}}$ (`‰`) | Day 1825 `Age` (`d`) | Day 1825 `fMelt` / `fGWlat` / `fGWseep` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Chungthang** (`3`) | `6.06` | `0.0046` | `375.02` | `0.00068` | `-11.60 / -12.51` | `-75.56 / -83.29` | `272.4` | `22.8% / 8.8% / 99.9%` |
| **Singtam** (`2`) | `85.40` | `0.290` | `2,714.27` | `0.00280` | `-9.27 / -10.23` | `-56.31 / -65.69` | `351.5` | `14.1% / 8.1% / 99.9%` |
| **Sevoke** (`1`) | `272.95` | `0.881` | `8,794.24` | `0.00551` | `-8.51 / -9.00` | `-50.04 / -56.31` | `414.1` | `10.5% / 6.9% / 99.9%` |

Downstream along the elevation gradient (`Chungthang → Singtam → Sevoke`), channel water progressively enriches from `-12.51 ‰` to `-9.00 ‰` in $\delta^{18}\text{O}$ and ages from `272.4 d` to `414.1 d`, while snowmelt fraction (`fMelt`) declines from `22.8 %` to `10.5 %` (day 1825 post-monsoon/winter baseflow).

### 5.3 Spatial Isotope Validation Against Sikkim Field Observations (`2021–2023`)

Evaluating post-spin-up GeoTIFF grids directly at the `in_basin` observation pixels from [`validation/sikkim_all_observations.csv`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/validation/sikkim_all_observations.csv):

| Compartment (Comparison Basis) | Tracer | Samples ($n$) | Obs Mean (`‰`) | Sim Mean (`‰`) | Bias (Sim−Obs, `‰`) | RMSE (`‰`) | Pearson $r$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Stream + River** (seasonal grids) | $\delta^{18}\text{O}$ | `423` | `-9.64` | `-10.29` | `-0.65` | `2.25` | `0.70` |
| **Stream + River** (seasonal grids) | $\delta^2\text{H}$ | `423` | `-63.47` | `-67.25` | `-3.77` | `17.58` | `0.69` |
| **Groundwater + Hot Spring** (annual grid) | $\delta^{18}\text{O}$ | `18` | `-9.27` | `-7.31` | `+1.96` | `3.02` | `0.65` |
| **Groundwater + Hot Spring** (annual grid) | $\delta^2\text{H}$ | `18` | `-60.18` | `-42.25` | `+17.93` | `25.37` | `0.65` |
| **Snow + Glacier** (annual SWE-masked grid) | $\delta^{18}\text{O}$ | `27` | `-11.64` | `-7.15` | `+4.49` | `8.30` | `0.53` |
| **Snow + Glacier** (annual SWE-masked grid) | $\delta^2\text{H}$ | `27` | `-73.55` | `-38.10` | `+35.45` | `67.03` | `0.56` |

![Teesta Annual Mean δ18O Across Compartments](../maps/del18O_compartments_annual.png)

![Teesta Seasonal Channel δ2H vs Field Observations](../maps/del2H_channel_seasonal.png)

### 5.4 Diagnostic Findings and Calibration Priorities

Even completely **uncalibrated**, the baseline run closes the catchment water balance (`MBErr = -1.165e-9 %`) and captures the basin-wide meteoric-to-channel isotope gradients ($r = 0.70$ for stream $\delta^{18}\text{O}$ across `423` samples, mean bias `-0.65 ‰`). However, three clear physical biases emerge for targeted calibration:

1. **Priority 1 — Bedrock Leakage & Dry-Season Baseflow Partitioning:** Because `leakance = 0.05` acts across deep, coarse-textured L3 profiles (`median soildepth = 6.0 m`), `56.1 %` (`11,828.6 mm`) of incoming precipitation leaves through the bottom boundary while cumulative groundwater seepage to channels is only `0.528 mm`. Consequently, hydrographs are overly flashy (`median Q = 0.881 m³ s⁻¹` at Sevoke despite `mean Q = 272.95 m³ s⁻¹`), and shallow recharge turnover biases groundwater isotopes enriched (`+1.96 ‰` $\delta^{18}\text{O}$). Calibrating `leakance` down to `~0.001–0.01`, constraining `chanparam` (`0.02–0.2`), and tuning `Ksat.L3` and `soildepth` will restore realistic subsurface baseflow (`fGWseep`) and dry-season stream discharge.
2. **Priority 2 — High-Elevation Snow Accumulation & Isotope Enrichment:** `SnowFrac = 43.99 %` (`SWE = 1,104.2 mm` at day `1,825`) indicates persistent year-round accumulation above `4,800 m` under cold ERA5-Land temperatures and uniform `SnowRainTemp = 1.5 °C` / `snowmeltCoeff = 4.1e-8 m °C⁻¹ s⁻¹`, while `Snow + Glacier` displays `+4.49 ‰` $\delta^{18}\text{O}$ bias because precipitation isotopes in Zones 8–10 inherit the shallow groundwater regression rather than high-elevation winter snowfall depletion. Introducing elevation-dependent snowmelt parameters, adjusting `SnowRainTemp` and cold-band lapse rates, and incorporating glacier/high-alpine meteoric depletion in `d18O_precip.bin` will directly resolve snowpack volume and signature bias.
3. **Priority 3 — Coupled Hydro-Isotope Multi-Objective Calibration:** Calibrate against observed Sevoke/Singtam/Chungthang daily discharge (NSE / KGE / log-NSE) jointly with the `491` in-basin Sikkim isotope samples (channel seasonal KGE & seasonal bias).
