# How EcH₂O-iso V3.0 Works in the Teesta Basin: A Complete Guide from Inputs to Outputs

**Model:** EcH₂O-iso V3.0 (`ech2o_iso`)  
**Study Catchment:** Upper–Mid Teesta River Basin above Sevoke (`8,244.25 km²`, elevation `142–8,315 m` above sea level)  
**Spatial Grid:** `284 rows × 180 columns` at `500 m × 500 m` pixel resolution (`32,977` active watershed cells; projection `EPSG:32645`, WGS 84 / UTM Zone 45N)  
**Simulation Period:** `1 January 2019 – 30 December 2023` (`1,825` daily steps of `dt = 86,400 s`: `2019–2020` warm-up + `2021–2023` evaluation)

---

## 1. The Big Picture: How to Understand This Model Without Getting Lost

If you are new to distributed ecohydrological and isotope modeling, think of **EcH₂O-iso** like this:

Imagine cutting the entire `8,244.25 km²` Teesta Basin into **`32,977` neighboring `500 m × 500 m` vertical soil–plant columns** arranged along mountain slopes and valleys from `8,315 m` glaciers down to `142 m` at Sevoke. Every single simulated day (`86,400 s`), the model tracks **four coupled budgets** inside each column and passes excess water downhill toward rivers:

1. **Water budget:** How precipitation splits into canopy interception, snowpack, snowmelt, infiltration into **three soil layers** (`L1` topsoil, `L2` root zone, `L3` deep subsoil down to bedrock), evaporation, plant transpiration, deep groundwater leakage, and river discharge.
2. **Energy (heat) budget:** How sunlight, warm/cold air, wind, and snow cover determine leaf temperature ($T_c$), ground temperature ($T_s$), how fast water evaporates, and how quickly snow melts.
3. **Vegetation carbon budget:** How plant photosynthesis turns sunlight and soil water into leaf area (`LAI`), roots, and stems, which in turn feed back onto tomorrow's rainfall interception and shading.
4. **Water "fingerprint" & age tags (`Tracking`):** Every drop of water carries chemical and age labels through every transfer:
   * **Stable isotopes ($\delta^{18}\text{O}$ and $\delta^2\text{H}$ in `‰ VSMOW`):** Heavy water molecules (`¹⁸O`, `²H`) condense out of clouds slightly faster at cool high elevations and evaporate slower from soil than light water (`¹⁶O`, `¹H`). Tracking these ratios reveals *how much evaporation occurred* and *whether river flow came from rain, snowmelt, or older soil/groundwater*.
   * **Deuterium excess ($\text{d-excess} = \delta^2\text{H} - 8\,\delta^{18}\text{O}$):** Highlights kinetic evaporation fractionation away from normal rainfall.
   * **Water Age (`days`) & Origin Fractions (`fMelt`, `fGWlat`, `fGWseep`):** Tracks how many days water stayed inside snow, soil, or streams, and what share (`0–1`) originated from snowmelt vs. subsurface groundwater.

### Two Essential Concepts for Beginners

* **Why run `2019–2020` as a "spin-up" (`warm-up`) period?**  
  Before Day 1 starts, we only have approximate elevation regressions for starting snow depth, soil moisture, water age, and soil isotopes. Running `730` daily steps (`2019–2020`) allows real daily weather to flush and mix out those initial guesses. All validation statistics and maps therefore analyze **only the post-spin-up years `2021–2023` (Days `730–1,825`)**.
* **Are field isotope samples fed continuously into the simulation?**  
  **No.** Field water samples (`495` total / `491` inside the Sevoke boundary from `Sikkim_database.xlsx`) were used *only before the run started* (`05_prepare_isotopes_and_configs.py`) to build starting Day-0 maps and anchor precipitation isotope forcing (`d18O_precip.bin`, `d2H_precip.bin`). Once the simulation starts on Day 1, EcH₂O-iso **never reads or assimilates** field river, lake, groundwater, or snow observations; all simulated stream and soil dynamics emerge purely from weather, terrain, soil, and vegetation physics.

![Teesta EcH2O-iso Modeling Workflow](teesta_workflow_flowchart.png)

### Order of Calculations Inside One Simulated Day (`SolveTimeStep.cpp`)

Every day $t \in [1, 1825]$ executes the same physical chain cleanly from top of canopy down to river outlet:

1. **Canopy & Plants (`SolveCanopyFluxes`):** Leaves intercept rain/snow, excess drips down (`throughfall`), leaf pores open (`Jarvis conductance`), roots drink from soil layers `L1–L3` (`transpiration`), and canopy water mixes isotopes.
2. **Ground Surface, Snow & Vertical Soil (`SolveSurfaceFluxes`):** Rain vs. snow partitions at `1.5 °C`, surface temperature ($T_s$) closes the ground energy balance, snow melts when $T_s \ge 0\text{ °C}$, liquid water soaks into topsoil (`Green–Ampt infiltration`), soil evaporates with **Craig–Gordon isotope enrichment**, wet soil drains downward by gravity (`L1 → L2 → L3`), and deep water leaks out the bottom (`Leakage`).
3. **Plant Growth (`CalculateGrowForest`):** Sunlight and transpiration drive photosynthesis (`GPP` & `NPP`), updating leaves, stems, and roots.
4. **Downhill Flow & River Routing (`LateralRouting`):** Walking strictly downhill from peaks to Sevoke along `ldd.map`, overland water can soak back into downhill topsoil (`reinfiltration`), groundwater moves laterally through `L3 → L2 → L1`, seeps into river channels (`chanwidth > 0`), and exits via **Kinematic Wave river routing**, updating river discharge ($Q$) and stream isotopes.
5. **Bookkeeping & Saving (`CalculateBudgets`, `IncrementAge`, `Report2*`):** Every active water store ages by `+1 day`, global water conservation is checked (`MBErr ≈ 0`), and daily summaries, gauge `.tab` series, and monthly `.map` grids are saved.

---

## 2. Stage 1 — Data Inputs and How They Are Prepared (`teesta_prep/01..05`)

All static grid layers live in [`teesta_model/Spatial/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/Spatial) (PCRaster `.map` rasters and `.tab` tables), and daily weather/isotope time series live in [`teesta_model/Climate/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/Climate) as binary `.bin` files (`80,648 bytes` each: 256-byte header, `int32 nTs=1826`, `float32[1826]` timestamps, `int32 nZones=10`, `uint32[10]` zone IDs, and `float32[1826 × 10]` daily zone values).

### 2.1 Topography, Rivers, Gauges & Climate Elevation Bands (`01_download_dem_and_delineate.py`)

* **What raw data is used:** Nine `30 m` **Copernicus GLO-30 DEM** tiles (`N26–N28`, `E087–E089`) averaged and projected to `500 m` UTM Zone 45N (`EPSG:32645`).
* **Making drainage water-tight:** Real DEMs contain flat pockets that trap virtual water. Using **Priority-Flood sink filling** with lexicographic elevation tie-breaking produces a cycle-free **Local Drain Direction map (`ldd.map`)** guaranteeing every single one of the `32,977` active pixels flows to the Sevoke outlet (surrounded by a required 1-cell `NoData` border).
* **Defining river channels (`chanwidth.map`):** Any pixel draining an upstream area $A \ge 25.0\text{ km}^2$ (`1,908` stream cells, or `5.8%` of the basin) is treated as a river channel whose width scales empirically with area:
  $$w_{\text{ch}} = \text{clip}\!\left(2.5 \, A_{\text{km}^2}^{0.4},\; 2.0,\; 250.0\right)\;\text{[m]}$$
  yielding river widths from `2.0 m` in headwaters up to `92.13 m` at Sevoke (`0` on the `31,069` non-channel hillslope cells), with uniform Manning roughness $n = 0.045$ (`chanmanningn.map`) and stream–aquifer exchange parameter `chanparam = 0.02` (`chanparam.map`).
* **Where model time series are recorded (`Tsmask.map`):**

| Mask ID | `.tab` Column | Station Name | Coordinates (WGS84) | Grid Cell `(row, col)` | Upstream Area (`km²`) |
| :---: | :---: | :--- | :---: | :---: | :---: |
| `1` | `point# 1` | **Sevoke** (Basin Outlet) | `26.9029° N, 88.4733° E` | `(307, 127)` / cropped `(280, 99)`* | `8,244.25` |
| `2` | `point# 2` | **Singtam** | `27.2340° N, 88.4980° E` | `(207, 100)` | `4,882.75` |
| `3` | `point# 3` | **Chungthang** | `27.6040° N, 88.6450° E` | `(124, 132)` | `2,810.00` |

*\*Note: `(307, 127)` is the outlet index on the uncropped DEM before trimming the grid to `284 × 180`; `OutletDisch.tab` logs Sevoke inside the trimmed domain at `(row 280, col 99)`.*

* **Climate Elevation Zones (`ClimZones.map`, `elev_bands.csv`):** Because Himalayan weather shifts dramatically across `8,173 m` of relief, the basin is divided into 10 elevation bands so each altitude receives its own lapse-adjusted daily weather and precipitation isotope signal:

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

### 2.2 Soil Hydraulic, Thermal & Snow Parameters (`02_download_soilgrids.py`)

* **What raw data is used:** **ISRIC SoilGrids v2.0** (`sand`, `silt`, `clay`, bulk density `bdod`, organic carbon `soc` at 6 depths `0–200 cm`) and **SoilGrids 2017 `BDTICM`** total depth to bedrock (`0.01 × cm`, clipped to `1.0–6.0 m`).
* **Three vertical buckets per pixel:** Topsoil `L1 = 0.15 m` (`0–15 cm`), mid root zone `L2 = 0.45 m` (`15–60 cm`), and deep subsoil `L3 = soildepth - 0.60 m` (`60 cm` down to bedrock).
* **Converting soil texture into water-flow physics (`Saxton & Rawls, 2006`):** From sand/clay/organic-matter fractions ($\text{OM} = 1.724\,\text{SOC}$), pedotransfer functions estimate permanent wilting moisture ($\theta_{1500}$), field capacity ($\theta_{33}$, where gravity stops draining freely), total pore space ($\phi_{\text{SR}}$), and suction at full saturation ($\psi_{e,\text{kPa}}$):
  $$\phi = \frac{1}{2}\left[\left(1 - \frac{\text{BD}}{2.65}\right) + \phi_{\text{SR}}\right], \qquad \lambda_{\text{BC}} = \text{clip}\!\left(\frac{\ln(1500) - \ln(33)}{\max(\ln\theta_{33} - \ln\theta_{1500},\; 0.05)},\; 2.2,\; 14.0\right)$$
  $$|\psi_{\text{ae}}| = 0.102\,\psi_{e,\text{kPa}}\;\text{[m]}, \qquad K_{\text{sat}} = \text{clip}\!\left(\frac{1930\,(\phi - \theta_{33})^{3 - 1/\lambda_{\text{BC}}}}{3.6\times 10^{6}},\; 10^{-7},\; 5\times 10^{-4}\right)\;\text{[m s}^{-1}\text{]}$$
  $$\theta_r = \text{clip}(0.5\,\theta_{1500},\; 0.01,\; 0.45\,\phi)$$
  *In plain words:* $\phi$ (`poros`) is maximum water storage space; $\theta_r$ (`theta_r`) is thin water tightly stuck to clay grains that plants/evaporation cannot extract; $K_{\text{sat}}$ (`Ksat`) is how quickly water moves when soaked; $|\psi_{\text{ae}}|$ (`psi_ae`) is the capillary suction holding water in fine pores; and $\lambda_{\text{BC}}$ (`BClambda`) controls how sharply soil slows down as it dries.

| Map File | Physical Property | Units | Min | Median | Max |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `soildepth.map` | Total thickness (`L1 + L2 + L3`) | `m` | `1.00` | `6.00` | `6.00` |
| `soildepth.L1 / L2.map` | Upper layer thicknesses | `m` | `0.15 / 0.45` | `0.15 / 0.45` | `0.15 / 0.45` |
| `Ksat.map` / `.L2` / `.L3` | Saturated conductivity (L1 / L2 / L3) | `m s⁻¹` | `3.63e-6 / 1.67e-6 / 1.18e-6` | `1.22e-5 / 9.15e-6 / 7.05e-6` | `2.70e-5 / 1.92e-5 / 1.76e-5` |
| `poros.map` / `.L2` / `.L3` | Total porosity $\phi$ (L1 / L2 / L3) | `m³ m⁻³` | `0.499 / 0.461 / 0.437` | `0.589 / 0.513 / 0.484` | `0.638 / 0.586 / 0.536` |
| `theta_r.map` (L1) | Unusable residual moisture $\theta_r$ | `m³ m⁻³` | `0.044` | `0.089` | `0.119` |
| `psi_ae.map` (L1) | Capillary air-entry suction $|\psi_{\text{ae}}|$ | `m` | `0.051` | `0.051` | `0.365` |
| `BClambda.map` (L1) | Campbell pore-size index $b$ | `—` | `4.69` | `6.01` | `8.13` |
| `leakance.map`, `KvKh.map` | Bottom bedrock leak fraction, vertical/horiz ratio | `—` | `0.05, 0.40` | `0.05, 0.40` | `0.05, 0.40` |
| `SnowRainTemp.map` | Air temp below which precip falls as snow | `°C` | `1.50` | `1.50` | `1.50` |
| `snowmeltCoeff.map` | Snowmelt rate per °C above 0 °C | `m °C⁻¹ s⁻¹` | `4.10e-8` | `4.10e-8` | `4.10e-8` |
| `Init_SWE.map`, `Init_soiltemp.map` | Day-0 starting snow depth / soil temp | `m` / `°C` | `0.0 / -5.0` | `0.0 / 1.90` | `0.15 / 21.08` |

---

### 2.3 Land Cover & Plant Functional Types (`03_download_landcover_and_veg.py`)

* **What raw data is used:** **ESA WorldCover 2021 v200** (`10 m` land-cover map tiles `N24E087`, `N27E087`) aggregated over `100 m` blocks and combined with elevation (`2,200 m` broadleaf-to-conifer ecological treeline) into 6 land-cover patches (`patches.map`).
* Each patch blends 3 plant types (`SpeciesParams.tab`, `41` biological traits per species) plus leftover bare soil (`SpecsProp.tab`):

| Patch ID | Patch Description | Active Cells | Sp. 1 Conifer (`vegtype=0`) | Sp. 2 Broadleaf (`vegtype=2`) | Sp. 3 Alpine Grass (`vegtype=1`) | Bare Soil |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `1` | Broadleaf forest (`< 2,200 m`) | `11,919` | `0.15` | `0.70` | `0.10` | `0.05` |
| `2` | Subalpine conifer (`≥ 2,200 m`) | `7,865` | `0.65` | `0.15` | `0.12` | `0.08` |
| `3` | Shrub / alpine meadow | `6,119` | `0.05` | `0.05` | `0.75` | `0.15` |
| `4` | Cropland | `4` | `0.05` | `0.15` | `0.65` | `0.15` |
| `5` | Bare rock / urban / water | `3,206` | `0.00` | `0.00` | `0.10` | `0.90` |
| `6` | Perennial snow & glacier | `3,864` | `0.00` | `0.00` | `0.02` | `0.98` |

* **Key plant traits (`SpeciesParams.tab`):** Net growth ratio `NPP/GPPRatio` (`0.47, 0.48, 0.50`), maximum leaf pore conductance $g_{s,\max}$ (`0.008, 0.010, 0.012 m s⁻¹`), photosynthetic light efficiency $\alpha_q$ (`1.8e-6, 2.0e-6, 2.0e-6 gC J⁻¹`), optimum growth temperature $T_{\text{opt}}$ (`15, 20, 16 °C`), Beer's light-shading coefficient $K_{\text{Beers}}$ (`0.55, 0.55, 0.50`), water-use efficiency `WUE` (`800, 750, 650 gC m⁻¹`), root depth decay rate $k_{\text{root}}$ (`4.5, 3.5, 7.0 m⁻¹` — grass has shallow roots, broadleaf has deeper roots), and canopy water holding factor `MaxCanStorageParam` (`6e-4, 7e-4, 3e-4 m`).

---

### 2.4 Daily Weather Forcing (`04_download_era5land.py`)

* **What raw data is used:** Hourly **ERA5-Land** climate reanalysis (`2019-01-01 00:00 UTC` through `2024-01-01 00:00 UTC`) for air temp (`t2m`), dew-point (`d2m`), wind (`u10`, `v10`), precipitation (`tp`), incoming sunlight (`ssrd`), and thermal radiation (`strd`).
* **How weather is downscaled to the 10 elevation bands:**
  * **Temperature lapse:** Coarse ERA5 pixels smooth out steep mountain peaks, so temperatures are cooled at the standard atmospheric rate $\gamma_T = -0.0065\text{ °C m}^{-1}$ above ERA5's elevation (`Tavg`: `-24.42..29.10 °C`; `Tmax`: `-22.02..33.34 °C`; `Tmin`: `-27.03..25.33 °C`).
  * **Relative humidity (`RH`):** Computed from air temperature $T_a$ and dew-point $T_d$ using the Magnus saturation formula, clipped to `[0.05, 1.0]` (observed `0.1638–0.9942`):
    $$\text{RH} = \text{clip}\!\left(\frac{\exp\!\left(\frac{17.625\,T_d}{243.04 + T_d}\right)}{\exp\!\left(\frac{17.625\,T_a}{243.04 + T_a}\right)},\; 0.05,\; 1.0\right)$$
  * **Wind & daily totals:** Wind speed $u = \max(\sqrt{u_{10}^2 + v_{10}^2},\; 0.1)$ (`0.2967–2.424 m s⁻¹`); accumulated precipitation and radiation at `D+1 00:00 UTC` are divided by `86,400 s` to give rates: `Precip` (`0–2.848e-6 m s⁻¹`), `Sdown` (`18.36–372.6 W m⁻²`), and `Ldown` (`117.1–424.6 W m⁻²`).

---

### 2.5 Precipitation Isotopes & Initial Compartment Maps (`05_prepare_isotopes_and_configs.py`)

* **What raw data is used:** Field water samples in `Sikkim_database.xlsx` (`495` total; `491` inside Sevoke: `277 Stream`, `146 River`, `23 Snow`, `15 Groundwater`, `14 Lake`, `9 Rainfall`, `4 Glacier`, `3 Hot Spring`) combined with **Zenodo `18309766`** (`Monthly_194709_202403.nc`) monthly precipitation isotope climatology.
* **Why we combine them:** We need *daily* rain/snow isotopic values for all 5 years across 10 elevation bands, which point field campaigns alone do not cover continuously.
  1. From Sikkim `Rainfall + Snow` ($n=32$), the Local Meteoric Water Line is $\delta^2\text{H} = 8.222\,\delta^{18}\text{O} + 20.708\text{ ‰}$, with an altitude depletion of $-2.166\text{ ‰ km}^{-1}$ ($\delta^{18}\text{O}$).
  2. Monthly seasonal anomalies from Zenodo `18309766` (weighted by daily rainfall in `Precip.bin`) are anchored to Sikkim's Groundwater elevation baseline ($\delta^{18}\text{O}_{\text{gw}}(z) = -0.001144\,z - 6.520\text{ ‰}$), producing `d18O_precip.bin` (`-26.21` to `+4.153 ‰`) and `d2H_precip.bin` (`-194.8` to `+54.86 ‰`).
* **Starting Day-0 compartment maps (`init_*`):** Elevation regressions initialize `snowpack` (`Snow+Glacier`, `-7.188 ‰/km`, clamped `[-26, -4]`), `surface` (`Stream+River+Lake`, `-1.514 ‰/km`, clamped `[-22, -3]`), and `soilL3` (`Groundwater`, `-1.144 ‰/km`, clamped `[-22, -3]`), while `soilL1 = 0.7·surface + 0.3·soilL3` and `soilL2 = 0.3·surface + 0.7·soilL3`. Starting water ages (`Age_*.map`) are `0, 0, 30, 180, 730 days` for snowpack, surface, `L1`, `L2`, and `L3`.

---

## 3. Stage 2 — Inside the Daily Model Engine (`EcH₂O-iso V3.0` Equations)

Active configuration switches ([`config.ini`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/config.ini), [`configTrck.ini`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/configTrck.ini)): `Tracking = 1`, `Reinfiltration = 1`, `Channel = 1`, `Channel_Infiltration = 0`, `Lateral_Exit = 1`, `Vegetation_dynamics = 1`, `Aerodyn_resist_opt = 0` (Penman–Monteith log wind), `Soil_resistance_opt = 3` (Sakaguchi & Zeng, 2009), `Mixing_mode = 1`, `water_frac = 1`, `water_two-pore_domain = 0`, `Fractionation_surface_relhum = 1`, and `Fractionation_turbulent_factor = 1`.

### 3.1 Basic Atmospheric Properties ([`ConstAndFuncs.h`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/includes/ConstAndFuncs.h), [`ConstAndFuncs.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Functions/ConstAndFuncs.cpp))

* **What this solves:** Before computing evaporation or energy heat exchange, the model needs how much energy it takes to evaporate 1 kg of water ($\lambda_v$), how dense the air is ($\rho_a$), how much water vapor air can hold at temperature $T$ ($e_s$), and the psychrometric constant ($\gamma$) that adjusts evaporation physics for high-mountain thin air at elevation $z$:

$$\lambda_v(T_a) = 2.501\times 10^6 - 2361\,T_a\;\text{[J kg}^{-1}\text{]}, \qquad \rho_a(T_a) = \frac{101325}{R_a\,(T_a + 273.2)}\;\text{[kg m}^{-3}\text{]}$$
$$e_s(T) = 611\,\exp\!\left(\frac{17.3\,T}{T + 237.3}\right)\;\text{[Pa]}, \qquad \gamma(z, T_a) = \frac{c_{p,a}\,P_0\,(1 - 0.0065\,z/293)^{5.26}}{0.622\,\lambda_v(T_a)}\;\text{[Pa K}^{-1}\text{]}$$

* **Constants:** $R_a = 287.05\text{ J kg}^{-1}\text{K}^{-1}$ (dry air gas constant), $c_{p,a} = 1005\text{ J kg}^{-1}\text{K}^{-1}$ (air heat capacity), $P_0 = 101325\text{ Pa}$ (sea-level pressure), $\rho_w = 1000\text{ kg m}^{-3}$ (water density), $\lambda_f = 334000\text{ J kg}^{-1}$ (latent heat of snow fusion), and $\sigma = 5.67040040\times 10^{-8}\text{ W m}^{-2}\text{K}^{-4}$ (Stefan–Boltzmann radiation constant).

---

### 3.2 Canopy Interception, Stomata, Roots & Plant Growth

1. **Rain caught on leaves (`CanopyInterception.cpp`):**  
   * *Question:* How much rain clings to leaves ($S_{\max}$), and how much drips onto the ground (`throughfall`, $D$)?
   $$D = \frac{\max(0,\; C + P_p\,\Delta t - S_{\max})}{\Delta t}, \qquad \Delta C = (P_p - D)\,\Delta t, \qquad S_{\max} = \text{MaxCanStorageParam}\cdot\text{LAI}$$
   where $C$ is existing water on leaves [`m`], $P_p$ is rainfall rate [`m s⁻¹`], and $\Delta t = 86,400\text{ s}$.

2. **How wide plant leaf pores open (`Jarvis Stomatal Conductance`, [`CalculateCanopyConduct.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/CalculateCanopyConduct.cpp)):**  
   * *Question:* Plants open pores (`stomata`) to take in $\text{CO}_2$, but close them if it is dark, freezing, dry air (`VPD`), or dry soil (`leaf water potential` $\psi_l$). Each stress factor $f \in [0, 1]$ reduces maximum conductance $g_{s,\max}$:
   $$g_s = \max\!\left(10^{-14},\; g_{s,\max}\cdot\text{LAI}\cdot f_{\text{light}}\cdot f_{\text{temp}}\cdot f_{\text{vpd}}\cdot f_{\psi}\right)$$
   $$f_{\text{light}} = \frac{R_s}{c_L + R_s}, \qquad f_{\text{temp}} = \left[\left(\frac{T_a - T_{\min}}{T_{\text{opt}} - T_{\min}}\right)\left(\frac{T_{\max} - T_a}{T_{\max} - T_{\text{opt}}}\right)\right]^{\frac{T_{\max} - T_{\text{opt}}}{T_{\text{opt}} - T_{\min}}}$$
   $$f_{\text{vpd}} = \exp(-c_{\text{vpd}}\,\text{VPD}), \qquad f_{\psi} = \text{clip}\!\left(\frac{\psi_{\text{low}} - \psi_l}{\psi_{\text{low}} - \psi_{\text{high}}},\; 0,\; 1\right)$$
   where $R_s$ is incoming shortwave sunlight, $T_a$ is air temperature, $\text{VPD}$ is air dryness (`vapor pressure deficit`), and $c_L, c_{\text{vpd}}, \psi_{\text{low}}, \psi_{\text{high}}$ are species traits from `SpeciesParams.tab`.

3. **Where roots drink water (`CalcRootDistrib.cpp`):**  
   * *Question:* What fraction of transpiration comes from topsoil `L1` ($f_1$), root zone `L2` ($f_2$), and deep soil `L3` ($f_3$)?
   $$f_1 = \frac{1 - e^{-k_{\text{root}} d_1}}{1 - e^{-k_{\text{root}} d}}, \qquad f_2 = \frac{e^{-k_{\text{root}} d_1} - e^{-k_{\text{root}} (d_1+d_2)}}{1 - e^{-k_{\text{root}} d}}, \qquad f_3 = 1 - f_1 - f_2$$
   where $d_1, d_2, d$ are layer and total soil depths and $k_{\text{root}}$ is how quickly roots taper off with depth.

4. **Leaf wind resistance & Canopy Energy Balance ([`CalcAerodynResist.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Radiation/CalcAerodynResist.cpp), [`SolveCanopyEnergyBalance.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/SolveCanopyEnergyBalance.cpp)):**  
   * *Question:* What leaf temperature ($T_c$) makes absorbed sunlight + infrared radiation ($R_{n,c}$) equal heat spent evaporating/transpiring ($\text{LE}_c$) plus warm air convection ($H_c$)?  
   Aerodynamic resistance combines logarithmic wind profiles above/below the canopy with exponential within-canopy air drag ($r_a = r_{\text{log},u} + r_{\text{exp}} + r_{\text{log},o}$, where $r_{\text{log}} = [\ln((z_a - z_d)/z_0)]^2 / (\kappa^2 \max(u, 0.01))$, $\kappa = 0.4$). Then $T_c$ solves $R_{n,c} + \text{LE}_c + H_c = 0$:
   $$R_{n,c} = R_s(1 - \alpha_c)\left(1 - e^{-K_{\text{Beers}}\,\text{LAI}}\right) + \varepsilon_c R_{l,\downarrow} - \varepsilon_c \sigma (T_c + 273.2)^4$$
   $$\text{LE}_c = \frac{\rho_a c_{p,a}}{r_a\,\gamma}\left(e_a - e_s(T_c)\,\text{RH}_{\text{leaf}}\right), \qquad H_c = \frac{\rho_a c_{p,a}}{r_a}(T_a - T_c)$$
   coupled to available root-zone moisture across $(f_1, f_2, f_3)$ in [`NoSperryEnergyWaterBalance.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Forest/NoSperryEnergyWaterBalance.cpp).

5. **Photosynthesis & Plant Growth (`GrowForest.cpp`):**  
   * *Question:* Given photosynthetically active sunlight ($\text{PAR} = 0.47\,R_s\,\Delta t$) and water transpired by the tree ($E_T$), how much carbon (`GPP` gross, `NPP` net growth) is built?
   $$\text{GPP} = \frac{\sqrt{\alpha_q\,\text{PAR}\cdot\text{WUE}\cdot E_T}}{\Delta t}\,f_a\,f_t, \qquad \text{NPP} = \text{GPP}\cdot r_{\text{NPP/GPP}}$$
   where $f_a, f_t$ are forest-age and temperature modifiers and $r_{\text{NPP/GPP}}$ subtracts respiration losses before adding new carbon to leaves, stems, and roots.

---

### 3.3 Ground Surface Energy Balance, Soil Evaporation & Snowmelt

* **What this solves (`SolveSurfaceEnergyBalance.cpp`):**  
  Sunlight filtered through tree leaves hits snow or soil. EcH₂O-iso finds the ground/snow skin temperature $T_s$ (via Newton–Raphson iteration until $|\Delta T_s| \le 10^{-5}\text{ °C}$) so all surface heat fluxes balance to zero:

  $$R_{n,s} + \text{LE}_s + H_s + G_s + S_{\text{snow}} + L_M + R_{\text{rain}} = 0$$

  * **Net radiation ($R_{n,s}$, `NetRad.cpp`):** Sunlight reaching beneath the canopy minus reflected light ($\alpha_s = 0.80$ if snow is present, reflecting 80% of sun!) plus downward air/canopy heat minus outward thermal glow:
    $$R_{n,s} = R_s(1 - \alpha_s)e^{-K_{\text{Beers}}\,\text{LAI}} + \varepsilon_s(1 - \varepsilon_c)R_{l,\downarrow} + \varepsilon_s\varepsilon_c\sigma(T_c+273.2)^4 - \varepsilon_s\sigma(T_s+273.2)^4$$
  * **Evaporation heat ($\text{LE}_s$), air convection ($H_s$), ground conduction ($G_s$), snow warming ($S_{\text{snow}}$), and rain heat ($R_{\text{rain}}$):**
    $$\text{LE}_s = \frac{\rho_a c_{p,a}}{\gamma}\left(\frac{1}{r_a + r_s} + r_c\right)\beta\,(e_a - e_s(T_s)), \qquad H_s = \frac{\rho_a c_{p,a}}{r_a}(T_a - T_s)$$
    $$G_s = C\,d_{\text{th}}\frac{T_{s,\text{old}} - T_s}{\Delta t} + C\,d_{\text{th}}\frac{2\pi(T_d - T_s)}{P_e}, \qquad S_{\text{snow}} = -c_{\text{ice}}\rho_w h_{\text{SWE}}\frac{T_s - T_{s,\text{old}}}{\Delta t}, \qquad R_{\text{rain}} = \rho_w c_{p,w} R\,T_a$$
    *(Note: When snow depth exceeds `5 mm` ($h_{\text{SWE}} > 0.005\text{ m}$), snow insulates the ground: $G_s = 0$, soil evaporation $\text{LE}_s = 0$, and $\beta = 1$. On snow-free soil, wetness factor $\beta = 1$ when moisture $\theta_1 \ge \theta_{\text{fc}}$ and $\beta = 0.25[1 - \cos(\pi\theta_1/\theta_{\text{fc}})]^2$ when drier.)*
  * **Soil resistance to evaporation (`Sakaguchi & Zeng, 2009`, `Soil_resistance_opt = 3`, `CalcSoilResist.cpp`):**  
    As topsoil `L1` dries out, water vapor must diffuse upward through a thicker dry crust ($L_{\text{dry}}$) at vapor diffusivity $D_v$ ($D_0 = 2.2\times 10^{-5}\text{ m}^2\text{s}^{-1}$), slowing bare-soil evaporation:
    $$L_{\text{dry}} = d_1\,\frac{\exp\!\left[\left(1 - \theta_1/\phi_1\right)^5\right] - 1}{e - 1}, \qquad D_v = D_0\,\phi_1^2\left(1 - \frac{\theta_{r,1}}{\phi_1}\right)^{2 + 3\lambda_{\text{BC},1}}, \qquad r_s = \frac{L_{\text{dry}}}{D_v}$$
  * **Snowmelt (`MeltHeat.cpp`, `SnowOutputPhase.cpp`):** Whenever snow exists and $T_s \ge 0\text{ °C}$, degree-day melt energy $L_M$ and melt depth $\Delta h_{\text{melt}}$ add fresh meltwater to surface ponding:
    $$L_M = -\min\!\left(\frac{\rho_w\lambda_f\,\text{SWE}}{\Delta t},\; \rho_w\lambda_f M T_s\right), \qquad \Delta h_{\text{melt}} = \min\!\left(\text{SWE},\; \frac{-L_M\,\Delta t}{\lambda_f\,\rho_w}\right)$$

---

### 3.4 Infiltration, Drainage & Bedrock Leakage

1. **Soaking into topsoil (`Green–Ampt Infiltration`, [`Infilt_GreenAmpt.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/Infilt_GreenAmpt.cpp)):**  
   * *Question:* Can the soil absorb all incoming rain/snowmelt ($i$), or will excess water puddle (`ponding`) on top?  
   Potential infiltration rate $f$ depends on wet-soil permeability ($K_{\text{sat},1}$), capillary suction ($|\psi_{\text{ae},1}|$), moisture deficit ($\Delta\theta$), and already-absorbed depth ($F$). If rain rate $i > f$ after ponding time $t_p$, excess pools on the surface; if a soil layer fills past porosity, overflow spills down `L1 → L2 → L3` or pops back out (`exc3`):
   $$f = K_{\text{sat},1}\left(\frac{|\psi_{\text{ae},1}|\,\Delta\theta}{F} + 1\right), \qquad t_p = \frac{K_{\text{sat},1}\,|\psi_{\text{ae},1}|\,\Delta\theta}{i\,(i - K_{\text{sat},1})}$$

2. **Gravity drainage & deep leakage (`SoilWaterRedistribution.cpp` & `SoilEvapotranspiration.cpp`):**  
   * *Question:* How much excess water drains downward past field capacity ($\theta_{\text{fc},i}$), leaks out the bottom bedrock, or evaporates directly from `L1`?  
   Whenever layer moisture $V_i/d_i > \theta_{\text{fc},i}$, drainage occurs using $a_i = \Delta t\,K_{\text{sat},i}/(\phi_i - \theta_{r,i})$:
   $$V_{i,\text{new}} = \max\!\left(\frac{V_i + a_i\,\theta_{r,i}}{1 + a_i/d_i},\; \theta_{\text{fc},i}\,d_i\right), \qquad E_{\text{soil}} = \min\!\left(\frac{1}{r_s},\; \frac{-\text{LE}_s}{\rho_w\lambda}\right)$$
   In deep layer `L3`, the bottom boundary drainage uses $a_3 = \Delta t\,K_{\text{sat},3}\,f_{\text{leak}}/(\phi_3 - \theta_{r,3})$, where $f_{\text{leak}}$ (`leakance = 0.05`) controls how fast deep water exits the watershed bottom (`Leakage`).

---

### 3.5 Downhill Water Movement & River Routing ([`LateralRouting.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/LateralRouting.cpp), [`KinematicWave.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Hydro/KinematicWave.cpp))

Walking cell by cell from the highest peaks down to Sevoke along `ldd.map`:

1. **Re-infiltration:** Surface runoff entering a cell from uphill (`ponding`) can soak back into that cell's topsoil if `L1` has empty room (`Reinfiltration = 1`).
2. **Groundwater seepage into streams (`qc`):** Where a river channel exists (`chanwidth > 0`), excess mobile groundwater above field capacity ($\text{gw}_l$ in layers $l \in \{1, 2, 3\}$) seeps out of soil banks into the river:
   $$q_{c,l} = K_{\text{sat},l}\,\text{gw}_l\left(1 - e^{-\text{chanparam}_l\,\text{gw}_l}\right)$$
3. **Downhill subsurface flow (`L3 → L2 → L1`):** Excess groundwater above field capacity flows laterally downhill (`cell j → cell j+1`) driven by terrain slope:
   $$h_{j+1}^{i+1} = \frac{\frac{\Delta t}{\Delta x}\,q_{j+1}^i + h_j^{i+1} + R - \text{ret} - \text{def}}{1 + \alpha_l\,\frac{\Delta t}{\Delta x}}, \qquad \alpha_l = K_{\text{sat},l}\sin(\arctan(\text{slope}))$$
   If a receiving layer exceeds total porosity, forced water returns upward (`L3 → L2 → L1 → ground surface exfiltration`).
4. **River streamflow wave (`KinematicWave.cpp`):** All lateral seepage and surface runoff entering a channel cell joins upstream river flow ($Q_{i,j+1}$) and solves Manning's open-channel wave equation for outflow discharge $Q_{k+1}$:
   $$\frac{\Delta t}{\Delta x}\,Q_{k+1} + a\,Q_{k+1}^{0.6} = \frac{\Delta t}{\Delta x}\,Q_{i,j+1} + \Delta t\,q_{\text{all}}, \qquad a = \left(\frac{w_{\text{ch}}^{0.67}\,n}{\sqrt{\text{slope}}}\right)^{0.6}$$
   *Important behavior:* Stream isotope matrices (`_channel`: `d18Ochn`, `d2Hchn`) are updated **only on cells where `chanwidth > 0` (`1,908` river pixels)** and inflow `FinChn > 0` ([`MixingV_latup.cpp#L224-L251`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Tracking/MixingV_latup.cpp#L224-L251)). The remaining `31,069` non-stream hillslope pixels keep their Day-0 `init_d18O_surface` values unchanged!

---

### 3.6 Isotope Mixing, Soil Fractionation & Water Age ([`Tracking.h`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/includes/Tracking.h), [`Fractionation_Esoil.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Tracking/Fractionation_Esoil.cpp), [`IncrementAge.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Tracking/IncrementAge.cpp))

1. **Mass-weighted conservative mixing (`Mixing_mode = 1`):**  
   * *Question:* When new water ($q_{\text{in}}$ with isotope concentration $C_{\text{in}}$) enters a storage box ($h_{\text{old}}$ with concentration $C_{\text{old}}$) while outflow ($q_{\text{out}}$) leaves at the same time, what is the new mixed signature $C_{\text{new}}$?
   $$C_{\text{new}} = \frac{C_{\text{old}}\left(h_{\text{sum}} - \tfrac{1}{2}q_{\text{in}}\right) + C_{\text{in}}\,q_{\text{in}}}{h_{\text{sum}} + \tfrac{1}{2}q_{\text{in}}}, \qquad h_{\text{sum}} = \frac{1}{2}\left[h_{\text{old}} + q_{\text{in}} + \max(0,\; h_{\text{old}} - q_{\text{out}})\right]$$
   Passive source fractions (`fMelt` = share from snowmelt, `fGWlat` = share routed laterally through soil, `fGWseep` = share from GW seepage) and `Water Age` mix using this exact same rule.

2. **Evaporative Enrichment (`Craig–Gordon Fractionation` in topsoil `L1`):**  
   * *Question:* Evaporation removes light `¹⁶O` and `¹H` water molecules faster than heavy `¹⁸O` and `²H`. How enriched does the leftover topsoil water ($\delta_{\text{new}}$) become when evaporation shrinks `L1` volume ($f = V_{\text{new}}/V_{\text{old}} < 0.999$)?  
   Step-by-step physics implemented in [`Fractionation_Esoil.cpp`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/Tracking/Fractionation_Esoil.cpp):
   * **(a) Humidity at the soil pore surface:** Normalize air humidity to ground temperature ($h_a' = h_a\,\frac{e_s(T_a)}{e_s(T_s)}$) and compute soil pore humidity ($h_s = \beta + (1 - \beta)\,h_a'$).
   * **(b) Equilibrium vapor offset (`Horita & Wesolowski, 1994`):** Temperature-dependent equilibrium factor $\alpha^+$ gives $\varepsilon^+ = (1 - 1/\alpha^+)\times 10^3$ and vapor composition $\delta_a = (\delta_{\text{precip}} - \varepsilon^+)/\alpha^+$.
   * **(c) Soil-pore turbulence & diffusion (`Mathieu & Bariac, 1996`; `Merlivat, 1978`):** Wetness exponent $n = 1 - 0.5\,\frac{\theta_1 - \theta_{r,1}}{\phi_1 - \theta_{r,1}}$ sets kinetic enrichment $\varepsilon_k = (h_s - h_a')(1 - D_i/D)\times 10^3\,n$, using heavy/light diffusivity ratios $D_i/D = 0.9757$ (`δ²H`) and $0.9727$ (`δ¹⁸O`).
   * **(d) Enrichment asymptote & final signature (`Good et al., 2014`):** Combining $\varepsilon = h_s\varepsilon^+ + \varepsilon_k$ yields the steady-state limit $\delta_s$ and slope exponent $m$, updating leftover soil water $\delta_{\text{new}}$ and escaping vapor $\delta_{\text{evap}}$:
     $$\delta_s = \frac{h_a'\,\delta_a + \varepsilon}{h_a' - \varepsilon/1000}, \qquad m = \frac{h_a' - \varepsilon/1000}{h_s - h_a' + \varepsilon_k/1000}$$
     $$\delta_{\text{new}} = \delta_s - (\delta_s - \delta_{\text{old}})\,f^m, \qquad \delta_{\text{evap}} = \max\!\left(-1000,\; \frac{h_s\,\alpha^+\,\delta_{\text{new}} - h_a'\,\delta_a - \varepsilon}{h_s - h_a' + \varepsilon_k/1000}\right)$$

3. **Aging clock (`IncrementAge.cpp`):** At the end of each day, water inside all active storages (`snowpack`, `ponding`, `channel`, `soilL1..L3`) increases in age by `+1 day` ($\Delta t / 86400$).

---

## 4. Stage 3 — Outputs Generated & How to Use Them

Running [`./ech2o_iso config.ini`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/config.ini) (8 OpenMP threads, runtime `02:45:18`) produced **`472` raw output files** in [`teesta_model/Outputs/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/Outputs). Post-processing scripts (`plot_isotope_maps.py`, `plot_validation_diagnostics.py`, `plot_hydro_tracer_maps.py`, `validate_teesta_model.py`) transformed them into **`16` figures**, **`36` GIS GeoTIFFs** in [`teesta_model/maps/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/maps), and **`11` validation tables** in [`teesta_model/validation/`](file:///home/harsh/SILIKA/IAEA_project/ech2o-iso/teesta_prep/teesta_model/validation):

| Output Group | Key Files | Frequency & Coverage | Format & Units |
| :--- | :--- | :--- | :--- |
| **Basin Summaries** (`8` raw `.txt`) | `BasinSummary.txt`, `BasinVegSummary.txt`, `Basind18OSummary.txt`, `Basind2HSummary.txt`, `BasinAgeSummary.txt`, `BasinfMeltSummary.txt`, `BasinfGWlatSummary.txt`, `BasinfGWseepSummary.txt` | Daily (`1,825` rows); flux columns accumulate over time, storage columns show daily state | Tab-separated text; water (`m³`), carbon (`gC`), `MBErr` (`%`), tracers (`‰`, `days`, `0–1`) |
| **Gauge Time Series** (`46` raw `.tab`) | `Streamflow.tab`, `OutletDisch.tab`, `SWE.tab`, `Evap*.tab`, `SoilMoisture*.tab`, `d18O_*.tab`, `d2H_*.tab`, `Age_*.tab`, `fMelt_*.tab`, `fGWlat_*.tab`, `fGWseep_*.tab` | Daily (`1,825` rows) at `point# 3` (Chungthang), `point# 2` (Singtam), `point# 1` (Sevoke) | Xhydro `.tab` ASCII; `Q` (`m³ s⁻¹`), `d18O`/`d2H` (`‰`), `Age` (`d`), fractions (`0–1`) |
| **Spatial Map Snapshots** (`418` raw `.map`) | `Q000000*`, `SWE0000*`, `Evap000*`, `Melt000*`, `SWCav00*`, `d18Ochn*`, `d18Ogw0*`, `d18Osnw*`, `d2Hchn0*`, `d2Hgw00*`, `d2Hsnw0*` | Day `.001` + every 30 days after 2-yr spin-up (`730` to `1,810`: `38` dates × `11` vars) | PCRaster grids (`284 × 180`, `EPSG:32645`). *Note: `Rep_Age_*` and `Rep_fMelt_*` were `0` in `configTrck.ini`, so spatial grids exist for isotopes/Q/SWE/Melt/ET while Age & fMelt exist as daily `.tab` & basin summaries.* |
| **Maps, GeoTIFFs & Validation Tables** | `16` PNGs + `36` GeoTIFFs (`maps/`) + `water_balance_*.csv`, `seasonal_isotope_validation_metrics.csv`, `validation_report_summary.json` | `2021–2023` post-spin-up annual, seasonal & daily diagnostics | 300 dpi PNGs, `Float32` GeoTIFFs (`EPSG:32645`), CSV/JSON |

---

## 5. Baseline Simulation Results, Validation & Physical Diagnosis

### 5.1 Where All the Precipitation Goes (5-Year Basin Water & Carbon Balance)

The numerical mass balance closes almost perfectly (`MBErr = -1.165e-9 %`, total `8,244.25 km²`):

| Water / Carbon Term | 5-Yr Volume (`m³`) | 5-Yr Depth (`mm`) | Post-Spin-Up Mean (`2021–2023 mm/yr`) | Share of Precip | Plain-English Meaning |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Precipitation (`Precip`)** | `1.73770e+11` | `21,077.7` | `4,043.6` | `100.0 %` | Total rain + snow entering across 10 bands |
| **Throughfall (`TFall`)** | `1.62053e+11` | `19,656.5` | `3,789.8` | `93.3 %` | Water reaching snow/ground past leaves |
| **Infiltration (`Infilt`)** | `1.10564e+11` | `13,411.0` | `2,669.9` | `63.6 %` | Liquid water soaking into topsoil `L1` |
| **Snowpack / Melt (`Snpack`/`Snmelt`)** | `9.103e+9` / `2.320e+10` | `1,104.2` / `2,814.1` | `— / 552.9` | `5.2 / 13.4 %` | Perennial snow growing yearly above `~4,800 m` (`SnowFrac = 43.99%`) |
| **Total Evapotranspiration (`ET`)** | `1.94115e+10` | `2,354.6` | `442.1` | `11.2 %` | Canopy evap `1,421.2` + Soil evap `346.3` + Transp `587.1 mm` |
| **Surface Runoff to Streams (`SrftoCh`)** | `4.30341e+10` | `5,219.9` | `951.2` | `24.8 %` | Fast overland runoff dominating rivers (`SrfOut = 5,220.4 mm`) |
| **GW Seepage to Streams (`GW1/2/3toCh`)** | `4.349e+06` | `0.528` | `0.106` | `0.0025 %` | Very low slow groundwater feeding streams |
| **Bottom Bedrock Leakage (`Leakage`)** | `9.75180e+10` | `11,828.6` | `2,473.1` | `56.1 %` | **Major leak:** `leakance = 0.05` drains >½ of rain out the bottom |
| **Residual Storage (`Soil + GW`, `d1825`)** | `1.78230e+10` | `2,161.9` | `—` | `10.3 %` | Soil moisture incl. `129.2 mm` saturated GW (`+1,672 mm` 5-yr net storage gain) |
| **Carbon Assimilation (`GPP` / `NPP`)** | `—` | `1,962.2 / 942.8 gC m⁻²` | `379.5 / 182.4` | `—` | Final root / stem / leaf carbon: `281.5 / 5,421.6 / 195.6 gC m⁻²` |

![Teesta Basin Water Balance Summary](../maps/water_balance_summary.png)

### 5.2 River Discharge & Tracer Changes Downstream (`Chungthang → Singtam → Sevoke`)

Moving downstream from cold alpine headwaters (`Chungthang`) through mid-hills (`Singtam`) to the plains outlet (`Sevoke`), river discharge grows, snowmelt share drops (`22.8% → 10.5%` on Day 1825; post-spin-up mean `19.5% → 12.4%`), water becomes isotopically heavier (more enriched by lower-elevation rainfall), and water transit age doubles:

| Gauge Station (`point#`) | 5-Yr Mean / Median / Max $Q$ (`m³ s⁻¹`) | Day 1825 $\delta^{18}\text{O}_{\text{ch}}$ | Day 1825 $\delta^{2}\text{H}_{\text{ch}}$ | Day 1825 Water Age | Day 1825 `fMelt` | `2021–23` Mean `fMelt` / `Age ch / GW` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Chungthang** (`point# 3`) | `6.06 / 0.0046 / 375.0` | `-12.51 ‰` | `-83.29 ‰` | `272.4 d` | `22.8 %` | `19.5 %` / `214 / 272 d` |
| **Singtam** (`point# 2`) | `85.40 / 0.290 / 2,714.3` | `-10.23 ‰` | `-65.69 ‰` | `351.5 d` | `14.1 %` | `12.9 %` / `136 / 804 d` |
| **Sevoke** (`point# 1`) | `272.95 / 0.881 / 8,794.2` | `-9.00 ‰` | `-56.31 ‰` | `414.1 d` | `10.5 %` | `12.4 %` / `126 / 893 d` |

![Teesta Stream-Masked Seasonal δ18O](../maps/del18O_streams_seasonal.png)

### 5.3 Validation Against Sikkim Field Measurements (`2021–2023`)

To test true **dynamic model skill** cleanly, we evaluate `Stream + River` primarily on the **`172` sampling points that land directly on active modeled streams (`chanwidth > 0`)** (and also check **`377` samples snapped within `≤ 1.5 km`** of a channel), separating them from `251` off-channel headwater points (`< 25 km²`) where `d18Ochn` remains frozen at Day-0 `d18O_surface.map`:

| Compartment / Subset | Tracer | $n$ | Obs Mean (`‰`) | Sim Mean (`‰`) | Bias (`Sim−Obs`) | RMSE (`‰`) | Pearson $r$ | KGE |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **On-channel Streams (`chanwidth > 0`)** | $\delta^{18}\text{O}$ | `172` | `-10.31` | `-11.36` | `-1.05` | `2.50` | **`0.68`** | **`+0.67`** |
| **On-channel Streams (`chanwidth > 0`)** | $\delta^{2}\text{H}$ | `172` | `-68.57` | `-73.45` | `-4.88` | `19.17` | **`0.67`** | **`+0.67`** |
| *— Winter (DJF) / Spring (MAM)* | $\delta^{18}\text{O}$ | `10 / 57` | `-10.91 / -8.32` | `-12.67 / -9.12` | `-1.76 / -0.80` | `2.38 / 2.40` | `0.46 / 0.64` | `+0.36 / +0.58` |
| *— Monsoon (JJAS) / Post-monsoon (ON)* | $\delta^{18}\text{O}$ | `15 / 90` | `-11.21 / -11.35` | `-13.72 / -12.24` | `-2.51 / -0.89` | `3.00 / 2.49` | `0.04 / 0.57` | `-0.29 / +0.57` |
| **Snapped Streams (`≤ 1.5 km` to channel)** | $\delta^{18}\text{O}$ / $\delta^{2}\text{H}$ | `377` | `-9.70 / -64.02` | `-10.78 / -68.77` | `-1.08 / -4.75` | `2.63 / 20.12` | `0.68 / 0.67` | `+0.67 / +0.67` |
| **Groundwater + Hot Spring** (annual) | $\delta^{18}\text{O}$ / $\delta^{2}\text{H}$ | `18` | `-9.27 / -60.18` | `-7.31 / -42.25` | `+1.96 / +17.93` | `3.02 / 25.37` | `0.65 / 0.65` | `+0.58 / +0.52` |
| **Snow + Glacier** (annual `SWE > 5 mm`) | $\delta^{18}\text{O}$ / $\delta^{2}\text{H}$ | `27` | `-11.64 / -73.55` | `-7.15 / -38.10` | `+4.49 / +35.45` | `8.30 / 67.03` | `0.53 / 0.56` | `+0.01 / -0.02` |

* **What works well already (uncalibrated):** Dynamic streams match observations closely (`KGE = +0.67`), and the simulated **river elevation lapse (`-1.40 ‰/km`) matches the observed river lapse (`-1.37 ‰/km`)** almost identically, showing only a near-constant `-1.0 ‰` offset.
* **What diagnostics reveal (`1:1`, `d-excess`, residuals):** Simulated stream `d-excess` (`17.43 ± 0.56 ‰`) sits ~`+3.5 ‰` higher and much tighter than field samples (`13.91 ± 3.53 ‰`), and `Snow + Glacier` diverges above `4,000 m` (flat simulated band around `-8 to -5 ‰` where field snow drops to `-30 ‰`).

![1:1 Simulated vs Observed Isotope Correspondence](../maps/isotope_1to1_correspondence.png)

![Complementary Isotope Validation Diagnostics](../maps/isotope_alternative_diagnostics.png)

### 5.4 Four Concrete Priorities for Calibration

1. **Fix Deep Bedrock Water Loss (`leakance`):** Uniform `leakance = 0.05` across deep (`6 m`) SoilGrids profiles loses **`56.1 %`** (`11,828.6 mm`) of all precipitation through the bottom boundary, starving slow groundwater seepage (`0.53 mm`) and making rivers dry up too fast between storms (`median Q = 0.88 m³ s⁻¹` at Sevoke vs. `mean 272.9 m³ s⁻¹`). *Action:* Reduce `leakance` (`0.05 → ~0.001–0.01`), tune `chanparam` (`0.02–0.2`), and calibrate `Ksat.L3`.
2. **Fix High-Alpine Perennial Snow Growth (`SnowRainTemp`, `snowmeltCoeff`):** High-elevation snowpack grows continuously year after year (`354 → 584 → 775 → 916 → 1,104 mm`), reaching `SnowFrac = 43.99%` because cold high bands never melt completely. *Action:* Calibrate elevation-dependent melt coefficients and `SnowRainTemp` against satellite snow cover (e.g., MODIS).
3. **Improve High-Altitude Winter Snow Isotopes (`> 4,000 m`):** Zones 8–10 inherit the gentle shallow groundwater baseline (`-1.14 ‰/km`) instead of deep winter snowfall depletion, producing the `+4.49 ‰` Snow/Glacier bias and flat horizontal scatter in `Snow+Glacier`. *Action:* Incorporate stronger meteoric/winter isotope depletion in Zones 7–10 (`05_prepare_isotopes_and_configs.py`).
4. **Enable Gridded Age/fMelt Outputs & Joint Multi-Objective Calibration:** Once calibrated against observed Sevoke/Singtam/Chungthang daily hydrographs + `491` isotope samples, set `Rep_fMelt_* = 1` and `Rep_Age_* = 1` in `configTrck.ini` to map transit times spatially across the catchment.

---

## 6. Quick Glossary for First-Time Users

| Term / Parameter | Plain Meaning |
| :--- | :--- |
| **`Spin-up` (`2019–2020`)** | Initial warm-up years run and discarded so guessed starting soil moisture, snow, and isotopes flush out naturally. |
| **`VSMOW` & `‰`** | Standard reference ocean water scale (`Vienna Standard Mean Ocean Water`), reported in parts per thousand (`‰`, permil). |
| **`LMWL` & `d-excess`** | Local Meteoric Water Line (`δ²H = 8.22·δ¹⁸O + 20.71` in Sikkim); `d-excess = δ²H − 8·δ¹⁸O` measures evaporation enrichment away from equilibrium condensation. |
| **`Craig–Gordon Fractionation`** | Equation tracking how faster evaporation of light molecules (`¹⁶O`, `¹H`) makes leftover soil water progressively heavier (`¹⁸O`, `²H`). |
| **`Green–Ampt Infiltration`** | Physics formula computing how fast rainwater soaks into topsoil before excess water puddles and runs downhill. |
| **`Ksat`, `poros`, `theta_r`** | Soil hydraulic conductivity (drain speed), total pore space fraction, and permanently trapped moisture fraction. |
| **`Leakance` (`0–1`)** | Fraction of deep `L3` permeability allowed to drain straight out through fractured bedrock beneath the basin. |
| **`Kinematic Wave`** | Slope-driven overland/channel routing method solving flow depth and river discharge downstream step by step. |
| **`KGE` & `NSE`** | Kling–Gupta Efficiency & Nash–Sutcliffe Efficiency (`1.0` = perfect fit; `KGE > 0.5` indicates strong hydrological/tracer skill). |
| **`PCRaster` (`.map`, `ldd`)** | Gridded GIS raster format used natively by EcH₂O-iso, where `ldd.map` stores 1–9 flow-direction codes linking pixels downhill. |
