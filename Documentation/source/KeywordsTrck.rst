Configuration (tracking) file keywords
======================================


Options
^^^^^^^
.. list-table::
   :header-rows: 1
   :stub-columns: 0
   :widths: 30 70
   :align: left

   * - Keyword
     - Description
   * - water\_2H
     - Boolean switch to turn deuterium tracking on (1) or off (0)
   * - water\_18O
     - Boolean switch to turn oxygen-18 tracking on (1) or off (0)
   * - water\_Cl
     - Boolean switch to turn chloride tracking on (1) or off (0)
   * - water\_Age
     - Boolean switch to turn water age tracking on (1) or off (0)
   * - water\_frac
     - Boolean switch to turn evaporative fractionation (for :math:`^2H` and :math:`^{18}O` in the topsoil) on (1) or off (0)
   * - water\_fMelt
     - Boolean switch for snowmelt fraction
   * - water\_fGWlat
     - Boolean switch for tracking the fraction of water that once laterally flowed (gw in L1, L2 or L3)
   * - water\_fGWlat1
     - Boolean switch for tracking the fraction of water that once laterally flowed in L1
   * - water\_fGWlat2
     - Boolean switch for tracking the fraction of water that once laterally flowed in L2
   * - water\_fGWlat3
     - Boolean switch for tracking the fraction of water that once laterally flowed in L3
   * - water\_fGWseep
     - Boolean switch for tracking the stream water fraction that seeped from groundwater (L1, L2 or L3)
   * - water\_fGWseep1
     - Boolean switch for tracking the stream water fraction that seeped from L1
   * - water\_fGWseep2
     - Boolean switch for tracking the stream water fraction that seeped from L2
   * - water\_fGWseep3
     - Boolean switch for tracking the stream water fraction that seeped from L3

Toggle switches
^^^^^^^^^^^^^^^
.. list-table::
   :header-rows: 1
   :stub-columns: 0
   :widths: 30 70
   :align: left

   * - Keyword
     - Description
   * - Mixing_mode
     - Discretization of the tracer mass balance equation in a given compartment and subtimestep, i.e. the representative volumes and concentration used for :math:`C\frac{dV}{dt}+V\frac{dC}{dt}=QC_{in}-QC_{out}`. 0: uses :math:`C=C^{t+1}` & :math:`V= V^{t+1}`. 1: uses :math:`C=\frac{C^t+C^{t+1}}{2}` & :math:`V=\frac{1}{2}(V^t+Q_{in}+max(0,V^t-Q_{out}))`
   * - if ``water_frac`` = 1 
     -
   * - Fractionation\_surface\_relhum
     - Relative humidity in air space of soil pores. 0: fixed to 1; 1: follows Lee and Pielke (1992); 2: follows Soderberg et al. (2012)
   * - Fractionation_turbulent_factor
     - Choice of turbulent factor *n* in kinetic fractionation. 0: *n* =1; 1: *n* depends on soil water content, following Mathieu and Bariac (1996)
   * - Fractionation_kinetic_diffusion
     - Ratio of isotopologues' diffusivities (:math:`D_{^1H^2H ^{16}O}/D_{H_2 ^{16}O}` and :math:`D_{H_2 ^{18}O}/D_{H_2 ^{16}O}`). 0: follows Merlivat (1978); 1: follows Vogt (1976); 2: empirical model by Merlivat and Jouzel (1979) adapted by Haese et al. (2013)
   * - Signature_air_moisture
     - Isotopic signatures of ambient air moisture. 0: derived from the precipitation with equilibrium assmuption (Gat, 1995 + Gibson and Reid, 2014). 1: Read from dedicated input time series.


Two-pore domain
^^^^^^^^^^^^^^^
.. list-table:: optional map file must be placed in ``Maps_Folder``
   :header-rows: 1
   :stub-columns: 0
   :widths: 25 25 10 40
   :align: left

   * - Keyword
     - Type
     - Unit
     - Description
   * - water_two-pore_domain
     - boolean switch     
     - :math:`[-]`
     - Turns on (1) or off (0) two-pore domain conceptualization of subsurface water mixing (first two hydrological layers)
   * - MobileWater_Transition_Head
     - Map file name
     - meters of head
     - if water_two-pore_domain = 1, map of map of pressure head delimiting the two domains: mobile water and tightly-bound


Climate information for tracers
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
.. list-table:: Binary files must be placed in ``Clim_Maps_Folder``. Only necessary if the corresponding tracking switches (``water_2H``, ``water_18O`` and/or ``water_Cl``) are set to 1. 
   :header-rows: 1
   :stub-columns: 0
   :widths: 15 30 10 45
   :align: left

   * - Keyword
     - Type
     - Unit
     - Description
   * - d2H_precip
     - Binary climate file name
     - ‰
     - Deuterium signature of precipitation
   * - d18O_precip
     - Binary climate file name
     - ‰ 
     - Oxygen 18 signature of precipitation
   * - cCl_precip
     - Binary climate file name
     - :math:`mg\ L^{-1}`
     - Chloride concentration of precipitation

.. list-table:: if ``Irrigation_Input`` is set to 1
   :header-rows: 1
   :stub-columns: 0
   :widths: 15 30 10 45
   :align: left

   * - Keyword
     - Type
     - Unit
     - Description
   * - d2H_irrig
     - Binary climate file name
     - ‰
     - Deuterium signature of irrigation
   * - d18O_irrig
     - Binary climate file name
     - ‰ 
     - Oxygen 18 signature of irrigation
   * - cCl_irrig
     - Binary climate file name
     - :math:`mg\ L^{-1}`
     - Chloride concentration of irrigation

.. list-table:: if ``Signature_air_moisture`` is set to 1
   :header-rows: 1
   :stub-columns: 0
   :widths: 15 30 10 45
   :align: left

   * - Keyword
     - Type
     - Unit
     - Description
   * - d2H_air
     - Binary climate file name
     - ‰
     - Deuterium signature of ambient air mositure
   * - d18O_air
     - Binary climate file name
     - ‰ 
     - Oxygen 18 signature of ambient air moisture


Initial conditions for water tracers
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
.. list-table:: Files must be located in ``Maps_Folder``. Only necessary if the corresponding tracking switches ``water_``*trc* are set to 1, with *trc* being either *d2H*, *d18O*, *cCl*, *Age*, *fMelt*, *fGWlat*, *fGWlat1*, *fGWlat2*, *fGWlat3*, *fGWseep*, *fGWseep1*, *fGWseep2*, *fGWseep3*.
   :header-rows: 1
   :stub-columns: 0
   :widths: 15 20 30 35
   :align: left

   * - Keyword
     - Type
     - Unit
     - Description
   * - init\_\ *trc*\ _snowpack
     - Map file name
     - ‰, mg/L, or days
     - Initial snowpack signature
   * - init\_\ *trc*\ _surface
     - Map file name
     - ‰, mg/L, days or fraction
     - Initial surface (channel and ponding) signature
   * - init\_\ *trc*\ _soil1
     - Map file name
     - ‰, mg/L, days or fraction
     - Initial signature in hydrological layer 1
   * - init\_\ *trc*\ _soil2
     - Map file name
     - ‰, mg/L, days or fraction
     - Initial signature in hydrological layer 2
   * - init\_\ *trc*\ _soil3
     - Map file name
     - ‰, mg/L, days or fraction
     - Initial signature in hydrological layer 3


Simulation outputs: map report switches
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
.. list-table:: Only relevant if the corresponding tracking switches ``water_``*trc* are set to 1, with *trc* being either *d2H*, *d18O*, *cCl*, *Age*, *fMelt*, *fGWlat*, *fGWlat1*, *fGWlat2*, *fGWlat3*, *fGWseep*, *fGWseep1*, *fGWseep2*, *fGWseep3*.
   :header-rows: 1
   :stub-columns: 0
   :widths: 25 20 30 25
   :align: left

   * - Keyword
     - Unit
     - Description
     - File root
   * - Rep\_\ *trc*\ precip
     - ‰ or mg/L
     - Precipitation signature (climate input)
     - dH/dO/Cl + pcp
   * - Rep\_\ *trc*\ irrig
     - ‰ or mg/L
     - Irrigation signature (climate input)
     - dH/dO/Cl + irg
    * - Rep\_\ *trc*\ air
     - ‰
     - Ambient air moisture signature (calculated or climate input)
     - dH/dO + air
   * - Rep\_\ *trc*\ canopy
     - ‰, mg/L, or days
     - Signature of intercepted water storage of species :math:`k`
     - dH/dO/Cl/Age + Cs\ :math:`k`\_
   * - Rep\_\ *trc*\ canopy_sum
     - ‰, mg/L, or days
     - Signature of intercepted water storage, summed over species fractions
     - dH/dO/Cl/Age + cnp
   * - Rep\_\ *trc*\ snowpack
     - ‰, mg/L, or days
     - Snowpack signature
     - dH/dO/Cl/Age + snw
   * - Rep\_\ *trc*\ snowmelt
     - ‰, mg/L, or days
     - Snowmelt signature
     - dH/dO/Cl/Age + snwm
   * - Rep\_\ *trc*\ ponding
     - ‰, mg/L, days or fraction
     - Surface ponding signature
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + pnd
   * - Rep\_\ *trc*\ channel
     - ‰, mg/L, days or fraction
     - Stream water signature
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + chn
   * - Rep\_\ *trc*\ infilt
     - ‰, mg/L, days or fraction
     - Water signature of surface infiltration
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + inf
   * - Rep\_\ *trc*\ soil1
     - ‰, mg/L, days or fraction
     - Water signature in 1st hydrological layer
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + L1
   * - Rep\_\ *trc*\ soil2
     - ‰, mg/L, days or fraction
     - Water signature in 2nd hydrological layer
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + L2
   * - Rep\_\ *trc*\ soil3
     - ‰, mg/L, days or fraction
     - Water signature in 3rd hydrological layer
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + L3
   * - Rep\_\ *trc*\ soilUp
     - ‰, mg/L, days or fraction
     - Storage-weighted average water signature in 2 uppermost hydrological layers
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + Up
   * - Rep\_\ *trc*\ soilAv
     - ‰, mg/L, days or fraction
     - Storage-weighted average water signature in the subsurface layers
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + sAv
   * - Rep\_\ *trc*\ groundwater
     - ‰, mg/L, days or fraction
     - Signature of water above field capacity in subsurface layers (storage-weighted)
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + gw
   * - Rep\_\ *trc*\ watertable
     - ‰, mg/L, days or fraction
     - Signature of water in the shallowest layer with storage above field capacity
     - dH/dO/Cl/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + gwt
   * - Rep\_\ *trc*\ evapS
     - ‰, days or fraction
     - Signature of water directly evaporated from the soil under species :math:`k`
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + S\ :math:`k`\_
   * - Rep\_\ *trc*\ evapS_sum
     - ‰, days or fraction
     - Signature of water directly evaporated from the soil, averaged over species fractions (including bare soil)
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + eS
   * - Rep\_\ *trc*\ evapI
     - ‰, days or fraction
     - Signature of evaporated canopy interception in species :math:`k`
     - dH/dO/Age + I\ :math:`k`\_
   * - Rep\_\ *trc*\ evapI_sum
     - ‰, days or fraction
     - Signature of evaporated canopy interception, averaged over species fractions
     - dH/dO/Age + eI
   * - Rep\_\ *trc*\ evapT
     - ‰, days or fraction
     - Signature of root-uptaken water in species :math:`k`
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + T\ :math:`k`\_
   * - Rep\_\ *trc*\ evapT_sum
     - ‰, days or fraction
     - Signature of root-uptaken water, summed over species fractions
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + eT
   * - If *water_two-pore_domain* set to 1
     - 
     -
     - 
   * - Rep\_\ *trc*\ soil1_MobileWater
     - ‰, mg/L, days, or fraction
     - Signature of mobile water in 1st hydrological layer
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + MW1
   * - Rep\_\ *trc*\ soil2_MobileWater
     - ‰, mg/L, days, or fraction
     - Signature of mobile water in 2nd hydrological layer
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + MW2
   * - Rep\_\ *trc*\ soil1_TightlyBound
     - ‰, mg/L, days, or fraction
     - Signature of tightly-bound water in 1st hydrological layer
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + TB1
   * - Rep\_\ *trc*\ soil2_TightlyBound
     - ‰, mg/L, days, or fraction
     - Signature of tightly-bound water in 2nd hydrological layer
     - dH/dO/Age/fM/fGW/fGW1/fGW2/fGW3/fGWs/fGWs1/fGWs2/fGWs3 + TB2


Simulation outputs: time series report switches
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
.. list-table:: Written outputs file are time series tables at cells identified in ``TS_mask`` (see main configuration file). In the output files, the order of columns might differ from that of locations IDs specified in ``TS_mask``, please check the output files' header. Only relevant if the corresponding tracking switches ``water_``*trc* are set to 1, with *trc* being either *d2H*, *d18O*, *cCl*, *Age*, *fMelt*, *fGWlat*, *fGWlat1*, *fGWlat2*, *fGWlat3*, *fGWseep*, *fGWseep1*, *fGWseep2*, *fGWseep3*.
   :header-rows: 1
   :stub-columns: 0
   :widths: 25 20 30 25
   :align: left

   * - Keyword
     - Unit
     - Description
     - File name
   * - Ts\_\ *trc*\ precip
     - ‰, mg/L
     - Precipitation signature (climate input)
     - *trc*\ \_precip.tab
   * - Ts\_\ *trc*\ irrig
     - ‰, mg/L, or days
     - Irrigation signature (climate input)
     - *trc*\ \_irrig.tab
   * - Ts\_\ *trc*\ air
     - ‰
     - Ambient air moisture signature (calculated or climate input)
     - dH/dO + air
   * - Ts\_\ *trc*\ canopy
     - ‰, mg/L, or days
     - Signature of intercepted water storage of species :math:`k`
     - *trc*\ \_canopy\_\ :math:`k`\ .tab
   * - Ts\_\ *trc*\ canopy_sum
     - ‰, mg/L, or days
     - Signature of intercepted water storage, summed over species fractions
     - *trc*\ \_canopy.tab
   * - Ts\_\ *trc*\ snowpack
     - ‰, mg/L, or days
     - Snowpack signature
     - *trc*\ \_snowpack.tab
   * - Ts\_\ *trc*\ snowmelt
     - ‰, mg/L, or days
     - Snowmelt signature
     - *trc*\ \_snowmelt.tab
   * - Ts\_\ *trc*\ ponding
     - ‰, mg/L, days or fraction
     - Surface ponding signature
     - *trc*\ \_ponding.tab
   * - Ts\_\ *trc*\ channel
     - ‰, mg/L, days or fraction
     - Stream water signature
     - *trc*\ \_channel.tab
   * - Ts\_\ *trc*\ infilt
     - ‰, mg/L, days or fraction
     - Water signature of surface infiltration
     - *trc*\ \_infilt.tab
   * - Ts\_\ *trc*\ soil1
     - ‰, mg/L, days or fraction
     - Water signature in 1st hydrological layer
     - *trc*\ \_soilL1.tab
   * - Ts\_\ *trc*\ soil2
     - ‰, mg/L, days or fraction
     - Water signature in 2nd hydrological layer
     - *trc*\ \_soilL2.tab
   * - Ts\_\ *trc*\ soil3
     - ‰, mg/L, days or fraction
     - Water signature in 3rd hydrological layer
     - *trc*\ \_soilL3.tab
   * - Ts\_\ *trc*\ soilUp
     - ‰, mg/L, days or fraction
     - Storage-weighted average water signature in 2 uppermost hydrological layers
     - *trc*\ \_soilUp.tab
   * - Ts\_\ *trc*\ soilAv
     - ‰, mg/L, days or fraction
     - Storage-weighted average water signature in the subsurface layers
     - *trc*\ \_soilAv.tab
   * - Ts\_\ *trc*\ groundwater
     - ‰, mg/L, days or fraction
     - Signature of water above field capacity in subsurface layers (storage-weighted)
     - *trc*\ \_groundwater.tab
   * - Ts\_\ *trc*\ watertable
     - ‰, mg/L, days or fraction
     - Signature of water in the shallowest layer with storage above field capacity
     - *trc*\ \_watertable.tab
   * - Ts\_\ *trc*\ evapS
     - ‰, days or fraction
     - Signature of water directly evaporated from the soil under species :math:`k`
     - *trc*\ evapS\_\ :math:`k`\ .tab
   * - Ts\_\ *trc*\ evapS_sum
     - ‰ , days or fraction
     - Signature of water directly evaporated from the soil, averaged over species fractions (including bare soil)
     - *trc*\ \_evapS.tab
   * - Ts\_\ *trc*\ evapI.tab
     - ‰ or days
     - Signature of evaporated canopy interception in species :math:`k`
     - *trc*\ evapI\_\ :math:`k`\ .tab
   * - Ts\_\ *trc*\ evapI_sum
     - ‰ or days
     - Signature of evaporated canopy interception, averaged over species fractions
     - *trc*\ \_evapI.tab
   * - Ts\_\ *trc*\ evapT
     - ‰ , days or fraction
     - Signature of root-uptaken water in species :math:`k`
     - *trc*\ evapT\_\ :math:`k`\ .tab
   * - Ts\_\ *trc*\ evapT_sum
     - ‰ , days or fraction
     - Signature of root-uptaken water, summed over species fractions
     - *trc*\ \_evapT.tab
   * - If *water_two-pore_domain* set to 1
     - 
     -
     - 
   * - Ts\_\ *trc*\ soil1_MobileWater
     - ‰, mg/L, days or fraction
     - Signature of mobile water in 1st hydrological layer
     - *trc*\ \_MW1.tab
   * - Ts\_\ *trc*\ soil2_MobileWater
     - ‰, mg/L, days or fraction
     - Signature of mobile water in 2nd hydrological layer
     - *trc*\ \_MW2.tab
   * - Ts\_\ *trc*\ soil1_TightlyBound
     - ‰, mg/L, days or fraction
     - Signature of tightly-bound water in 1st hydrological layer
     - *trc*\ \_TB1.tab
   * - Ts\_\ *trc*\ soil2_TightlyBound
     - ‰, mg/L, days or fraction
     - Signature of tightly-bound water in 2nd hydrological layer
     - *trc*\ \_TB2.tab