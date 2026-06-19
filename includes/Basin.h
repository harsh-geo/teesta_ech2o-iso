/*******************************************************************************
 * Ech2o, a spatially-distributed, ecohydrologic simulator
 * Copyright (c) 2016 Marco Maneta <marco.maneta@umontana.edu>
 *
 *     This file is part of ech2o, a hydrologic model developed at the
 *     University of Montana.
 *
 *     Ech2o is free software: you can redistribute it and/or modify
 *     it under the terms of the GNU General Public License as published by
 *     the Free Software Foundation, either version 3 of the License, or
 *     (at your option) any later version.
 *
 *     Ech2o is distributed in the hope that it will be useful,
 *     but WITHOUT ANY WARRANTY; without even the implied warranty of
 *     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *     GNU General Public License for more details.
 *
 *     You should have received a copy of the GNU General Public License
 *     along with Ech2o.  If not, see <http://www.gnu.org/licenses/>.
 *
 * Contributors:
 *    Marco Maneta, Sylvain Kuppel
 *******************************************************************************/
/*
 * Basin.h
 *
 *  Created on: Oct 9, 2009
 *      Author: Marco Maneta
 *
 */

#ifndef BASIN_H_
#define BASIN_H_

#include "Atmosphere.h"
#include "ConstAndFuncs.h"
#include "Forest.h"
#include "Grid.h"
#include "InitConf.h"
#include "SortGrid.h"
#include "Tracking.h"

#include <omp.h>
#include <errno.h>

using namespace std;
class Forest;
class Tracking;
class Basin {

  /*Properties of the simulation*/

  UINT4 _NRows;
  UINT4 _NCols;
  REAL8 _dx;
  REAL8 _south,_west;
  REAL8 _nodata;

  //DEM map, which acts as the base map setting the geometry of the basin
  grid *_DEM;

  vectCells _vSortedGrid;

  Forest *fForest;

  /*Spatial properties of the basin*/
  grid *_porosity0; // Reference maximum volumetric water content (m3.m-3)
  // Layer-integrated maximum volumetric water content in L1, L2, and L3 (m3.m-3)
  grid *_porosityL1, *_porosityL2, *_porosityL3 ; // poros = poros0*exp(-z/kporos)
  grid *_kporos; // coefficient for exponential profile of porosity, in m
  grid *_Ksat0; // Reference saturated hydraulic conductivity in m s-1
  // Layer-integrated saturated hydraulic conductivity in L1, L2, and L3 (m.s-1)
  grid *_KsatL1, *_KsatL2, *_KsatL3 ; // Horizontal saturated hydraulic conductivities (m s-1)
  grid *_kKsat; // coefficient for exponential profile of Ksat, in m
  grid *_KvKsL1, *_KvKsL2,*_KvKsL3 ; //vertical to horiontal Ks anisotropy ratio
  grid *_bedrock_leak; // Fraction of _KsatL3*KvKsL3 for deep drainage / leakage (0-1)
  grid *_random_roughness; //terrain roughness to calculate aerodynamic resistance (m)
  grid *_theta_rL1, *_theta_rL2, *_theta_rL3; //residual soil moisture volumetric in each layer (initially the same for all layers, corrected in case theta_rL* > porosityL*).
  grid *_psi_aeL1, *_psi_aeL2, *_psi_aeL3; // soil air entry pressure in m
  grid *_BClambdaL1, *_BClambdaL2, *_BClambdaL3; //Brooks and Corey lambda parameter
  grid *_soildepth; //soil depth m
  grid *_depth_layer1; //depth of layer 1. 0.1 m by default
  grid *_depth_layer2; //depth of layer 2. Depth of layer 3 is calculated form depth
  //grid *_Kroot; // exponential root profile shape (m-1)
  //grid *_rootfrac1; //fraction of roots in soil layer 1
  //grid *_rootfrac2; //fraction of roots in soil layer 2. For layer three it is calculated from layer 1 and 2
  grid *_Zroot95 ;
  grid *_ProotzoneL1, *_ProotzoneL2, *_ProotzoneL3;

  grid *_fieldcapL1, *_fieldcapL2, *_fieldcapL3; //field capacity layer 1 (volumetric)
  grid *_paramWc; //empirical parameter in water efficiency function for GPP calculation (see Landsberg and Waring, 1997 or TRIPLEX paper)
  grid *_paramWp; ////empirical parameter in water efficiency function for GPP calculation (see Landsberg and Waring, 1997 or TRIPLEX paper)
  grid *_meltCoeff; //snowmelt coefficient m s-1 C-1
  grid *_channelwidth; //width of channel in m. 0 if no channel
  grid *_chGW1param; //subsurface to channel water transfer parameter [dimensionless]
  grid *_chGW2param; //subsurface to channel water transfer parameter [dimensionless]
  grid *_chGW3param; //subsurface to channel water transfer parameter [dimensionless]
  grid *_Manningn; //manning's n

  grid *_ldd; //local drain direction (steepest 8 neighbor algorithm)
  grid *_catcharea; //catchment area (m2)
  grid *_slope; //slope in mm-1


  grid *_dampdepth; // soil depth at which there is no diurnal temperature variation
  grid *_Temp_d; //temperature at damping depth

  /*State variables*/

  grid *_albedo; //surface albedo, no units
  grid *_emiss_surf; //emissivity of surface, no units
  grid *_soil_dry_heatcap; //dry soil heat capacity Jm-3C-1
  grid *_soil_dry_thermcond; //dry soil thermal conductivity Wm-1C-1
  grid *_snow; //snow water equivalent in m
  grid *_ponding; // non-channel water ponding on the soil surface in m
  grid *_Schannel; // channel storage in m
  grid *_infilt_cap; //infilt capacity m s-1
  grid *_IsSaturated; // Saturated locations
  grid *_IsSnow; // Snow-covered pixels
  grid *_soilmoist1; // average volumetric soil moisture over layer 1 or over entire soil profile
  grid *_porerelhum1; // average relative humidity in the iar of soil pores (layer 1)
  grid *_soilmoist2; //average volumetric soil moisture of the second soil layer
  grid *_soilmoist3; //average volumetric soil moisture of the bottom soil layer
  grid *_soilmoist_12; //average volumetric soil moisture of the two upper layers
  grid *_soilmoist_av; //average volumetric soil moisture of the entire soil profile
  grid *_SoilWaterDepth; //soil moisture depth (m) for entire soil profile
  grid *_SoilWaterDepthL1; //soil moisture depth (m) for the first layer
  grid *_SoilWaterDepthL2; //soil moisture depth (m) for the second layer
  grid *_SoilWaterDepthL3; //soil moisture depth (m) non-gravitational in the third layer
  grid *_WaterTableDepth; //reconstructed WTD (ignoring, blending perched aquifers) - m
  grid *_WaterTableDepth_p; //reconstructed WTD (including perched aquifers) - m
  grid *_WaterTableDepth_L1; //reconstructed WTD in L1 - m
  grid *_WaterTableDepth_L2; //reconstructed WTD in L2 - m
  grid *_WaterTableDepth_L3; //reconstructed WTD in L3 - m
  // grid *_WaterTableDepth_int; //reconstructed WTD (ignoring perched aquifers)
  // grid *_WaterTableDepth2_int; //reconstructed WTD (including perched aquifers)
  grid *_SoilSatDeficit; //soil saturation deficit (1 full deficit - 0 saturation)

  grid *_Evaporation; //actual evaporation and transpiration in m s-1
  grid *_EvaporationS_all; //actual soil evaporation in m s-1
  grid *_EvaporationI_all; //actual evaporation from summed vegetation in m s-1
  grid *_Transpiration_all; //transpiration from canopy in m s-1
  grid *_Leakage; //water flux down the bottom of the profile (out of the domain) m.s-1

  grid *_CanopyStorage; //current water stored in the canopy (m)
  grid *_GravityWater; //current water stored in the soil beyond field capacity (m) (percolation or water traveling in the vadose zone)
  //grid *_ponding_old; //water stored at the surface (not channel) at the beginning of the time step (0 if not channel, m)
  //grid *_Schannel_old; //water stored in the channel at the beginning of the time step (0 if not channel, m)
  grid *_GrndWater; //water stored in the gw system at the end of the time step (m)
  grid *_GrndWater2; //water stored along the continuum gw system from the surface (e.g. perched aquifers, m)
  grid *_GW1upstreamBC; //L1 gw flux upstream boundary condition (m2.s-1)
  grid *_GW2upstreamBC; //L2 gw flux upstream boundary condition (m2.s-1)
  grid *_GW3upstreamBC; //L3 gw flux upstream boundary condition (m2.s-1)

  grid *_netrad_srf; // Surface-level net radiation for the soil surface Wm-2
  grid *_netrad_veg; // canopy-level net radiation summed at the top of the canopy Wm-2
  grid *_netrad_tot; // Summed net radiation over the surface-vegetation continuum Wm-2
  grid *_latheat_srf; // surface-level latent heat flux into the atmosphere Wm-2
  grid *_latheat_veg; // canopy-level (summed) latent heat flux into the atmosphere Wm-2
  grid *_latheat_tot; // Total latent heet from the surface-vegetation continuum Wm-2
  grid *_sensheat_srf; // surface-level sensible heat into the atmosphere Wm-2
  grid *_sensheat_veg; // canopy-level (summed) sensible heat into the atmosphere Wm-2
  grid *_sensheat_tot; // Total sensible heat from the surface-vegetation continuum Wm-2
  grid *_grndheat; //ground heat flux Wm-2
  grid *_snwheat; //snow heat flux Wm-2
  grid *_Temp_s; //temperature of the surface in dg C
  grid *_Temp_s_old; //temperature of the surface in dg C in the previous time step

  grid *_Disch_old;// streamflow out of each channel cell at the beginning of hte time step (m3 s-1)
  grid *_Disch_upstreamBC; //upstream boundary condition (m3s-1)
  //vector containing water output for each cell with no drainage (ldd value of 5). The vectCell structure contains the row and col
  vectCells _OvlndOutput; //of the cell with no output and the area draining to that cell m3s-1
  //vector containing water output for each cell with no drainage (ldd value of 5). The vectCell structure contains the row and col
  vectCells _Gw1trOutput, _Gw2trOutput, _Gw3trOutput; //of the cell with no output and the area draining to that cell m3s-1 ???

  // ---------------------------------------------------------------------------------------
  // Head and moisture defining tightly-bound -> mobile transition
  grid *_psi_MW ; // pressure in meters of head (1 m = 9804.139432 Pa)
  grid *_moist_MW1, *_moist_MW2 ;
  // Mobile water water fractions
  grid *_fracMW1; // of _soilmoist1
  grid *_fracMW2; // of _soilmoist2
  grid *_fracMW12; // average over 2 upper layers

  // -- Additional fluxes --------------------------------------------------------
  // Vertical (intra-cell) fluxes downwards
  grid *_FluxThroughfall; // thoughfall (both liquid and snow) -> m s-1
  grid *_FluxSnowmelt; // snowpack to surface -> m s-1
  grid *_FluxInfilt; // timestep-cumulated infiltration from first layer -> m s-1
  grid *_FluxPercolL2; // timestep-cumulated percolation L1 to L2 -> m s-1
  grid *_FluxPercolL3; // timestep-cumulated percolation L2 to L3 -> m s-1
  grid *_FluxRecharge; // timstep-cumulated recharge to L3's GW -> m s-1
  // (for tracking/mixing only)
  grid *_FluxCnptoSrf; // canopy/sky to surface -> m s-1
  grid *_FluxCnptoSnow; // canopy/sky to snowpack -> m s-1
  grid *_FluxSrftoL1; // infiltration from first layer (changes twice during time step) -> m s-1
  grid *_FluxL1toL2; // percolation L1 to L2 -> m s-1
  grid *_FluxL2toL3; // percolation L2 to L3 -> m s-1
  // Vertical (intra-cell) fluxes upwards
  grid *_FluxExfilt; // first layer to surface (return flow) -> m s-1
  grid *_FluxL2toL1; // capillary + return flow, L2 to L1 -> m s-1
  grid *_FluxL3toL2; // capillary + return flow, L2 to L3 -> m s-1
  grid *_FluxTranspiL1; // Transpiration withdrawal from L1 -> m s-1
  grid *_FluxTranspiL2; // Transpiration withdrawal from L2 -> m s-1
  grid *_FluxTranspiL3; // Transpiration withdrawal from L3 -> m s-1
  // Other intra-cell fluxes
  grid *_FluxGW1toChn; // groundwater seepage from L1 to channel -> m s-1
  grid *_FluxGW2toChn; // groundwater seepage from L2 to channel -> m s-1
  grid *_FluxGW3toChn; // groundwater seepage from L3 to channel -> m s-1
  grid *_FluxSrftoChn; // overland flow to channel -> m s-1
  // Lateral (inter-cell), for report only
  grid *_FluxLattoChn; //Channel input
  grid *_FluxLattoSrf; //Lateral overland input
  grid *_FluxLattoGW1; //Lateral GW input in L1
  grid *_FluxLattoGW2; //Lateral GW input in L2
  grid *_FluxLattoGW3; //Lateral GW input in L3
  grid *_FluxChntoLat; //Lateral stream output (m)
  grid *_FluxSrftoLat; //Lateral overland output
  grid *_FluxGW1toLat; //Lateral overland output from L1
  grid *_FluxGW2toLat; //Lateral overland output from L2
  grid *_FluxGW3toLat; //Lateral overland output from L3

  // Cumulated fluxes, in meters, for map report only
  grid *_AccInfilt; // Infiltration from surface to first layer
  grid *_AccExfilt; // Exfiltration from first layer to surface
  grid *_AccPercolL2; // timestep-cumulated percolation L1 to L2
  grid *_AccL2toL1; // capillary + return flow, L2 to L1
  grid *_AccPercolL3; // timestep-cumulated percolation L2 to L3
  grid *_AccL3toL2; // capillary + return flow, L2 to L3
  grid *_AccRecharge; // timstep-cumulated recharge to GW
  grid *_AccLeakage; // timstep-cumulated deep drainage out of the system
  grid *_AccLattoChn; //Channel input
  grid *_AccLattoSrf; //Lateral overland input
  grid *_AccLattoGW1; //Lateral GW input L1
  grid *_AccLattoGW2; //Lateral GW input L2
  grid *_AccLattoGW3; //Lateral GW input L3
  grid *_AccChntoLat; //Lateral overland output
  grid *_AccSrftoLat; //Lateral overland output
  grid *_AccGW1toLat; //Lateral groundwater output L1
  grid *_AccGW2toLat; //Lateral groundwater output L2
  grid *_AccGW3toLat; //Lateral groundwater output L3
  grid *_AccGW1toChn; //Groundwater seepage L1 to channel
  grid *_AccGW2toChn; //Groundwater seepage L2 to channel
  grid *_AccGW3toChn; //Groundwater seepage L3 to channel
  grid *_AccSrftoChn; //Overland to channel
  grid *_AccEvaporationI; // Evaporated interception
  grid *_AccEvaporationS; // Soil evaporation
  grid *_AccEvaporationT; // Transpiration
  grid *_AccTranspiL1; // Transpiration withdrawal from L1
  grid *_AccTranspiL2; // Transpiration withdrawal from L2
  grid *_AccTranspiL3; // Transpiration withdrawal from L3
    // --------------------------------------------------------------------------------------

  // Vegetation-summed vegetation state
  grid *_GPP_all; // gross primary production in gC m-2
  grid *_NPP_all; // net primary production in gC m-2
  grid *_RootMass_all; // root biomass (gC m-2)
  grid *_StemMass_all; // stem biomass (gC m-2)
  grid *_LeafMass_all;  // leaf biomass (gC m-2)
  grid *_RootAlloc_all; // biomass allocation to roots (gC m-2)
  grid *_StemAlloc_all; // biomass allocation to trunk (gC m-2)
  grid *_LeafAlloc_all; // biomass allocation to leaf (gC m-2)
  grid *_RootDecay_all; // root biomass loss (gC m-2)
  grid *_LeafFall_all; // leaf biomass loss (gC m-2)
  // --------------------------------------------------------------------------------------

  vectCells SortGridLDD();

  void CheckMaps(Control &ctrl);
  // Check maps mainly to make sure no nodata values are in the domain.
     // Also sets slope to MIN_SLOPE for pixels with 0 slope.

  int CalcCatchArea();
  int CalcKsatLayers(Control &ctrl);
  int CalcPorosLayers(Control &ctrl);
  int CalcFieldCapacity();
  int CalcWiltingPoint();
  int CalcInitialStreamStorage(Control &ctrl);
  int CalcInitialVegetationState();
  int CalcRootDistrib(Control &ctrl);
  int CalcTPDMoisture(Control &ctrl);

  double NetRad(Atmosphere &atm, const double &Ts, REAL8 Kbeers, REAL8 lai,
		REAL8 ec, REAL8 Tc, int row, int col);
  double LatHeat(Atmosphere &atm, double beta, double ra, double rs,
		 double rc, const double &Ts, int row, int col);
  double SensHeat(Atmosphere &atm, double ra, const double &Ts, int row,
		  int col);
  double GrndHeat(Atmosphere &atm, Control &ctrl, const double &theta,
		  const double &Ts, const double &Td, int row, int col);
  double SnowHeat(Atmosphere &atm, Control &ctrl, const double &Ts, int row,
		  int col);
  double MeltHeat(Atmosphere &atm, Control &ctrl, const double &Ts,
		  const double &swe, const double &M, int row, int col);
  double RainHeat(Atmosphere &atm, double R, int row, int col);
  double SnowOutput(Atmosphere &atm, Control &ctrl, Tracking &trck,
		    const double &meltheat, int row, int col);

  REAL8 CalcAerodynResist(REAL8 u_za, REAL8 z_a, REAL8 z_0u, REAL8 z_du,
			  REAL8 z_0o, REAL8 z_do, REAL8 Ht, REAL8 LAI, REAL8 Ts, REAL8 Ta,
			  INT4 option, bool surface);
  REAL8 CalcSoilResist(double &theta, int row, int col, UINT4 option);

  //Hydrologic processes

  void Infilt_GreenAmpt(Control &ctrl, double &f, double &F, double &theta, double &theta2,
			double &theta3, double &pond, double &gw1, double &gw2, double &gw3, double dt, int r, int c, int step);
  void SoilWaterRedistribution(Control &ctrl, const double &F, double &theta1,
			       double &theta2, double &theta3, double &pond,
             double &gw1, double &gw2, double &gw3, double &leak, double dt,
			       int r, int c);
  void Infilt_Richards(Control &ctrl, double &f, double &F, double &theta1,
		       double &theta2, double &theta3, double &leak, double &pond, double &percolat,
		       double dt, int r, int c, int flowdir);
  int SolveSurfaceEnergyBalance(Atmosphere &atm, Control &ctrl, Tracking &trck,
				REAL8 ra,	REAL8 rs, REAL8 rc, REAL8 Kbeers, REAL8 lai, REAL8 emis_can,
				REAL8 Temp_can, REAL8 &nrad, REAL8 &latheat, REAL8 &sensheat,
				REAL8 &grndheat, REAL8 &snowheat, REAL8 &meltheat, REAL8 &Tsold,
				REAL8 &etp, REAL8 &pond, REAL8 &theta, REAL8 &Ts1, REAL8 &Tdold, REAL8 &RHpores,
				REAL8 p, UINT4 r, UINT4 c, UINT4 s);

  //This functions updates soil moisture by solving the local soil water balance
  void SoilEvapotranspiration(REAL8 LE, //input latent heat
			      REAL8 Ts, //input surface temperature
			      REAL8 lambda, //input the latent heat (either latent heat of vaporization or of sublimation)
			      REAL8 rs, // input the potential exfiltration capacity
			      REAL8 &etp, //output updated evapotranspiration
			      REAL8 &theta, //output updated soil moisture
			      REAL8 dt, //time step
			      UINT4 r, UINT4 c);

  REAL8 ExfiltrationCapacity(REAL8 theta, //soil moisture
			     REAL8 dt, UINT4 r, UINT4 c);

  void CalcSoilMoistureProfile(Atmosphere &atm, Control &ctrl, REAL8 theta,
			       UINT4 row, UINT4 col);

  void KinematicWave(REAL8 &Qk1,  REAL8 &S,   REAL8 &Qij1,  REAL8 &qall,  REAL8 dt, UINT4 r, UINT4 c);

  /*	//This function updates _psi with the soil tension corresponding to the current soil moisture status
	void UpdateSoilWaterPotential() {
	int r, c;
	double S;
        #pragma omp parallel for\
	default(none) private(r,c,S)
	for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
	r = _vSortedGrid.cells[j].row;
	c = _vSortedGrid.cells[j].col;
	S = (_soilmoist1->matrix[r][c] - _theta_r->matrix[r][c])
	/ (_porosity->matrix[r][c] - _theta_r->matrix[r][c]);

	_psi->matrix[r][c] = fabs(_psi_ae->matrix[r][c])
	/ pow(S, _BClambda->matrix[r][c]);
	}
	}*/

public:

  //Constructors
  Basin();
  Basin(Control &ctrl);

  //dtor
  ~Basin();

  int UpdateSnowPack(Atmosphere &atm, Control &ctrl);

  int SolveCanopyFluxes(Atmosphere &atm, Control &ctrl, Tracking &trck);
  int SolveSurfaceFluxes(Atmosphere &atm, Control &ctrl, Tracking &trck);
  int CalculateGrowForest(const Atmosphere &atm, const Control &ctrl);

  //int DailySurfaceRouting(Atmosphere &atm, Control &ctrl);
  int LateralRouting(Atmosphere &atm, Control &ctrl, Tracking &trck);
  int CalculateGrndWaterVol();
  int CalculateWaterTableDepth(Control &ctrl);
  int CalculateWaterTableDepth_layer(Control &ctrl, int layer);

  int CalcFracMobileWater();

  int AdvanceVegForcing(Control &ctrl);

  //Getters

  REAL8 getCellSize() const {
    return _dx;
  }

  UINT4 getNumRows() const {
    return _NRows;
  }

  UINT4 getNumCols() const {
    return _NCols;
  }

  REAL8 getSouthCoord() const {
    return _south;
  }

  REAL8 getWestCoord() const {
    return _west;
  }

  REAL8 getModelnodata() const {
    return _nodata;
  }

  const vectCells &getSortedGrid() const {
    return _vSortedGrid;
  }

  const vectCells *getOvlndOutput() const {
    return &_OvlndOutput;
  }

  const vectCells *getGw1trOutput() const {
    return &_Gw1trOutput;
  }
  const vectCells *getGw2trOutput() const {
    return &_Gw2trOutput;
  }
  const vectCells *getGw3trOutput() const {
    return &_Gw3trOutput;
  }


  grid *getDEM() const {
    return _DEM;
  }
  grid *getSoilDepth() const {
    return _soildepth;
  }
  grid *getSoilDepth1() const {
    return _depth_layer1;
  }
  grid *getSoilDepth2() const {
    return _depth_layer2;
  }

  grid *getNetRad_srf() const {
    return _netrad_srf;
  }

  grid *getNetRad_veg() const {
    return _netrad_veg;
  }

  grid *getNetRad_tot() const {
    return _netrad_tot;
  }

  grid *getLatheat_srf() const {
    return _latheat_srf;
  }

  grid *getLatheat_veg() const {
    return _latheat_veg;
  }

  grid *getLatheat_tot() const {
    return _latheat_tot;
  }

  grid *getSensHeat_srf() const {
    return _sensheat_srf;
  }

  grid *getSensHeat_veg() const {
    return _sensheat_veg;
  }

  grid *getSensHeat_tot() const {
    return _sensheat_tot;
  }

  grid *getGrndHeat() const {
    return _grndheat;
  }

  grid *getSnwHeat() const {
    return _snwheat;
  }

  grid *getSoilTemp() const {
    //return _Temp_s;
    return _Temp_d;
  }

  grid *getSkinTemp() const {
    return _Temp_s;
  }

  grid *getCanopyStorage() const {
    return _CanopyStorage;
  }
  grid *getSnowWaterEquiv() const {
    return _snow;
  }

  grid *getPondingWater() const {
    return _ponding ;
  }
  grid *getChannelWater() const {
    return _Schannel;
  }
  /* grid *getPondingWater_old() const { */
  /*    return _ponding_old; */
  /* } */
  /* grid *getChannelWater_old() const { */
  /*   return _Schannel_old; */
  /* } */

  grid *getStreamflow() const {
    return _Disch_old;
  }
  grid *getSatArea() const {
    return _IsSaturated;
  }
  grid *getSnowArea() const {
    return _IsSnow;
  }
  grid *getSoilMoist1() const {
    return _soilmoist1;
  }
  grid *getPoreRelHum1() const {
    return _porerelhum1;
  }
  grid *getSoilMoist2() const {
    return _soilmoist2;
  }
  grid *getSoilMoist3() const {
    return _soilmoist3;
  }

  grid *getSoilMoist_av() const {

    double depth;
    double d1, d2, d3;
    int r, c;
#pragma omp parallel for			\
  default(none) private(r,c,depth, d1, d2, d3)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      depth = _soildepth->matrix[r][c];
      d1 = _depth_layer1->matrix[r][c];
      d2 = _depth_layer2->matrix[r][c];
      d3 = depth - d1 - d2;
      _soilmoist_av->matrix[r][c] = (_soilmoist1->matrix[r][c] * d1
				     + _soilmoist2->matrix[r][c] * d2
				     + _soilmoist3->matrix[r][c] * d3) / depth;
    }

    return _soilmoist_av;
  }

  grid *getSoilMoist_12() const {

    double d1, d2;
    int r, c;
#pragma omp parallel for			\
  default(none) private(r,c, d1, d2)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      d1 = _depth_layer1->matrix[r][c];
      d2 = _depth_layer2->matrix[r][c];
      _soilmoist_12->matrix[r][c] = (_soilmoist1->matrix[r][c] * d1
				     + _soilmoist2->matrix[r][c] * d2) / (d1+d2);
    }

    return _soilmoist_12;
  }

  // --- Two-domain stuff ------------------------------------
  grid *getMoistureMW1() const {
    return _moist_MW1;
  }
  grid *getMoistureMW2() const {
    return _moist_MW2;
  }
  grid *getFracMW1() const {
    return _fracMW1;
  }
  grid *getFracMW2() const {
    return _fracMW2;
  }
  grid *getFracMW12() const {

    double d1, d2;
    int r, c;
#pragma omp parallel for			\
  default(none) private(r,c, d1, d2)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      d1 = _depth_layer1->matrix[r][c];
      d2 = _depth_layer2->matrix[r][c];
      _fracMW12->matrix[r][c] = (_fracMW1->matrix[r][c]*d1 + _fracMW2->matrix[r][c]*d2) / (d1+d2);
    }

    return _fracMW12;
  }
  // ----------------------------------------------------------


  grid *getSoilWaterDepth() const {
    int r, c;
    double depth;
    double d1, d2, d3;
#pragma omp parallel for			\
  default(none) private(r,c,depth, d1, d2, d3)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      depth = _soildepth->matrix[r][c];
      d1 = _depth_layer1->matrix[r][c];
      d2 = _depth_layer2->matrix[r][c];
      d3 = depth - d1 - d2;
      _SoilWaterDepth->matrix[r][c] = (_soilmoist1->matrix[r][c] * d1
				       + _soilmoist2->matrix[r][c] * d2
				       + _soilmoist3->matrix[r][c] * d3);
    }

    return _SoilWaterDepth;
  }

  grid *getSoilWaterDepthL1() const {
    int r, c;
#pragma omp parallel for			\
  default(none) private(r,c)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      _SoilWaterDepthL1->matrix[r][c] = _soilmoist1->matrix[r][c] * _depth_layer1->matrix[r][c];
    }
    return _SoilWaterDepthL1;
  }

  grid *getSoilWaterDepthL2() const {
    int r, c;
#pragma omp parallel for			\
  default(none) private(r,c)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      _SoilWaterDepthL2->matrix[r][c] = _soilmoist2->matrix[r][c] * _depth_layer2->matrix[r][c];
    }
    return _SoilWaterDepthL2;
  }

  grid *getSoilWaterDepthL3() const {
    int r, c;
    double d3;
#pragma omp parallel for			\
  default(none) private(r,c, d3)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      //fc3 = _fieldcapL3->matrix[r][c];
      d3 = _soildepth->matrix[r][c]-_depth_layer1->matrix[r][c]-_depth_layer2->matrix[r][c];
      //_SoilWaterDepthL3->matrix[r][c] = min<double>(_soilmoist3->matrix[r][c],fc3) * d3;
      _SoilWaterDepthL3->matrix[r][c] = _soilmoist3->matrix[r][c] * d3;
    }
    return _SoilWaterDepthL3;
  }


  grid *getInitGroundwater() const {
    int r, c;
    double fc1, fc2, fc3, d3;
#pragma omp parallel for			\
  default(none) private(r,c, fc1, fc2, fc3, d3)
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      fc1 = _fieldcapL1->matrix[r][c];
      fc2 = _fieldcapL2->matrix[r][c];
      fc3 = _fieldcapL3->matrix[r][c];
      d3 = _soildepth->matrix[r][c] - _depth_layer1->matrix[r][c] - _depth_layer2->matrix[r][c];
      _GrndWater->matrix[r][c] = \
	max<double>(0,_soilmoist1->matrix[r][c] - fc1) * _depth_layer1->matrix[r][c] +
	max<double>(0,_soilmoist2->matrix[r][c] - fc2) * _depth_layer2->matrix[r][c] +
	max<double>(0,_soilmoist3->matrix[r][c] - fc3) * d3;
    }
    return _GrndWater;
  }

      /*
  grid *getWaterTableDepth(Control &ctrl) const {

      int r, c;
      double theta, eta1, eta2, eta3, fc1, fc2, fc3 ;
      double d, d1, d2;
      double step, area, denom, th_r, phi0, kphi;
      #pragma omp parallel for			   \
      default(none) private(r, c, fc1, fc2, fc3,			\
      theta, eta1, eta2, eta3, d, d1, d2,	\
      step, area, denom, th_r, phi0, kphi) \
      shared(ctrl)
      for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      fc3 = _fieldcapL3->matrix[r][c];
      eta1 = _porosityL1->matrix[r][c];
      eta2 = _porosityL2->matrix[r][c];
      eta3 = _porosityL3->matrix[r][c];
      d = _soildepth->matrix[r][c];
      // If the theta3 is not above field cap, then no water table within the profile
      if(fc3 - _soilmoist3->matrix[r][c] > 0)
      _WaterTableDepth->matrix[r][c] = d ;
      else{ // Calculate taking into account the variable porosity along depth
      // with approximated integral of the "local" hGW (1000 steps)
      d1 = _depth_layer1->matrix[r][c];
      d2 = _depth_layer2->matrix[r][c];
      denom = 1 - powl(_psi_ae->matrix[r][c]/3.36,1/_BClambda->matrix[r][c]);
      phi0 = _porosity0->matrix[r][c];
      kphi = _kporos->matrix[r][c];
      area = 0.0;  // signed area
      // If theta3 below porosity, water table within third layer
      if(fabs(eta3 - _soilmoist3->matrix[r][c]) > RNDOFFERR) {
      theta = _soilmoist3->matrix[r][c];
      if(ctrl.sw_expPoros){
      th_r = _theta_rL3->matrix[r][c];
      step = (d - d1 - d2) / 1000;  // width of each small rectangle
      // intregal approximation
      for (int i = 0; i < 1000; i ++)
      area += step/(1-(th_r/phi0)*expl((d1+d2+(i+0.5)*step)/kphi));
      // sum up each small rectangle
      _WaterTableDepth->matrix[r][c] =  area*(1-theta/eta3)/denom;
      } else
      _WaterTableDepth->matrix[r][c] =
      d1 + d2 + (d-d1-d2)*(eta3 - theta)/(eta3 - fc3);
      // If layer 3 saturated...
      } else{
      // If theta2 below porosity, water table within third layer
      if(fabs(eta2 - _soilmoist2->matrix[r][c]) > RNDOFFERR) {
      fc2 = _fieldcapL2->matrix[r][c];
      theta = _soilmoist2->matrix[r][c];
      if(ctrl.sw_expPoros){
      th_r = _theta_rL2->matrix[r][c];
      step = d2 / 1000;  // width of each small rectangle
      // intregal approximation
      for (int i = 0; i < 1000; i ++)
      area += step/(1-(th_r/phi0)*expl((d1+(i+0.5)*step)/kphi));
      // sum up each small rectangle
      _WaterTableDepth->matrix[r][c] = area*(1-theta/eta2)/denom;
      } else
      _WaterTableDepth->matrix[r][c] = d1 + d2*(eta2 - theta)/(eta2 - fc2);
      // If layer 2 saturated, water table within first layer
      } else {
      fc1 = _fieldcapL1->matrix[r][c];
      theta = _soilmoist1->matrix[r][c];
      if(ctrl.sw_expPoros){
      th_r = _theta_rL1->matrix[r][c];
      step = d1 / 1000;  // width of each small rectangle
      // intregal approximation
      for (int i = 0; i < 1000; i ++)
      area += step/(1-(th_r/phi0)*expl(((i+0.5)*step)/kphi));
      // sum up each small rectangle
      _WaterTableDepth->matrix[r][c] = area*(1-theta/eta1)/denom;
      } else
      _WaterTableDepth->matrix[r][c] = d1*(eta1 - theta)/(eta1 - fc1);
      }
      }
      }
      }
    return _WaterTableDepth;
    }*/

  grid * getSaturationDeficit() const {

    int r, c;
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;
      _SoilSatDeficit->matrix[r][c] = 1 - ((_soilmoist1->matrix[r][c] - _theta_rL1->matrix[r][c])
					   / (_porosityL1->matrix[r][c] - _theta_rL1->matrix[r][c]));
    }

    return _SoilSatDeficit;

  }

  /*	grid *getSoilWaterPotential() {
	if (!_depth_layer1) //if we are using the lumped soil hydrology, update the soil water potential
	UpdateSoilWaterPotential();

	return _psi;
	}

  grid *getInfiltCap() const {
    return _infilt_cap;
  }*/
	
  //grid *getRootFrac1() const {
  //	return _rootfrac1;
  //}
  //grid *getRootFrac2() const {
  //	return _rootfrac2;
  //}
  grid *getZroot95() const {
    return _Zroot95;
  }
  grid *getProotzoneL1() const {
    return _ProotzoneL1;
  }
  grid *getProotzoneL2() const {
    return _ProotzoneL2;
  }
  grid *getProotzoneL3() const {
    return _ProotzoneL3;
  }

  grid *getParamWc() const {
    return _paramWc;
  }

  grid *getParamWp() const {
    return _paramWp;
  }

  grid *getPorosityL1() const {
    return _porosityL1;
  }
  grid *getPorosityL2() const {
    return _porosityL2;
  }
  grid *getPorosityL3() const {
    return _porosityL3;
  }
  grid *getSoilMoistR1() const {
    return _theta_rL1;
  }
  grid *getSoilMoistR2() const {
    return _theta_rL2;
  }
  grid *getSoilMoistR3() const {
    return _theta_rL3;
  }
  grid *getPsiAEL1() const {
    return _psi_aeL1;
  }
  grid *getPsiAEL2() const {
    return _psi_aeL2;
  }
  grid *getPsiAEL3() const {
    return _psi_aeL3;
  }
  grid *getBClambdaL1() const {
    return _BClambdaL1;
  }
  grid *getBClambdaL2() const {
    return _BClambdaL2;
  }
  grid *getBClambdaL3() const {
    return _BClambdaL3;
  }

  grid *getFieldCapacityL1() const {
    return _fieldcapL1;
  }
  grid *getFieldCapacityL2() const {
    return _fieldcapL2;
  }
  grid *getFieldCapacityL3() const {
    return _fieldcapL3;
  }

  grid *getCatchmentArea() const {
    return _catcharea;
  }

  grid *getGravityWater() const {
    return _GravityWater;
  }

  grid *getWaterTableDepth() const {
    return _WaterTableDepth;
  }
  grid *getWaterTableDepth_p() const {
    return _WaterTableDepth_p;
  }
  grid *getWaterTableDepth_L1() const {
    return _WaterTableDepth_L1;
  }
  grid *getWaterTableDepth_L2() const {
    return _WaterTableDepth_L2;
  }
  grid *getWaterTableDepth_L3() const {
    return _WaterTableDepth_L3;
  }
  /* grid *getWaterTableDepth_int() const { */
  /*   return _WaterTableDepth_int; */
  /* } */
  /* grid *getWaterTableDepth2_int() const { */
  /*   return _WaterTableDepth2_int; */
  /* } */

  grid *getGrndWater() const {
    return _GrndWater;
  }
  grid *getGrndWater2() const {
    return _GrndWater2;
  }

    grid *getEvaporation() const {
    return _Evaporation;
  }
  grid *getEvaporationS_all() const {
    return _EvaporationS_all;
  }
  grid *getEvaporationI_all() const {
    return _EvaporationI_all;
  }
  grid *getTranspiration_all() const {
    return _Transpiration_all;
  }
  grid *getFluxLeakage() const{
    return _Leakage;
  }

  // Internal fluxes
  grid *getFluxThroughfall() const {
    return _FluxThroughfall;
  }
  grid *getFluxSnowmelt() const {
    return _FluxSnowmelt;
  }
  grid *getFluxInfilt() const {
    return _FluxInfilt;
  }
  grid *getFluxExfilt() const {
    return _FluxExfilt;
  }
  grid *getFluxPercolL2() const {
    return _FluxPercolL2;
  }
  grid *getFluxL2toL1() const {
    return _FluxL2toL1;
  }
  grid *getFluxPercolL3() const {
    return _FluxPercolL3;
  }
  grid *getFluxRecharge() const {
    return _FluxRecharge;
  }
  grid *getFluxL3toL2() const {
    return _FluxL3toL2;
  }
  grid *getFluxLattoGW1() const {
    return _FluxLattoGW1;
  }
  grid *getFluxLattoGW2() const {
    return _FluxLattoGW2;
  }
  grid *getFluxLattoGW3() const {
    return _FluxLattoGW3;
  }
  grid *getFluxLattoSrf() const {
    return _FluxLattoSrf;
  }
  grid *getFluxLattoChn() const {
    return _FluxLattoChn;
  }
  grid *getFluxGW1toLat() const {
    return _FluxGW1toLat;
  }
  grid *getFluxGW2toLat() const {
    return _FluxGW2toLat;
  }
  grid *getFluxGW3toLat() const {
    return _FluxGW3toLat;
  }
  grid *getFluxChntoLat() const {
    return _FluxChntoLat;
  }
  grid *getFluxSrftoLat() const {
    return _FluxSrftoLat;
  }
  grid *getFluxGW1toChn() const {
    return _FluxGW1toChn;
  }
  grid *getFluxGW2toChn() const {
    return _FluxGW2toChn;
  }
  grid *getFluxGW3toChn() const {
    return _FluxGW3toChn;
  }
  grid *getFluxSrftoChn() const {
    return _FluxSrftoChn;
  }
  grid *getFluxTranspiL1() const {
    return _FluxTranspiL1;
  }
  grid *getFluxTranspiL2() const {
    return _FluxTranspiL2;
  }
  grid *getFluxTranspiL3() const {
    return _FluxTranspiL3;
  }

  grid *getAccInfilt() const {
    return _AccInfilt;
  }
  grid *getAccExfilt() const {
    return _AccExfilt;
  }
  grid *getAccPercolL2() const {
    return _AccPercolL2;
  }
  grid *getAccL2toL1() const {
    return _AccL2toL1;
  }
  grid *getAccPercolL3() const {
    return _AccPercolL3;
  }
  grid *getAccRecharge() const {
    return _AccRecharge;
  }
  grid *getAccLeakage() const{
    return _AccLeakage;
  }

  grid *getAccL3toL2() const {
    return _AccL3toL2;
  }
  grid *getAccLattoGW1() const {
    return _AccLattoGW1;
  }
  grid *getAccLattoGW2() const {
    return _AccLattoGW2;
  }
  grid *getAccLattoGW3() const {
    return _AccLattoGW3;
  }
  grid *getAccLattoSrf() const {
    return _AccLattoSrf;
  }
  grid *getAccLattoChn() const {
    return _AccLattoChn;
  }
  grid *getAccSrftoLat() const {
    return _AccSrftoLat;
  }
  grid *getAccGW1toLat() const {
    return _AccGW1toLat;
  }
  grid *getAccGW2toLat() const {
    return _AccGW2toLat;
  }
  grid *getAccGW3toLat() const {
    return _AccGW3toLat;
  }
  grid *getAccChntoLat() const {
    return _AccChntoLat;
  }
  grid *getAccGW1toChn() const {
    return _AccGW1toChn;
  }
  grid *getAccGW2toChn() const {
    return _AccGW2toChn;
  }
  grid *getAccGW3toChn() const {
    return _AccGW3toChn;
  }
  grid *getAccSrftoChn() const {
    return _AccSrftoChn;
  }
  grid *getAccEvaporationI() const {
    return _AccEvaporationI;
  }
  grid *getAccEvaporationS() const {
    return _AccEvaporationS;
  }
  grid *getAccEvaporationT() const {
    return _AccEvaporationT;
  }
  grid *getAccTranspiL1() const {
    return _AccTranspiL1;
  }
  grid *getAccTranspiL2() const {
    return _AccTranspiL2;
  }
  grid *getAccTranspiL3() const {
    return _AccTranspiL3;
  }

  grid *getChannelWidth() const {
    return _channelwidth;
  }

  // For vegetation state, summed over species
  // --------------------------------------------------
  // Getters
  grid *getGPP_all() const {
    return _GPP_all;
  }
  grid *getNPP_all() const {
    return _NPP_all;
  }
  grid *getRootMass_all() const {
    return _RootMass_all;
  }
  grid *getStemMass_all() const {
    return _StemMass_all;
  }
  grid *getLeafMass_all() const {
    return _LeafMass_all;
  }
  grid *getRootAlloc_all() const {
    return _RootAlloc_all;
  }
  grid *getStemAlloc_all() const {
    return _StemAlloc_all;
  }
  grid *getLeafAlloc_all() const {
    return _LeafAlloc_all;
  }
  grid *getRootDecay_all() const {
    return _RootDecay_all;
  }
  grid *getLeafFall_all() const {
    return _LeafFall_all;
  }
  // Setters
  void setGPP_all(UINT4 row, UINT4 col, REAL8 value) {
    _GPP_all->matrix[row][col] = value;
  }
  void setNPP_all(UINT4 row, UINT4 col, REAL8 value) {
    _NPP_all->matrix[row][col] = value;
  }
  void setRootAlloc_all(UINT4 row, UINT4 col, REAL8 value) {
    _RootAlloc_all->matrix[row][col] = value;
  }
  void setStemAlloc_all(UINT4 row, UINT4 col, REAL8 value) {
    _StemAlloc_all->matrix[row][col] = value;
  }
  void setLeafAlloc_all(UINT4 row, UINT4 col, REAL8 value) {
    _LeafAlloc_all->matrix[row][col] = value;
  }
  void setRootMass_all(UINT4 row, UINT4 col, REAL8 value) {
    _RootMass_all->matrix[row][col] = value;
  }
  void setStemMass_all(UINT4 row, UINT4 col, REAL8 value) {
    _StemMass_all->matrix[row][col] = value;
  }
  void setLeafMass_all(UINT4 row, UINT4 col, REAL8 value) {
    _LeafMass_all->matrix[row][col] = value;
  }
  void setRootDecay_all(UINT4 row, UINT4 col, REAL8 value) {
    _RootDecay_all->matrix[row][col] = value;
  }
  void setLeafFall_all(UINT4 row, UINT4 col, REAL8 value) {
    _LeafFall_all->matrix[row][col] = value;
  }
  // Addition tracking
  // ---------------------------------
  grid *getFluxCnptoSrf() const {
    return _FluxCnptoSrf;
  }
  grid *getFluxCnptoSnow() const {
    return _FluxCnptoSnow;
  }
  grid *getFluxSrftoL1() const {
    return _FluxSrftoL1;
  }
  grid *getFluxL1toL2() const {
    return _FluxL1toL2;
  }
  grid *getFluxL2toL3() const {
    return _FluxL2toL3;
  }

  // --------------------------------------------------------------------------------------
  // -- Getters of fForest getters

  UINT4 getNumSpecies() const ;

  grid *getVegetFrac(UINT4 n) const;

  grid *getLAI(UINT4 n) const;

  grid *getStemDensity(UINT4 n) const;

  grid *getStandAge(UINT4 n) const;

  grid *getCanopyCond(UINT4 n) const;

  grid *getGPP(UINT4 n) const;

  grid *getNPP(UINT4 n) const;

  grid *getBasalArea(UINT4 n) const;

  grid *getTreeHeight(UINT4 n) const;

  grid *getRootMass(UINT4 n) const;

  grid *getStemMass(UINT4 n) const;

  grid *getLeafMass(UINT4 n) const;

  grid *getCanopyTemp(UINT4 n) const;

  grid *getCanopyNetRad(UINT4 n) const;

  grid *getCanopyLatHeatE(UINT4 n) const;

  grid *getCanopyLatHeatT(UINT4 n) const;

  grid *getCanopySensHeat(UINT4 n) const;

  grid *getCanopyWaterStor(UINT4 n) const;

  grid *getETspecies(UINT4 n) const;

  grid *getTranspiration(UINT4 n) const;

  grid *getEinterception(UINT4 n) const;

  grid *getEsoil(UINT4 n) const;

  grid *getLeafWaterPotential(UINT4 n) const;

  grid *getRootFrac1(UINT4 n) const;
  grid *getRootFrac2(UINT4 n) const;

  // Addition tracking
  // ---------------------------------
  // -- Getters of fTracking getters
  grid *getcanopyTracers(UINT4 n, UINT4 k) const;
  grid *getevapSTracers(UINT4 n, UINT4 k) const;
  grid *getevapITracers(UINT4 n, UINT4 k) const ;
  grid *getevapTTracers(UINT4 n, UINT4 k) const ;

  //setters
  void setcanopyTracers(UINT4 n, UINT4 k, UINT4 r, UINT4 c, REAL8 value) const;
  void setevapSTracers(UINT4 n, UINT4 k, UINT4 r, UINT4 c, REAL8 value) const;
  void setevapITracers(UINT4 n, UINT4 k, UINT4 r, UINT4 c, REAL8 value) const;
  void setevapTTracers(UINT4 n, UINT4 k, UINT4 r, UINT4 c, REAL8 value) const;
};

#endif /* BASIN_H_ */
