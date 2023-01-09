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
 * InitConf.h
 *
 *  Created on: Oct 13, 2009
 *      Author: Marco Maneta
 */

#ifndef INITCONF_H_
#define INITCONF_H_

#include "ParsingFunctions.h"
#include<vector>

struct Control{

  /*Folder paths*/
  string path_BasinFolder; //folder where basin property maps are located
  string path_ClimMapsFolder; //folder where weather maps series are located
  string path_ResultsFolder; //folder where results will be placed

  /*Time control variables*/

  float starttime; //simulation start time (seconds)
  float endtime; //simulation end time (seconds)
  float dt; //simulation time step (seconds)
  float BC_dt; // time step for spatial climatic inputs (seconds)
  float report_times; //times at which report outputs time series
  float reportMap_times; //times at which report outputs maps
  float reportMap_start; // absolute time from which report outputs maps

  float current_t_step; //current time step (seconds)
  unsigned int current_ts_count; //current count of time step


  /*Control switches*/
  // Maps to be read are ASCII (grass) or PCRASTER (csf)
  string MapType;
  // Forest state variables are input as tables ("tables") or maps ("maps")
  string ForestStateVarsInputType;
  // Maps/arrays are output as individual pcraster ("pcraster") or netcdf files ("netcdf")
  string MapOutputType ;
  // Same with time series, also netcdf may be less interesting
  string TsOutputType ;

  /*Option switches*/
  bool sw_reinfilt; //switch on/off: reinfiltration option
  bool sw_channel; //switch on/off: channel option
  bool sw_channel_infilt; //switch on/off: channel infiltration option
  bool sw_lat_exit; //switch on/off: lateral outputs at the outlets

  // switch for indenpendently considering the layers'
  // in the root water uptake calculation, enabling compensation between layers
  bool sw_dyn_RWU;
  // switch for depth-dependent pedotransfer function
  bool sw_zPTF;

  /*multiple option switches*/
  //int toggle_soil_water_profile; //toggle between different soil moisture profile calculation
  int toggle_fRWU; // handle for fractional contribution of each layer to RWU: 0=root-profile-based, 1=potential/depth-based
  int toggle_Ksat; // handle for hydrualic conductivity profile: 0=uniform, 1=exponential, 2:layer by layer
  int toggle_Poros; // handle for porosity profile: 0=constant, 1:exponential, 2:layer by layer
  int toggle_veg_dyn; //switch on/off: dynamic vegetation module (allocation and lai calculation)
  int toggle_ra; //toggle between aerodynamic resistance options
  int toggle_rs; //toggle between different soil resistance option

  // LAI time series binaries (if toggle_veg_dyn ==2)
  // file names (per species) = name below + "_"+ species number (starting at 0) + ".bin"
  string fn_LAI_timeseries;

  /*Base maps filenames*/
  string fn_dem; //local base dem filename that forces grid geometry
  string fn_ldd; //local drain direction map filename
  string fn_chwidth; //channel width (m)
  string fn_chgw1param; //channel water transfer parameter
  string fn_chgw2param; //channel water transfer parameter
  string fn_chgw3param; //channel water transfer parameter
  string fn_chmanningn; //channel roughness parameter

  /*Soil properties and parameters*/
  string fn_Ksat0; //top-of-column soil hydraulic conductivity ms-1
  string fn_kKsat; //soil hydraulic conductivity profile coeff m
  string fn_KsatL2; // layer 2 hydraulic conductivity (if specified)(m.s-1)
  string fn_KsatL3; // layer 3 hydraulic conductivity (if specified)(m.s-1)
  string fn_kvkh; //vertical to horizontal ksat anisotropy ratio
  string fn_kvkhL2; //vertical to horizontal ksat anisotropy ratio in L2
  string fn_kvkhL3; //vertical to horizontal ksat anisotropy ratio in L3
  string fn_randrough; //terrain base random roughness to calcualte aerodynamic resistance (m)
  string fn_slope; //surface slope m m-1
  string fn_poros0; //top-of-column, first-layer or profile porosity (m3.m-3)
  string fn_porosL2; // layer 2 porosity (if specified)(m3.m-3)
  string fn_porosL3; // layer 3 porosity (if specified)(m3.m-3)
  string fn_kporos; // porosity profile coeff (if activated) (m)
  string fn_psi_ae; //soil air entry pressure in layer 1 or whole profile (m)
  string fn_psi_aeL2; //soil air entry pressure in layer 2 (m)
  string fn_psi_aeL3; //soil air entry pressure in layer 3 (m)
  string fn_BClambda; //brooks and corey lambda param L1 or whole profile (-)
  string fn_BClambdaL2; //brooks and corey lambda param L2 (-)
  string fn_BClambdaL3; //brooks and corey lambda param L3 (-)
  string fn_theta_r; //residual soil moisture L1 or whole profile
  string fn_theta_rL2; //residual soil moisture L2
  string fn_theta_rL3; //residual soil moisture L3
  string fn_soildepth; //soil depth in m
  string fn_depth_layer1; //depth of layer 1 in m
  string fn_depth_layer2;  //depth of layer 2 in m. Layer 3 evaluated from soil depth
  //string fn_root_fraction_lay1; //fraction of roots in soil layer 1
  //string fn_root_fraction_lay2; // fraction of roots in soil layer 2. Soil layer 3 implied
  //string fn_Kroot; // coefficient for exponential root profile, in m-1
  string fn_bedrock_leak; //bedrock leakance in s-1
  string fn_paramWc; //empirical parameter in water efficiency function for GPP calculation (see Landsber and Waring, 1997 or TRIPLEX paper
  string fn_paramWp;//empirical parameter in water efficiency function for GPP calculation (see Landsber and Waring, 1997 or TRIPLEX paper
  string fn_snowCf; //empirical parameter that controls the snowmelt rates m s-1 C-1

  /*Basin state variables*/
  string fn_swe;
  string fn_albedo;
  string fn_emiss;
  string fn_soilheatcap;
  string fn_soilthermcond;
  string fn_dampdepth;
  string fn_tempdamp;
  string fn_streamflow;
  string fn_soilmoist;
  string fn_soilmoist2;
  string fn_soilmoist3;
  string fn_soiltemp;

  /*Climate zones and climate input files*/
  float snow_rain_temp; //threshold temp for snow rain transition, degC
  string fn_climzones; //base climatic zones map with the grid geometry
  string fn_isohyet; //map with rainfall multipliers
  string fn_Ldown; //Incoming longwave radiation Wm-2
  string fn_Sdown; //Incoming shortwave radiation Wm-2
  string fn_temp; //average air temperature C
  string fn_maxTemp; //max air temp C
  string fn_minTemp; //min air temp C
  string fn_precip; //
  string fn_rel_humid; //relative humidity
  string fn_wind_speed; //wind speed ms-1

  /*Forest patches and forest input files*/
  int NumSpecs; //number of tree species in the simulation
  string fn_patches;
  string fn_paramtable;
  string fn_proptable;
  string fn_StemDenstable;
  string fn_LAItable;
  string fn_AGEtable;
  string fn_BasalAreatable;
  string fn_Heighttable;
  string fn_RootMasstable;

  // Output maps (in netcdf mode)
  string fn_outMaps_clim ;
  string fn_outMaps_hydroS ;
  string fn_outMaps_hydroQ ;
  string fn_outMaps_hydroQacc ;
  string fn_outMaps_energy ;
  string fn_outMaps_vegetation ;
  string fn_outMaps_d2H ;
  string fn_outMaps_d18O ;
  string fn_outMaps_cCl ;
  string fn_outMaps_age ;

  /*report flags*/
  bool Rep_VegSummary;
  bool Rep_Long_Rad_Down;
  bool Rep_Short_Rad_Down;
  bool Rep_Precip;
  bool Rep_Rel_Humidity;
  bool Rep_Wind_Speed;
  bool Rep_AvgAir_Temperature;
  bool Rep_MinAir_Temperature;
  bool Rep_MaxAir_Temperature;
  bool Rep_SWE;
  bool Rep_Melt;
  bool Rep_Infilt_Cap;
  bool Rep_Streamflow;
  bool Rep_Saturation_Area;
  bool Rep_Ponding_Storage;
  bool Rep_Channel_Storage;
  bool Rep_Soil_Water_Content_Average;
  bool Rep_Soil_Water_Content_12;
  bool Rep_Soil_Water_Content_L1;
  bool Rep_Soil_Water_Content_L2;
  bool Rep_Soil_Water_Content_L3;
  bool Rep_WaterTableDepth;
  bool Rep_WaterTableDepth2;
  bool Rep_RootZone_in_L1;
  bool Rep_RootZone_in_L2;
  bool Rep_RootZone_in_L3;
  bool Rep_Field_Capacity_L1;
  bool Rep_Field_Capacity_L2;
  bool Rep_Field_Capacity_L3;
  bool Rep_Soil_Sat_Deficit;
  bool Rep_Groundwater;
  bool Rep_Net_Rad_srf;
  bool Rep_Net_Rad_veg;
  bool Rep_Net_Rad_tot;
  bool Rep_Latent_Heat_srf;
  bool Rep_Latent_Heat_veg;
  bool Rep_Latent_Heat_tot;
  bool Rep_Sens_Heat_srf;
  bool Rep_Sens_Heat_veg;
  bool Rep_Sens_Heat_tot;
  bool Rep_Grnd_Heat;
  bool Rep_Snow_Heat;
  bool Rep_Soil_Temperature;
  bool Rep_Skin_Temperature;

  bool Rep_GW1toChn;
  bool Rep_GW2toChn;
  bool Rep_GW3toChn;
  bool Rep_SrftoChn;
  bool Rep_GW1toChnacc;
  bool Rep_GW2toChnacc;
  bool Rep_GW3toChnacc;
  bool Rep_SrftoChnacc;

  bool Rep_Throughfall;
  bool Rep_Infilt;
  bool Rep_Exfilt;
  bool Rep_PercolL2;
  bool Rep_ReturnL1;
  bool Rep_PercolL3;
  bool Rep_Recharge;
  bool Rep_ReturnL2;
  bool Rep_Leakage;

  bool Rep_LattoSrf;
  bool Rep_LattoChn;
  bool Rep_LattoGW1;
  bool Rep_LattoGW2;
  bool Rep_LattoGW3;
  bool Rep_ChntoLat;
  bool Rep_SrftoLat;
  bool Rep_GW1toLat;
  bool Rep_GW2toLat;
  bool Rep_GW3toLat;

  bool Rep_Infiltacc;
  bool Rep_Exfiltacc;
  bool Rep_PercolL2acc;
  bool Rep_ReturnL1acc;
  bool Rep_PercolL3acc;
  bool Rep_Rechargeacc;
  bool Rep_ReturnL2acc;
  bool Rep_Leakageacc;
  bool Rep_EvaporationIacc;
  bool Rep_EvaporationSacc;
  bool Rep_EvaporationTacc;
  bool Rep_TranspiL1acc;
  bool Rep_TranspiL2acc;
  bool Rep_TranspiL3acc;
  bool Rep_LattoSrfacc;
  bool Rep_LattoChnacc;
  bool Rep_LattoGW1acc;
  bool Rep_LattoGW2acc;
  bool Rep_LattoGW3acc;
  bool Rep_ChntoLatacc;
  bool Rep_SrftoLatacc;
  bool Rep_GW1toLatacc;
  bool Rep_GW2toLatacc;
  bool Rep_GW3toLatacc;

  bool Rep_Total_ET;
  bool Rep_Transpiration_sum;
  bool Rep_Transpi_sum_L1;
  bool Rep_Transpi_sum_L2;
  bool Rep_Transpi_sum_L3;
  bool Rep_Einterception_sum;
  bool Rep_Esoil_sum;
  bool Rep_Canopy_Water_Stor_sum;

  bool Rep_Veget_frac;
  bool Rep_Stem_Density;
  bool Rep_RootFrac1Species;
  bool Rep_RootFrac2Species;
  bool Rep_Leaf_Area_Index;
  bool Rep_Stand_Age;
  bool Rep_Canopy_Conductance;
  bool Rep_GPP;
  bool Rep_NPP;
  bool Rep_Basal_Area;
  bool Rep_Tree_Height;
  bool Rep_Root_Mass;
  bool Rep_Canopy_Temp;
  bool Rep_Canopy_NetR;
  bool Rep_Canopy_LE_E;
  bool Rep_Canopy_LE_T;
  bool Rep_Canopy_Sens_Heat;
  bool Rep_Canopy_Water_Stor;
  bool Rep_ETspecies;
  bool Rep_Transpiration;
  bool Rep_Einterception;
  bool Rep_Esoil;

  bool Rep_GPP_sum ;
  bool Rep_NPP_sum ;
  bool Rep_RootAlloc_sum ;
  bool Rep_StemAlloc_sum ;
  bool Rep_LeafAlloc_sum ;
  bool Rep_RootMass_sum ;
  bool Rep_StemMass_sum ;
  bool Rep_LeafMass_sum ;
  bool Rep_RootDecay_sum ;
  bool Rep_LeafFall_sum ;

  /*time series reporting input files*/
  string fn_rep_mask;

  // Output files (in netcdf mode)
  string fn_outTs_base ;
  string fn_outTs_trck ;

  bool RepTs_OutletDischarge; //only reported at the outlets
  bool RepTs_Long_Rad_Down;
  bool RepTs_Short_Rad_Down;
  bool RepTs_Precip;
  bool RepTs_Rel_Humidity;
  bool RepTs_Wind_Speed;
  bool RepTs_AvgAir_Temperature;
  bool RepTs_MinAir_Temperature;
  bool RepTs_MaxAir_Temperature;
  bool RepTs_SWE;
  bool RepTs_Melt;
  bool RepTs_Infilt_Cap;
  bool RepTs_Streamflow;
  bool RepTs_Ponding_Storage;
  bool RepTs_Channel_Storage;
  bool RepTs_Soil_Water_Content_Average;
  bool RepTs_Soil_Water_Content_12;
  bool RepTs_Soil_Water_Content_L1;
  bool RepTs_Soil_Water_Content_L2;
  bool RepTs_Soil_Water_Content_L3;
  bool RepTs_WaterTableDepth;
  bool RepTs_WaterTableDepth2;
  bool RepTs_Field_Capacity_L1;
  bool RepTs_Field_Capacity_L2;
  bool RepTs_Field_Capacity_L3;
  bool RepTs_Soil_Sat_Deficit;
  bool RepTs_Groundwater;
  bool RepTs_Net_Rad_srf;
  bool RepTs_Net_Rad_veg;
  bool RepTs_Net_Rad_tot;
  bool RepTs_Latent_Heat_srf;
  bool RepTs_Latent_Heat_veg;
  bool RepTs_Latent_Heat_tot;
  bool RepTs_Sens_Heat_srf;
  bool RepTs_Sens_Heat_veg;
  bool RepTs_Sens_Heat_tot;
  bool RepTs_Grnd_Heat;
  bool RepTs_Snow_Heat;
  bool RepTs_Soil_Temperature;
  bool RepTs_Skin_Temperature;

  bool RepTs_GW1toChn;
  bool RepTs_GW2toChn;
  bool RepTs_GW3toChn;
  bool RepTs_SrftoChn;

  bool RepTs_Throughfall;
  bool RepTs_Infilt;
  bool RepTs_Exfilt;
  bool RepTs_PercolL2;
  bool RepTs_ReturnL1;
  bool RepTs_PercolL3;
  bool RepTs_Recharge;
  bool RepTs_ReturnL2;
  bool RepTs_Leakage;

  bool RepTs_LattoSrf;
  bool RepTs_LattoChn;
  bool RepTs_LattoGW1;
  bool RepTs_LattoGW2;
  bool RepTs_LattoGW3;
  bool RepTs_ChntoLat;
  bool RepTs_SrftoLat;
  bool RepTs_GW1toLat;
  bool RepTs_GW2toLat;
  bool RepTs_GW3toLat;

  bool RepTs_Total_ET;
  bool RepTs_Transpiration_sum;
  bool RepTs_Transpi_sum_L1;
  bool RepTs_Transpi_sum_L2;
  bool RepTs_Transpi_sum_L3;
  bool RepTs_Einterception_sum;
  bool RepTs_Esoil_sum;
  bool RepTs_Canopy_Water_Stor_sum;

  bool RepTs_Veget_frac;
  bool RepTs_Stem_Density;
  bool RepTs_RootFrac1Species;
  bool RepTs_RootFrac2Species;
  bool RepTs_Leaf_Area_Index;
  bool RepTs_Canopy_Conductance;
  bool RepTs_GPP;
  bool RepTs_NPP;
  bool RepTs_Basal_Area;
  bool RepTs_Tree_Height;
  bool RepTs_Root_Mass;
  bool RepTs_Canopy_Temp;
  bool RepTs_Canopy_NetR;
  bool RepTs_Canopy_LE_E;
  bool RepTs_Canopy_LE_T;
  bool RepTs_Canopy_Sens_Heat;
  bool RepTs_Canopy_Water_Stor;
  bool RepTs_ETspecies;
  bool RepTs_Transpiration;
  bool RepTs_Einterception;
  bool RepTs_Esoil;

  bool RepTs_GPP_sum ;
  bool RepTs_NPP_sum ;
  bool RepTs_RootAlloc_sum ;
  bool RepTs_StemAlloc_sum ;
  bool RepTs_LeafAlloc_sum ;
  bool RepTs_RootMass_sum ;
  bool RepTs_StemMass_sum ;
  bool RepTs_LeafMass_sum ;
  bool RepTs_RootDecay_sum ;
  bool RepTs_LeafFall_sum ;

  // Tracking  -------------------------------------------------
  // Tracking inputs
  string fn_tracking;
  bool sw_trck; //switch on/off: the tracking option
  // -- switches on/off: can only be on if sw_trck = 1
  bool sw_2H; // deuterium signature
  bool sw_18O; // oxygen 18 signature
  bool sw_Cl; // chloride concentration
  bool sw_Age; // age since precipitation
  bool sw_fMelt; // fraction of snowmelt water
  bool sw_fGWlat ;// fraction of water that once laterally flowed (gw in L1, L2 or L3)
  bool sw_fGWlat1 ;// fraction of water that once laterally flowed in L1 (gw)
  bool sw_fGWlat2 ;// fraction of water that once laterally flowed in L2 (gw)
  bool sw_fGWlat3 ;// fraction of water that once laterally flowed in L3 (gw)
  bool sw_fGWseep ;// fraction of water that once seeped from L1, L2 or L3
  bool sw_fGWseep1 ;// fraction of water that once seeped from L1
  bool sw_fGWseep2 ;// fraction of water that once seeped from L2
  bool sw_fGWseep3 ;// fraction of water that once seeped from L3

  bool sw_frac; //switch on/off: fractionation in soil evap (if sw_trck = 1)
  bool sw_TPD; //switch to turn on the two pore domain option (if sw_trck = 1)

  // Toggle switch for fractionation
  int toggle_hs; // toggle to choose which surface relative humidity for fractionation: 0->hs=1, 1->Lee&Pielke 1992, 2->Soderberg 2012
  int toggle_n; // toggle to choose how the turbulent factor is calculated for kinetic fractionation: 0->n=1, 1->follows Mathieu and Bariac 1996
  int toggle_ek; // choose how kinetic fractio. factor is calculated: 0=Merlivat, 1=Vogt, 2=Merlivat & Jouzel
  int toggle_mix; // choose how input+output mixing is done:
  // 0->immediate mixing without volume change with output, (Vag=V(t), Cag=C(t+1))
  // 1->using average "useful" volume (still without sotrage limit if Fin or Fout >> Vt, Vt+1):
  //    Cag=(C(t)+C(t+1))/2, Vag=(V(t)+Fin+max(0,V(t)-Fout))/2

  // Input map for the ageing domain (allows to have a control volume where allow lateral
  // inputs enter with age = 0 if desired
  string fn_AgeDomain;

  string fn_psi_MW; // Transition pressure (in meters of head) from tightly-bound
  // to tightly-bound to mobile water (if sw_TPD =1)

  /* input maps for initial values*/
  string fn_d2H_precip; // deuterium signature in precipitations (d2H, per mil)
  //string fn_d2Hcanopy;
  string fn_d2H_snowpack;
  string fn_d2H_surface;
  string fn_d2H_soilL1;
  string fn_d2H_soilL2;
  string fn_d2H_soilL3;
  //string fn_d2Hgroundwater;

  string fn_d18O_precip; // O eighteen signature in precipitations (d18O, per mil)
  //string fn_d18Ocanopy;
  string fn_d18O_snowpack;
  string fn_d18O_surface;
  string fn_d18O_soilL1;
  string fn_d18O_soilL2;
  string fn_d18O_soilL3;
  //string fn_d18Ogroundwater;

  string fn_cCl_precip; // Chloride concentration in precipitations (cCl, mg L-1)
  //string fn_cClcanopy;
  string fn_cCl_snowpack;
  string fn_cCl_surface;
  string fn_cCl_soilL1;
  string fn_cCl_soilL2;
  string fn_cCl_soilL3;
  //string fn_cClgroundwater;

  //string fn_Agecanopy;
  string fn_Age_snowpack;
  string fn_Age_surface;
  string fn_Age_soilL1;
  string fn_Age_soilL2;
  string fn_Age_soilL3;
  //string fn_Agegroundwater;

  /* maps report */
  bool Rep_Moist_MW1;
  bool Rep_Moist_MW2;
  bool Rep_Frac_MW1;
  bool Rep_Frac_MW2;
  bool Rep_Frac_MW12;

  bool Rep_d2H_precip;
  bool Rep_d2H_canopy;
  bool Rep_d2H_canopy_sum;
  bool Rep_d2H_snowpack;
  bool Rep_d2H_snowmelt;
  bool Rep_d2H_ponding;
  bool Rep_d2H_channel;
  bool Rep_d2H_infilt;
  bool Rep_d2H_soil1;
  bool Rep_d2H_soil2;
  bool Rep_d2H_soilUp;
  bool Rep_d2H_soil3;
  bool Rep_d2H_soilAv;
  bool Rep_d2H_GWall;
  bool Rep_d2H_GWtop;
  bool Rep_d2H_evapS;
  bool Rep_d2H_evapS_sum;
  bool Rep_d2H_evapI;
  bool Rep_d2H_evapI_sum;
  bool Rep_d2H_evapT;
  bool Rep_d2H_evapT_sum;
  bool Rep_d2H_GW1toChn;
  bool Rep_d2H_GW2toChn;
  bool Rep_d2H_GW3toChn;
  bool Rep_d2H_SrftoChn;
  bool Rep_d2H_MW1;
  bool Rep_d2H_MW2;
  bool Rep_d2H_TB1;
  bool Rep_d2H_TB2;

  bool Rep_d18O_precip;
  bool Rep_d18O_canopy;
  bool Rep_d18O_canopy_sum;
  bool Rep_d18O_snowpack;
  bool Rep_d18O_snowmelt;
  bool Rep_d18O_ponding;
  bool Rep_d18O_channel;
  bool Rep_d18O_infilt;
  bool Rep_d18O_soil1;
  bool Rep_d18O_soil2;
  bool Rep_d18O_soilUp;
  bool Rep_d18O_soil3;
  bool Rep_d18O_soilAv;
  bool Rep_d18O_GWall;
  bool Rep_d18O_GWtop;
  bool Rep_d18O_evapS;
  bool Rep_d18O_evapS_sum;
  bool Rep_d18O_evapI;
  bool Rep_d18O_evapI_sum;
  bool Rep_d18O_evapT;
  bool Rep_d18O_evapT_sum;
  bool Rep_d18O_GW1toChn;
  bool Rep_d18O_GW2toChn;
  bool Rep_d18O_GW3toChn;
  bool Rep_d18O_SrftoChn;
  bool Rep_d18O_MW1;
  bool Rep_d18O_MW2;
  bool Rep_d18O_TB1;
  bool Rep_d18O_TB2;

  bool Rep_cCl_precip;
  bool Rep_cCl_canopy;
  bool Rep_cCl_canopy_sum;
  bool Rep_cCl_snowpack;
  bool Rep_cCl_snowmelt;
  bool Rep_cCl_ponding;
  bool Rep_cCl_channel;
  bool Rep_cCl_infilt;
  bool Rep_cCl_soil1;
  bool Rep_cCl_soil2;
  bool Rep_cCl_soilUp;
  bool Rep_cCl_soil3;
  bool Rep_cCl_soilAv;
  bool Rep_cCl_GWall;
  bool Rep_cCl_GWtop;
  bool Rep_cCl_GW1toChn;
  bool Rep_cCl_GW2toChn;
  bool Rep_cCl_GW3toChn;
  bool Rep_cCl_SrftoChn;
  bool Rep_cCl_MW1;
  bool Rep_cCl_MW2;
  bool Rep_cCl_TB1;
  bool Rep_cCl_TB2;

  bool Rep_Age_canopy;
  bool Rep_Age_canopy_sum;
  bool Rep_Age_snowpack;
  bool Rep_Age_snowmelt;
  bool Rep_Age_ponding;
  bool Rep_Age_channel;
  bool Rep_Age_infilt;
  bool Rep_Age_soil1;
  bool Rep_Age_soil2;
  bool Rep_Age_soilUp;
  bool Rep_Age_soil3;
  bool Rep_Age_soilAv;
  bool Rep_Age_GWall;
  bool Rep_Age_GWtop;
  bool Rep_Age_evapS;
  bool Rep_Age_evapS_sum;
  bool Rep_Age_evapI;
  bool Rep_Age_evapI_sum;
  bool Rep_Age_evapT;
  bool Rep_Age_evapT_sum;
  bool Rep_Age_GW1toChn;
  bool Rep_Age_GW2toChn;
  bool Rep_Age_GW3toChn;
  bool Rep_Age_SrftoChn;
  bool Rep_Age_recharge;
  bool Rep_Age_MW1;
  bool Rep_Age_MW2;
  bool Rep_Age_TB1;
  bool Rep_Age_TB2;

  bool Rep_fMelt_ponding;
  bool Rep_fMelt_channel;
  bool Rep_fMelt_infilt;
  bool Rep_fMelt_soil1;
  bool Rep_fMelt_soil2;
  bool Rep_fMelt_soilUp;
  bool Rep_fMelt_soil3;
  bool Rep_fMelt_soilAv;
  bool Rep_fMelt_GWall;
  bool Rep_fMelt_GWtop;
  bool Rep_fMelt_evapS;
  bool Rep_fMelt_evapS_sum;
  bool Rep_fMelt_evapT;
  bool Rep_fMelt_evapT_sum;
  bool Rep_fMelt_GW1toChn;
  bool Rep_fMelt_GW2toChn;
  bool Rep_fMelt_GW3toChn;
  bool Rep_fMelt_SrftoChn;
  bool Rep_fMelt_MW1;
  bool Rep_fMelt_MW2;
  bool Rep_fMelt_TB1;
  bool Rep_fMelt_TB2;

  bool Rep_fGWlat_ponding;
  bool Rep_fGWlat_channel;
  bool Rep_fGWlat_infilt;
  bool Rep_fGWlat_soil1;
  bool Rep_fGWlat_soil2;
  bool Rep_fGWlat_soilUp;
  bool Rep_fGWlat_soil3;
  bool Rep_fGWlat_soilAv;
  bool Rep_fGWlat_GWall;
  bool Rep_fGWlat_GWtop;
  bool Rep_fGWlat_evapS;
  bool Rep_fGWlat_evapS_sum;
  bool Rep_fGWlat_evapT;
  bool Rep_fGWlat_evapT_sum;
  bool Rep_fGWlat_GW1toChn;
  bool Rep_fGWlat_GW2toChn;
  bool Rep_fGWlat_GW3toChn;
  bool Rep_fGWlat_SrftoChn;
  bool Rep_fGWlat_MW1;
  bool Rep_fGWlat_MW2;
  bool Rep_fGWlat_TB1;
  bool Rep_fGWlat_TB2;

  bool Rep_fGWlat1_ponding;
  bool Rep_fGWlat1_channel;
  bool Rep_fGWlat1_infilt;
  bool Rep_fGWlat1_soil1;
  bool Rep_fGWlat1_soil2;
  bool Rep_fGWlat1_soilUp;
  bool Rep_fGWlat1_soil3;
  bool Rep_fGWlat1_soilAv;
  bool Rep_fGWlat1_GWall;
  bool Rep_fGWlat1_GWtop;
  bool Rep_fGWlat1_evapS;
  bool Rep_fGWlat1_evapS_sum;
  bool Rep_fGWlat1_evapT;
  bool Rep_fGWlat1_evapT_sum;
  bool Rep_fGWlat1_GW1toChn;
  bool Rep_fGWlat1_GW2toChn;
  bool Rep_fGWlat1_GW3toChn;
  bool Rep_fGWlat1_SrftoChn;
  bool Rep_fGWlat1_MW1;
  bool Rep_fGWlat1_MW2;
  bool Rep_fGWlat1_TB1;
  bool Rep_fGWlat1_TB2;

  bool Rep_fGWlat2_ponding;
  bool Rep_fGWlat2_channel;
  bool Rep_fGWlat2_infilt;
  bool Rep_fGWlat2_soil1;
  bool Rep_fGWlat2_soil2;
  bool Rep_fGWlat2_soilUp;
  bool Rep_fGWlat2_soil3;
  bool Rep_fGWlat2_soilAv;
  bool Rep_fGWlat2_GWall;
  bool Rep_fGWlat2_GWtop;
  bool Rep_fGWlat2_evapS;
  bool Rep_fGWlat2_evapS_sum;
  bool Rep_fGWlat2_evapT;
  bool Rep_fGWlat2_evapT_sum;
  bool Rep_fGWlat2_GW1toChn;
  bool Rep_fGWlat2_GW2toChn;
  bool Rep_fGWlat2_GW3toChn;
  bool Rep_fGWlat2_SrftoChn;
  bool Rep_fGWlat2_MW1;
  bool Rep_fGWlat2_MW2;
  bool Rep_fGWlat2_TB1;
  bool Rep_fGWlat2_TB2;

  bool Rep_fGWlat3_ponding;
  bool Rep_fGWlat3_channel;
  bool Rep_fGWlat3_infilt;
  bool Rep_fGWlat3_soil1;
  bool Rep_fGWlat3_soil2;
  bool Rep_fGWlat3_soilUp;
  bool Rep_fGWlat3_soil3;
  bool Rep_fGWlat3_soilAv;
  bool Rep_fGWlat3_GWall;
  bool Rep_fGWlat3_GWtop;
  bool Rep_fGWlat3_evapS;
  bool Rep_fGWlat3_evapS_sum;
  bool Rep_fGWlat3_evapT;
  bool Rep_fGWlat3_evapT_sum;
  bool Rep_fGWlat3_GW1toChn;
  bool Rep_fGWlat3_GW2toChn;
  bool Rep_fGWlat3_GW3toChn;
  bool Rep_fGWlat3_SrftoChn;
  bool Rep_fGWlat3_MW1;
  bool Rep_fGWlat3_MW2;
  bool Rep_fGWlat3_TB1;
  bool Rep_fGWlat3_TB2;

  bool Rep_fGWseep_channel;
  bool Rep_fGWseep_GW1toChn;
  bool Rep_fGWseep_GW2toChn;
  bool Rep_fGWseep_GW3toChn;

  bool Rep_fGWseep1_channel;
  bool Rep_fGWseep1_GW1toChn;
  bool Rep_fGWseep1_GW2toChn;
  bool Rep_fGWseep1_GW3toChn;

  bool Rep_fGWseep2_channel;
  bool Rep_fGWseep2_GW1toChn;
  bool Rep_fGWseep2_GW2toChn;
  bool Rep_fGWseep2_GW3toChn;

  bool Rep_fGWseep3_channel;
  bool Rep_fGWseep3_GW1toChn;
  bool Rep_fGWseep3_GW2toChn;
  bool Rep_fGWseep3_GW3toChn;

  // Time series
  bool RepTs_Moist_MW1;
  bool RepTs_Moist_MW2;
  bool RepTs_Frac_MW1;
  bool RepTs_Frac_MW2;
  bool RepTs_Frac_MW12;

  bool RepTs_d2H_precip;
  bool RepTs_d2H_canopy;
  bool RepTs_d2H_canopy_sum;
  bool RepTs_d2H_snowpack;
  bool RepTs_d2H_snowmelt;
  bool RepTs_d2H_ponding;
  bool RepTs_d2H_channel;
  bool RepTs_d2H_infilt;
  bool RepTs_d2H_soil1;
  bool RepTs_d2H_soil2;
  bool RepTs_d2H_soilUp;
  bool RepTs_d2H_soil3;
  bool RepTs_d2H_soilAv;
  bool RepTs_d2H_GWall;
  bool RepTs_d2H_GWtop;
  bool RepTs_d2H_evapS;
  bool RepTs_d2H_evapS_sum;
  bool RepTs_d2H_evapI;
  bool RepTs_d2H_evapI_sum;
  bool RepTs_d2H_evapT;
  bool RepTs_d2H_evapT_sum;
  bool RepTs_d2H_GW1toChn;
  bool RepTs_d2H_GW2toChn;
  bool RepTs_d2H_GW3toChn;
  bool RepTs_d2H_SrftoChn;
  bool RepTs_d2H_MW1;
  bool RepTs_d2H_MW2;
  bool RepTs_d2H_TB1;
  bool RepTs_d2H_TB2;

  bool RepTs_d18O_precip;
  bool RepTs_d18O_canopy;
  bool RepTs_d18O_canopy_sum;
  bool RepTs_d18O_snowpack;
  bool RepTs_d18O_snowmelt;
  bool RepTs_d18O_ponding;
  bool RepTs_d18O_channel;
  bool RepTs_d18O_infilt;
  bool RepTs_d18O_soil1;
  bool RepTs_d18O_soil2;
  bool RepTs_d18O_soilUp;
  bool RepTs_d18O_soil3;
  bool RepTs_d18O_soilAv;
  bool RepTs_d18O_GWall;
  bool RepTs_d18O_GWtop;
  bool RepTs_d18O_evapS;
  bool RepTs_d18O_evapS_sum;
  bool RepTs_d18O_evapI;
  bool RepTs_d18O_evapI_sum;
  bool RepTs_d18O_evapT;
  bool RepTs_d18O_evapT_sum;
  bool RepTs_d18O_GW1toChn;
  bool RepTs_d18O_GW2toChn;
  bool RepTs_d18O_GW3toChn;
  bool RepTs_d18O_SrftoChn;
  bool RepTs_d18O_MW1;
  bool RepTs_d18O_MW2;
  bool RepTs_d18O_TB1;
  bool RepTs_d18O_TB2;

  bool RepTs_cCl_precip;
  bool RepTs_cCl_canopy;
  bool RepTs_cCl_canopy_sum;
  bool RepTs_cCl_snowpack;
  bool RepTs_cCl_snowmelt;
  bool RepTs_cCl_ponding;
  bool RepTs_cCl_channel;
  bool RepTs_cCl_infilt;
  bool RepTs_cCl_soil1;
  bool RepTs_cCl_soil2;
  bool RepTs_cCl_soilUp;
  bool RepTs_cCl_soil3;
  bool RepTs_cCl_soilAv;
  bool RepTs_cCl_GWall;
  bool RepTs_cCl_GWtop;
  bool RepTs_cCl_GW1toChn;
  bool RepTs_cCl_GW2toChn;
  bool RepTs_cCl_GW3toChn;
  bool RepTs_cCl_SrftoChn;
  bool RepTs_cCl_MW1;
  bool RepTs_cCl_MW2;
  bool RepTs_cCl_TB1;
  bool RepTs_cCl_TB2;

  bool RepTs_Age_canopy;
  bool RepTs_Age_canopy_sum;
  bool RepTs_Age_snowpack;
  bool RepTs_Age_snowmelt;
  bool RepTs_Age_ponding;
  bool RepTs_Age_channel;
  bool RepTs_Age_infilt;
  bool RepTs_Age_soil1;
  bool RepTs_Age_soil2;
  bool RepTs_Age_soilUp;
  bool RepTs_Age_soil3;
  bool RepTs_Age_soilAv;
  bool RepTs_Age_GWall;
  bool RepTs_Age_GWtop;
  bool RepTs_Age_evapS;
  bool RepTs_Age_evapS_sum;
  bool RepTs_Age_evapI;
  bool RepTs_Age_evapI_sum;
  bool RepTs_Age_evapT;
  bool RepTs_Age_evapT_sum;
  bool RepTs_Age_GW1toChn;
  bool RepTs_Age_GW2toChn;
  bool RepTs_Age_GW3toChn;
  bool RepTs_Age_SrftoChn;
  bool RepTs_Age_recharge;
  bool RepTs_Age_MW1;
  bool RepTs_Age_MW2;
  bool RepTs_Age_TB1;
  bool RepTs_Age_TB2;

  bool RepTs_fMelt_ponding;
  bool RepTs_fMelt_channel;
  bool RepTs_fMelt_infilt;
  bool RepTs_fMelt_soil1;
  bool RepTs_fMelt_soil2;
  bool RepTs_fMelt_soilUp;
  bool RepTs_fMelt_soil3;
  bool RepTs_fMelt_soilAv;
  bool RepTs_fMelt_GWall;
  bool RepTs_fMelt_GWtop;
  bool RepTs_fMelt_evapS;
  bool RepTs_fMelt_evapS_sum;
  bool RepTs_fMelt_evapT;
  bool RepTs_fMelt_evapT_sum;
  bool RepTs_fMelt_GW1toChn;
  bool RepTs_fMelt_GW2toChn;
  bool RepTs_fMelt_GW3toChn;
  bool RepTs_fMelt_SrftoChn;
  bool RepTs_fMelt_MW1;
  bool RepTs_fMelt_MW2;
  bool RepTs_fMelt_TB1;
  bool RepTs_fMelt_TB2;

  bool RepTs_fGWlat_ponding;
  bool RepTs_fGWlat_channel;
  bool RepTs_fGWlat_infilt;
  bool RepTs_fGWlat_soil1;
  bool RepTs_fGWlat_soil2;
  bool RepTs_fGWlat_soilUp;
  bool RepTs_fGWlat_soil3;
  bool RepTs_fGWlat_soilAv;
  bool RepTs_fGWlat_GWall;
  bool RepTs_fGWlat_GWtop;
  bool RepTs_fGWlat_evapS;
  bool RepTs_fGWlat_evapS_sum;
  bool RepTs_fGWlat_evapT;
  bool RepTs_fGWlat_evapT_sum;
  bool RepTs_fGWlat_GW1toChn;
  bool RepTs_fGWlat_GW2toChn;
  bool RepTs_fGWlat_GW3toChn;
  bool RepTs_fGWlat_SrftoChn;
  bool RepTs_fGWlat_MW1;
  bool RepTs_fGWlat_MW2;
  bool RepTs_fGWlat_TB1;
  bool RepTs_fGWlat_TB2;

  bool RepTs_fGWlat1_ponding;
  bool RepTs_fGWlat1_channel;
  bool RepTs_fGWlat1_infilt;
  bool RepTs_fGWlat1_soil1;
  bool RepTs_fGWlat1_soil2;
  bool RepTs_fGWlat1_soilUp;
  bool RepTs_fGWlat1_soil3;
  bool RepTs_fGWlat1_soilAv;
  bool RepTs_fGWlat1_GWall;
  bool RepTs_fGWlat1_GWtop;
  bool RepTs_fGWlat1_evapS;
  bool RepTs_fGWlat1_evapS_sum;
  bool RepTs_fGWlat1_evapT;
  bool RepTs_fGWlat1_evapT_sum;
  bool RepTs_fGWlat1_GW1toChn;
  bool RepTs_fGWlat1_GW2toChn;
  bool RepTs_fGWlat1_GW3toChn;
  bool RepTs_fGWlat1_SrftoChn;
  bool RepTs_fGWlat1_MW1;
  bool RepTs_fGWlat1_MW2;
  bool RepTs_fGWlat1_TB1;
  bool RepTs_fGWlat1_TB2;

  bool RepTs_fGWlat2_ponding;
  bool RepTs_fGWlat2_channel;
  bool RepTs_fGWlat2_infilt;
  bool RepTs_fGWlat2_soil1;
  bool RepTs_fGWlat2_soil2;
  bool RepTs_fGWlat2_soilUp;
  bool RepTs_fGWlat2_soil3;
  bool RepTs_fGWlat2_soilAv;
  bool RepTs_fGWlat2_GWall;
  bool RepTs_fGWlat2_GWtop;
  bool RepTs_fGWlat2_evapS;
  bool RepTs_fGWlat2_evapS_sum;
  bool RepTs_fGWlat2_evapT;
  bool RepTs_fGWlat2_evapT_sum;
  bool RepTs_fGWlat2_GW1toChn;
  bool RepTs_fGWlat2_GW2toChn;
  bool RepTs_fGWlat2_GW3toChn;
  bool RepTs_fGWlat2_SrftoChn;
  bool RepTs_fGWlat2_MW1;
  bool RepTs_fGWlat2_MW2;
  bool RepTs_fGWlat2_TB1;
  bool RepTs_fGWlat2_TB2;

  bool RepTs_fGWlat3_ponding;
  bool RepTs_fGWlat3_channel;
  bool RepTs_fGWlat3_infilt;
  bool RepTs_fGWlat3_soil1;
  bool RepTs_fGWlat3_soil2;
  bool RepTs_fGWlat3_soilUp;
  bool RepTs_fGWlat3_soil3;
  bool RepTs_fGWlat3_soilAv;
  bool RepTs_fGWlat3_GWall;
  bool RepTs_fGWlat3_GWtop;
  bool RepTs_fGWlat3_evapS;
  bool RepTs_fGWlat3_evapS_sum;
  bool RepTs_fGWlat3_evapT;
  bool RepTs_fGWlat3_evapT_sum;
  bool RepTs_fGWlat3_GW1toChn;
  bool RepTs_fGWlat3_GW2toChn;
  bool RepTs_fGWlat3_GW3toChn;
  bool RepTs_fGWlat3_SrftoChn;
  bool RepTs_fGWlat3_MW1;
  bool RepTs_fGWlat3_MW2;
  bool RepTs_fGWlat3_TB1;
  bool RepTs_fGWlat3_TB2;

  bool RepTs_fGWseep_channel;
  bool RepTs_fGWseep_GW1toChn;
  bool RepTs_fGWseep_GW2toChn;
  bool RepTs_fGWseep_GW3toChn;

  bool RepTs_fGWseep1_channel;
  bool RepTs_fGWseep1_GW1toChn;
  bool RepTs_fGWseep1_GW2toChn;
  bool RepTs_fGWseep1_GW3toChn;

  bool RepTs_fGWseep2_channel;
  bool RepTs_fGWseep2_GW1toChn;
  bool RepTs_fGWseep2_GW2toChn;
  bool RepTs_fGWseep2_GW3toChn;

  bool RepTs_fGWseep3_channel;
  bool RepTs_fGWseep3_GW1toChn;
  bool RepTs_fGWseep3_GW2toChn;
  bool RepTs_fGWseep3_GW3toChn;

  // --------------------------

  // For netcdf reporting: vector of reported variables names
  // for grouping netcdf writing
  // times series
  vector<string> RepNCts_base, RepNCts_trck ;
  // maps
  vector<string> RepNCmaps_clim, RepNCmaps_hydroS, RepNCmaps_hydroQ ;
  vector<string> RepNCmaps_hydroQacc, RepNCmaps_energy, RepNCmaps_vegetation;
  vector<string> RepNCmaps_d2H, RepNCmaps_d18O, RepNCmaps_age, RepNCmaps_cCl;
  // Same for vegetation dependence
  vector<int> RepVEGts_base, RepVEGts_trck ;
  vector<int> RepVEGmaps_hydroS, RepVEGmaps_hydroQ ;
  vector<int> RepVEGmaps_energy, RepVEGmaps_vegetation;
  vector<int> RepVEGmaps_d2H, RepVEGmaps_d18O, RepVEGmaps_age, RepVEGmaps_cCl;
  // Same for vegetation dependence
  vector<int> RepCSTts_base, RepCSTts_trck ;
  vector<int> RepCSTmaps_hydroS, RepCSTmaps_vegetation;

  Control(){
    current_ts_count = 1;
    toggle_ra = 0;
  };

  int ReadConfigFile(string confilename = "config.ini");

  int ReadConfigTrck(string confilename = "configTrck.ini",
    string MapOutputType = "netcdf", string TsOutputType = "pcraster");

  void AdvanceTimeStep(){
    current_ts_count++;
    current_t_step = current_ts_count * dt;
  }

  float GetTimeStep() {
    return current_t_step;
  }

  unsigned int GetTimeStepCount() {
    return current_ts_count;
  }
};

#endif /* INITCONF_H_ */
