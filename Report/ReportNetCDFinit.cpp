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
 *    Marco Maneta
 *******************************************************************************/
/*
 * ReportNetCDFinit.cpp
 *
 *  Created on: June 28, 2022
 *      Author: Sylvain Kuppel
 *      This script includes two functions creating the NetCDF files containing maps
 *			or time series of the different simulations outputs, grouped in thematic
 *			files to avoid large files (more groups for maps than for time series)
 */
#include <fstream>
#include <netcdf>
#include "Report.h"
#include "Basin.h"
#include "Sativa.h"
#include <iostream>
#include <string>
#include <vector>

//using namespace std;
using namespace netCDF;
using namespace netCDF::exceptions;

// Names of things. 
#define LAT_NAME "latitude"
#define LON_NAME "longitude"
#define VEG_NAME "species"
#define REC_NAME "time"

string MV = "_Fill_Value_" ;
string  UNITS = "units";
// For the units attributes. 
string LAT_UNITS = "meters";
string LON_UNITS = "meters";
string TIME_UNITS = "seconds since the simulation started";
string VEG_UNITS = "-";

// Return this code to the OS in case of failure.
constexpr int NC_ERR=2;

int Report::ReportMapsNCinit(string filepath, string filename, string group){

  REAL8 D_XY; // lateral resolution
  UINT4 N_X, N_Y ; //, N_V; // dimension lon, lat, species
  REAL8 START_X,START_Y; // west and south corner coordinates
  REAL8 NODATA = -9999. ; 
  // units of variables
  vector<string> RepUnits_HydroS, RepUnits_HydroQ, RepUnits_HydroQacc ;
  vector<string> RepUnits_Clim, RepUnits_Energy, RepUnits_Vegetation ;
  vector<string> RepUnits_d2H, RepUnits_d18O ;
  vector<string> RepUnits_cCl, RepUnits_Age;
  // vegetation dependence of variables
  //vector<int> RepVG;
  //int outVG = 0 ;
  // names of variables, units in netCDF output
  vector<string> outvars, outunits;
  //
  stringstream name;

  outvars.clear();
  outunits.clear();

  // For each group / variables, see which variables
  // are to be reported ; in each case, add to the 
  // corresponding name vector (oControl->RepNC_*) 
  // and local unit vector (RepUnits_*)

  // cout << group << endl; 

  // Climate variables (except tracers) = forcings
  if(group == "Climate"){

  	if(oControl->Rep_Long_Rad_Down){
  		oControl->RepNC_Climate.push_back("Ldown") ;
  		RepUnits_Clim.push_back("W m-2");
  	}
  	if(oControl->Rep_Short_Rad_Down){
  		oControl->RepNC_Climate.push_back("Sdown") ;
  		RepUnits_Clim.push_back("W m-2");
  	}
  	if(oControl->Rep_Precip){
  		oControl->RepNC_Climate.push_back("Precip") ;
  		RepUnits_Clim.push_back("m s-1");
  	}
  	if(oControl->Rep_Rel_Humidity){
  		oControl->RepNC_Climate.push_back("RelHum") ;
  		RepUnits_Clim.push_back("-");
  	}
  	if(oControl->Rep_Wind_Speed){
  		oControl->RepNC_Climate.push_back("WindSpeed") ;
  		RepUnits_Clim.push_back("m s-1");
  	}
  	if(oControl->Rep_AvgAir_Temperature){
  		oControl->RepNC_Climate.push_back("AirTemp_avg");
  		RepUnits_Clim.push_back("degree C");
  	}
  	if(oControl->Rep_MinAir_Temperature){
  		oControl->RepNC_Climate.push_back("AirTemp_min") ;
  		RepUnits_Clim.push_back("degree C");
  	}
  	if(oControl->Rep_MaxAir_Temperature){
  		oControl->RepNC_Climate.push_back("AirTemp_max") ;
  		RepUnits_Clim.push_back("degree C");
  	}
  }

  // Hydrological stores
  if(group == "HydroS"){

  	if(oControl->Rep_Canopy_Water_Stor_sum){
  		oControl->RepNC_HydroS.push_back("CanopyStorage");
  		RepUnits_HydroS.push_back("m");
  	}
  	if (oControl->Rep_Canopy_Water_Stor) {
  		for (int i = 0; i < oControl->NumSpecs; i++) {	
  			name << "CanopyStorage_species" << i ;
  			oControl->RepNC_HydroS.push_back(name.str());
  			RepUnits_HydroS.push_back("m");
  			name.str("");
  		}
  	}
  	if(oControl->Rep_SWE){
  		oControl->RepNC_HydroS.push_back("SnowWaterEquiv");
  		RepUnits_HydroS.push_back("m");
  	}
  	if(oControl->Rep_Saturation_Area){
  		oControl->RepNC_HydroS.push_back("IsSaturated") ;
  		RepUnits_HydroS.push_back("fraction");
  	}
  	if(oControl->Rep_Ponding_Storage){
  		oControl->RepNC_HydroS.push_back("Ponding") ;
  		RepUnits_HydroS.push_back("m") ;
  	}
  	if(oControl->Rep_Channel_Storage){
  		oControl->RepNC_HydroS.push_back("Stream") ;
  		RepUnits_HydroS.push_back("m");
  	}
  	if(oControl->Rep_Soil_Water_Content_Average){
  		oControl->RepNC_HydroS.push_back("WaterContent_avg") ;
  		RepUnits_HydroS.push_back("m3 m-3");
  	}
  	if(oControl->Rep_Soil_Water_Content_12){
  		oControl->RepNC_HydroS.push_back("WaterContent_L1L2") ;
  		RepUnits_HydroS.push_back("m3 m-3");
  	}
  	if(oControl->Rep_Soil_Water_Content_L1){
  		oControl->RepNC_HydroS.push_back("WaterContent_L1") ;
  		RepUnits_HydroS.push_back("m3 m-3");
  	}
  	if(oControl->Rep_Soil_Water_Content_L2){
  		oControl->RepNC_HydroS.push_back("WaterContent_L2") ;
  		RepUnits_HydroS.push_back("m3 m-3");
  	}
  	if(oControl->Rep_Soil_Water_Content_L3){
  		oControl->RepNC_HydroS.push_back("WaterContent_L3") ;
  		RepUnits_HydroS.push_back("m3 m-3");
  	}
  	if(oControl->Rep_WaterTableDepth){
  		oControl->RepNC_HydroS.push_back("WaterTableDepth") ;
  		RepUnits_HydroS.push_back("m");
  	}
  	if(oControl->Rep_WaterTableDepth2){
  		oControl->RepNC_HydroS.push_back("WaterTableDepth_perched") ;
  		RepUnits_HydroS.push_back("m");
  	}
  	if(oControl->Rep_Soil_Sat_Deficit){
  		oControl->RepNC_HydroS.push_back("SaturationDeficit") ;
  		RepUnits_HydroS.push_back("0-1");
  	}
  	if(oControl->Rep_GWater){
  		oControl->RepNC_HydroS.push_back("Groundwater") ;
  		RepUnits_HydroS.push_back("m");
  	}
    if (oControl->Rep_Field_Capacity_L1){
      oControl->RepNC_HydroS.push_back("FieldCapacity_L1") ;
      RepUnits_HydroS.push_back("m3 m-3");
    }
    if (oControl->Rep_Field_Capacity_L2){
      oControl->RepNC_HydroS.push_back("FieldCapacity_L2") ;
      RepUnits_HydroS.push_back("m3 m-3");
    }
    if (oControl->Rep_Field_Capacity_L3){
      oControl->RepNC_HydroS.push_back("FieldCapacity_L3") ;
      RepUnits_HydroS.push_back("m3 m-3");
    }
  	if(oControl->sw_trck and oControl->sw_TPD){
  		if(oControl->Rep_Moist_MW1){
  			oControl->RepNC_HydroS.push_back("WaterContent_MobileWater_L1") ;
  			RepUnits_HydroS.push_back("m3 m-3");
  		}
  		if(oControl->Rep_Moist_MW2){
  			oControl->RepNC_HydroS.push_back("WaterContent_MobileWater_L2") ;
  			RepUnits_HydroS.push_back("m3 m-3");
  		}
  	}
  }

	// Hydrological fluxes
  if(group == "HydroQ"){

  	// Fluxes out
  	if(oControl->Rep_Streamflow){
  		oControl->RepNC_HydroQ.push_back("Streamflow");
  		RepUnits_HydroQ.push_back("m3 s-1");
  	}
  	if(oControl->Rep_Total_ET){
  		oControl->RepNC_HydroQ.push_back("ET_total") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Transpiration_sum){
  		oControl->RepNC_HydroQ.push_back("ET_transpiration") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Transpi_sum_L1){
  		oControl->RepNC_HydroQ.push_back("ET_transpi_L1") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Transpi_sum_L2){
  		oControl->RepNC_HydroQ.push_back("ET_transpi_L2") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Transpi_sum_L3){
  		oControl->RepNC_HydroQ.push_back("ET_transpi_L3") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Einterception_sum){
  		oControl->RepNC_HydroQ.push_back("ET_interception") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Esoil_sum){
  		oControl->RepNC_HydroQ.push_back("ET_soil") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Leakage){
  		oControl->RepNC_HydroQ.push_back("Leakage") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	// Species by species
  	for (int i = 0; i < oControl->NumSpecs; i++) {	
  		if (oControl->Rep_ETspecies) {
  			name << "ET_total_species" << i ;
  			oControl->RepNC_HydroQ.push_back(name.str());
  			RepUnits_HydroQ.push_back("mm d-1");
  			name.str("");
  		}
  		if (oControl->Rep_Transpiration) {
  			name << "ET_transpiration_species" << i ;
  			oControl->RepNC_HydroQ.push_back(name.str());
  			RepUnits_HydroQ.push_back("mm d-1");
  			name.str("");
  		}
  		if (oControl->Rep_Einterception) {
  			name << "ET_interception_species" << i ;
  			oControl->RepNC_HydroQ.push_back(name.str());
  			RepUnits_HydroQ.push_back("mm d-1");
  			name.str("");
  		}
  		if (oControl->Rep_Esoil) {
  			name << "ET_soil_species" << i ;
  			oControl->RepNC_HydroQ.push_back(name.str());
  			RepUnits_HydroQ.push_back("mm d-1");
  			name.str("");
  		}
  	}
  	// Internal vertical fluxes
  	if(oControl->Rep_Throughfall){
  		oControl->RepNC_HydroQ.push_back("Throughfall") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Melt){
  		oControl->RepNC_HydroQ.push_back("Snowmelt");
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Infilt){
  		oControl->RepNC_HydroQ.push_back("Infiltration") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Infilt_Cap){
  		oControl->RepNC_HydroQ.push_back("Infiltration_Capacity");
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_PercolL2){
  		oControl->RepNC_HydroQ.push_back("Percol_to_L2") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_PercolL3){
  		oControl->RepNC_HydroQ.push_back("Percol_to_L3") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Recharge){
  		oControl->RepNC_HydroQ.push_back("Recharge") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_GWtoChn){
  		oControl->RepNC_HydroQ.push_back("GW_to_Stream") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_SrftoChn){
  		oControl->RepNC_HydroQ.push_back("Runoff_to_Stream") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_Exfilt){
  		oControl->RepNC_HydroQ.push_back("Exfiltration") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_ReturnL1){
  		oControl->RepNC_HydroQ.push_back("Return_to_L1") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_ReturnL2){
  		oControl->RepNC_HydroQ.push_back("Return_to_L2") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	// Internal lateral fluxes
  	if(oControl->Rep_LattoChn){
  		oControl->RepNC_HydroQ.push_back("Runon_from_upstream") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_LattoSrf){
  		oControl->RepNC_HydroQ.push_back("Stream_from_upstream") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_LattoGW){
  		oControl->RepNC_HydroQ.push_back("GWflow_from_upstream") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_SrftoLat){
  		oControl->RepNC_HydroQ.push_back("Runoff_to_downstream") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_ChntoLat){
  		oControl->RepNC_HydroQ.push_back("Stream_to_downstream") ;
  		RepUnits_HydroQ.push_back("mm d-1");
  	}
  	if(oControl->Rep_GWtoLat){
  		oControl->RepNC_HydroQ.push_back("GWflow_to_downstream") ;
  		RepUnits_HydroQ.push_back("mmm d-1");
  	}
  }

  // Cumulative flux values
  if(group == "HydroQacc"){

  	if(oControl->Rep_EvaporationTacc){
  		oControl->RepNC_HydroQacc.push_back("ET_transpiration_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_TranspiL1acc){
  		oControl->RepNC_HydroQacc.push_back("ET_transpi_L1_acc") ;
  		RepUnits_HydroQ.push_back("m");
  	}
  	if(oControl->Rep_TranspiL2acc){
  		oControl->RepNC_HydroQacc.push_back("ET_transpi_L2_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_TranspiL3acc){
  		oControl->RepNC_HydroQacc.push_back("ET_transpi_L3_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_EvaporationIacc){
  		oControl->RepNC_HydroQacc.push_back("ET_interception_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_EvaporationSacc){
  		oControl->RepNC_HydroQacc.push_back("ET_soil_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_Leakageacc){
  		oControl->RepNC_HydroQacc.push_back("Leakage_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_Infiltacc){
  		oControl->RepNC_HydroQacc.push_back("Infiltration_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_PercolL2acc){
  		oControl->RepNC_HydroQacc.push_back("Percol_to_L2_acc") ;
  		RepUnits_HydroQ.push_back("m");
  	}
  	if(oControl->Rep_PercolL3acc){
  		oControl->RepNC_HydroQacc.push_back("Percol_to_L3_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_Rechargeacc){
  		oControl->RepNC_HydroQacc.push_back("Recharge_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_GWtoChnacc){
  		oControl->RepNC_HydroQacc.push_back("GW_to_Stream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_SrftoChnacc){
  		oControl->RepNC_HydroQacc.push_back("Runoff_to_Stream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_Exfiltacc){
  		oControl->RepNC_HydroQacc.push_back("Exfiltration_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_ReturnL1acc){
  		oControl->RepNC_HydroQacc.push_back("Return_to_L1_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_ReturnL2acc){
  		oControl->RepNC_HydroQacc.push_back("Return_to_L2_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_LattoSrfacc){
  		oControl->RepNC_HydroQacc.push_back("Runon_from_upstream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_LattoChnacc){
  		oControl->RepNC_HydroQacc.push_back("Stream_from_upstream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_LattoGWacc){
  		oControl->RepNC_HydroQacc.push_back("GWflow_from_upstream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_SrftoLatacc){
  		oControl->RepNC_HydroQacc.push_back("Runoff_to_downstream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_ChntoLatacc){
  		oControl->RepNC_HydroQacc.push_back("Stream_to_downstream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  	if(oControl->Rep_GWtoLatacc){
  		oControl->RepNC_HydroQacc.push_back("GWflow_to_downstream_acc") ;
  		RepUnits_HydroQacc.push_back("m");
  	}
  }

  if(group == "Energy"){

  	if(oControl->Rep_Net_Rad_srf){
  		oControl->RepNC_Energy.push_back("NetRad_srf") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Net_Rad_veg){
  		oControl->RepNC_Energy.push_back("NetRad_veg") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Net_Rad_tot){
  		oControl->RepNC_Energy.push_back("NetRad_tot") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Latent_Heat_srf){
  		oControl->RepNC_Energy.push_back("LatentHeat_srf") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Latent_Heat_veg){
  		oControl->RepNC_Energy.push_back("LatentHeat_veg") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Latent_Heat_tot){
  		oControl->RepNC_Energy.push_back("LatentHeat_tot") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Sens_Heat_srf){
  		oControl->RepNC_Energy.push_back("SensibleHeat_srf") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Sens_Heat_veg){
  		oControl->RepNC_Energy.push_back("SensibleHeat_veg") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Sens_Heat_tot){
  		oControl->RepNC_Energy.push_back("SensibleHeat_tot") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Grnd_Heat){
  		oControl->RepNC_Energy.push_back("GroundHeat") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Snow_Heat){
  		oControl->RepNC_Energy.push_back("SnowHeat") ;
  		RepUnits_Energy.push_back("W m-2");
  	}
  	if(oControl->Rep_Soil_Temperature){
  		oControl->RepNC_Energy.push_back("SoilTemp") ;
  		RepUnits_Energy.push_back("degree C");
  	}
  	if(oControl->Rep_Skin_Temperature){
  		oControl->RepNC_Energy.push_back("SkinTemp") ;
  		RepUnits_Energy.push_back("degree C");
  	}
  	// Species by species
  	for (int i = 0; i < oControl->NumSpecs; i++) {	
  		if (oControl->Rep_Canopy_Temp) {
  			name << "CanopyTemp_species" << i ;
  			oControl->RepNC_Energy.push_back(name.str());
  			RepUnits_Energy.push_back("degree C");
  			name.str("");
  		}
  		if (oControl->Rep_Canopy_NetR) {
  			name << "NetRad_veg_species" << i ;
  			oControl->RepNC_Energy.push_back(name.str());
  			RepUnits_Energy.push_back("W m-2");
  			name.str("");
  		}
  		if (oControl->Rep_Canopy_LE_E) {
  			name << "LatentHeat_veg_Eintercp_species" << i ;
  			oControl->RepNC_Energy.push_back(name.str());
  			RepUnits_Energy.push_back("W m-2");
  			name.str("");
  		}
  		if (oControl->Rep_Canopy_LE_T) {
  			name << "LatentHeat_veg_Etranspi_species" << i ;
  			oControl->RepNC_Energy.push_back(name.str());
  			RepUnits_Energy.push_back("W m-2");
  			name.str("");
  		}
  		if (oControl->Rep_Canopy_Sens_Heat) {
  			name << "SensibleHeat_veg_species" << i ;
  			oControl->RepNC_Energy.push_back(name.str());
  			RepUnits_Energy.push_back("W m-2");
  			name.str("");
  		}
  	}
  }

  // --- Vegetation fluxes / state
  if(group == "Vegetation"){

  	if(oControl->Rep_GPP_sum){
  		oControl->RepNC_Vegetation.push_back("GPP") ;
  		RepUnits_Vegetation.push_back("gC m-2 d-1");
  	}
  	if(oControl->Rep_NPP_sum){
  		oControl->RepNC_Vegetation.push_back("NPP") ;
  		RepUnits_Vegetation.push_back("gC m-2 d-1");
  	}
  	if(oControl->Rep_RootAlloc_sum){
  		oControl->RepNC_Vegetation.push_back("RootAlloc") ;
  		RepUnits_Vegetation.push_back("gC m-2 d-1");
  	}
  	if(oControl->Rep_StemAlloc_sum){
  		oControl->RepNC_Vegetation.push_back("StemAlloc") ;
  		RepUnits_Vegetation.push_back("gC m-2 d-1");
  	}
  	if(oControl->Rep_LeafAlloc_sum){
  		oControl->RepNC_Vegetation.push_back("LeafAlloc") ;
  		RepUnits_Vegetation.push_back("gC m-2 d-1");
  	}
  	if(oControl->Rep_RootMass_sum){
  		oControl->RepNC_Vegetation.push_back("RootMass") ;
  		RepUnits_Vegetation.push_back("gC m-2");
  	}
  	if(oControl->Rep_StemMass_sum){
  		oControl->RepNC_Vegetation.push_back("StemMass") ;
  		RepUnits_Vegetation.push_back("gC m-2");
  	}
  	if(oControl->Rep_LeafMass_sum){
  		oControl->RepNC_Vegetation.push_back("LeafMass") ;
  		RepUnits_Vegetation.push_back("gC m-2");
  	}
  	if(oControl->Rep_RootDecay_sum){
  		oControl->RepNC_Vegetation.push_back("RootDecay") ;
  		RepUnits_Vegetation.push_back("gC m-2 d-1");
  	}
  	if(oControl->Rep_LeafFall_sum){
  		oControl->RepNC_Vegetation.push_back("LeafFall") ;
  		RepUnits_Vegetation.push_back("gC m-2 d-1");
  	}
  	// Species by species
  	for (int i = 0; i < oControl->NumSpecs; i++) {	
  		if (oControl->Rep_Veget_frac) {
  			name << "p_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("fraction");
  			name.str("");
  		}
  		if (oControl->Rep_Stem_Density) {
  			name << "StemDensity_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("stem m-2");
  			name.str("");
  		}
  		if (oControl->Rep_Leaf_Area_Index) {
  			name << "LAI_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("m2 m-2");
  			name.str("");
  		}
  		if (oControl->Rep_Stand_Age) {
  			name << "StandAge_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("years");
  			name.str("");
  		}
  		if (oControl->Rep_Canopy_Conductance) {
  			name << "CanopyConductance_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("m s-1");
  			name.str("");
  		}
  		if (oControl->Rep_GPP) {
  			name << "GPP_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("gc m-2 d-1");
  			name.str("");
  		}
  		if (oControl->Rep_NPP) {
  			name << "NPP_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("gC m-2 d-1");
  			name.str("");
  		}
  		if (oControl->Rep_Basal_Area) {
  			name << "BasalArea_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("m2");
  			name.str("");
  		}
  		if (oControl->Rep_Tree_Height) {
  			name << "CanopyHeight_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("m");
  			name.str("");
  		}
  		if (oControl->Rep_Root_Mass) {
  			name << "RootMass_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("gC m-2");
  			name.str("");
  		}
  		if (oControl->Rep_RootFrac1Species) {
  			name << "Root_fL1_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("fraction");
  			name.str("");
  		}
  		if (oControl->Rep_RootFrac2Species) {
  			name << "Root_fL2_species" << i ;
  			oControl->RepNC_Vegetation.push_back(name.str());
  			RepUnits_Vegetation.push_back("fraction");
  			name.str("");
  		}
  	}
    if (oControl->Rep_RootZone_in_L1){
      oControl->RepNC_Vegetation.push_back("RootZone_kL1") ;
      RepUnits_Vegetation.push_back("-");
    }
    if (oControl->Rep_RootZone_in_L2){
      oControl->RepNC_Vegetation.push_back("RootZone_kL2") ;
      RepUnits_Vegetation.push_back("-");
    }
    if (oControl->Rep_RootZone_in_L3){
      oControl->RepNC_Vegetation.push_back("RootZone_kL3") ;
      RepUnits_Vegetation.push_back("-");
    }

  }

  // Deuterium 
  if(group == "d2H"){

    if (oControl->Rep_d2Hprecip){
      oControl->RepNC_d2H.push_back("d2H_Precip");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hcanopy_sum){
      oControl->RepNC_d2H.push_back("d2H_IntrcpWater");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hsnowpack){
      oControl->RepNC_d2H.push_back("d2H_Snowpack");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hsnowmelt){
      oControl->RepNC_d2H.push_back("d2H_Snowmelt");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hponding){
      oControl->RepNC_d2H.push_back("d2H_Ponding");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hchannel){
      oControl->RepNC_d2H.push_back("d2H_Stream");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hinfilt){
      oControl->RepNC_d2H.push_back("d2H_Infiltration");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hsoil1){
      oControl->RepNC_d2H.push_back("d2H_Subsurface_L1");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hsoil2){
      oControl->RepNC_d2H.push_back("d2H_Subsurface_L2");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2HsoilUp){
      oControl->RepNC_d2H.push_back("d2H_Subsurface_L1L2");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2Hsoil3){
      oControl->RepNC_d2H.push_back("d2H_Subsurface_L3");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2HsoilAv){
      oControl->RepNC_d2H.push_back("d2H_Subsurface_avg");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2HGWall){
      oControl->RepNC_d2H.push_back("d2H_Groundwater");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2HGWtop){
      oControl->RepNC_d2H.push_back("d2H_WaterTable");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2HevapS_sum){
      oControl->RepNC_d2H.push_back("d2H_ET_soil");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2HevapI_sum){
      oControl->RepNC_d2H.push_back("d2H_ET_interception");
      RepUnits_d2H.push_back("permil");
    }
    if (oControl->Rep_d2HevapT_sum){
      oControl->RepNC_d2H.push_back("d2H_ET_transpiration");
      RepUnits_d2H.push_back("permil");
    }
    // Species by species
    for (int i = 0; i < oControl->NumSpecs; i++) {  
      if (oControl->Rep_d2Hcanopy) {
        name << "d2H_IntrcpWater_species" << i ;
        oControl->RepNC_d2H.push_back(name.str());
        RepUnits_d2H.push_back("permil");
        name.str("");
      }
      if (oControl->Rep_d2HevapT) {
        name << "d2H_ET_transpiration_species" << i ;
        oControl->RepNC_d2H.push_back(name.str());
        RepUnits_d2H.push_back("permil");
        name.str("");
      }
      if (oControl->Rep_d2HevapI) {
        name << "d2H_ET_interception_species" << i ;
        oControl->RepNC_d2H.push_back(name.str());
        RepUnits_d2H.push_back("permil");
        name.str("");
      }
      if (oControl->Rep_d2HevapS) {
        name << "d2H_ET_soil_species" << i ;
        oControl->RepNC_d2H.push_back(name.str());
        RepUnits_d2H.push_back("permil");
        name.str("");
      }
    } // end loop species
    // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->Rep_d2H_MW1){
        oControl->RepNC_d2H.push_back("d2H_MobileWater_L1");
        RepUnits_d2H.push_back("permil");
      }
      if (oControl->Rep_d2H_MW2){
        oControl->RepNC_d2H.push_back("d2H_MobileWater_L2");
        RepUnits_d2H.push_back("permil");
      }
      if (oControl->Rep_d2H_TB1){
        oControl->RepNC_d2H.push_back("d2H_TightlyBound_L1");
        RepUnits_d2H.push_back("permil");
      }
      if (oControl->Rep_d2H_TB2){
        oControl->RepNC_d2H.push_back("d2H_TightlyBound_L2");
        RepUnits_d2H.push_back("permil");
      }
    }
  }

// Oxygen 18
  if(group == "d18O"){

    if (oControl->Rep_d18Oprecip){
      oControl->RepNC_d18O.push_back("d18O_Precip");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Ocanopy_sum){
      oControl->RepNC_d18O.push_back("d18O_IntrcpWater");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Osnowpack){
      oControl->RepNC_d18O.push_back("d18O_Snowpack");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Osnowmelt){
      oControl->RepNC_d18O.push_back("d18O_Snowmelt");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Oponding){
      oControl->RepNC_d18O.push_back("d18O_Ponding");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Ochannel){
      oControl->RepNC_d18O.push_back("d18O_Stream");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Oinfilt){
      oControl->RepNC_d18O.push_back("d18O_Infiltration");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Osoil1){
      oControl->RepNC_d18O.push_back("d18O_Subsurface_L1");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Osoil2){
      oControl->RepNC_d18O.push_back("d18O_Subsurface_L2");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18OsoilUp){
      oControl->RepNC_d18O.push_back("d18O_Subsurface_L1L2");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18Osoil3){
      oControl->RepNC_d18O.push_back("d18O_Subsurface_L3");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18OsoilAv){
      oControl->RepNC_d18O.push_back("d18O_Subsurface_avg");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18OGWall){
      oControl->RepNC_d18O.push_back("d18O_Groundwater");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18OGWtop){
      oControl->RepNC_d18O.push_back("d18O_WaterTable");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18OevapS_sum){
      oControl->RepNC_d18O.push_back("d18O_ET_soil");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18OevapI_sum){
      oControl->RepNC_d18O.push_back("d18O_ET_interception");
      RepUnits_d18O.push_back("permil");
    }
    if (oControl->Rep_d18OevapT_sum){
      oControl->RepNC_d18O.push_back("d18O_ET_transpiration");
      RepUnits_d18O.push_back("permil");
    }
    // Species by species
    for (int i = 0; i < oControl->NumSpecs; i++) {  
      if (oControl->Rep_d18Ocanopy) {
        name << "d18O_IntrcpWater_species" << i ;
        oControl->RepNC_d18O.push_back(name.str());
        RepUnits_d18O.push_back("permil");
        name.str("");
      }
      if (oControl->Rep_d18OevapT) {
        name << "d18O_ET_transpiration_species" << i ;
        oControl->RepNC_d18O.push_back(name.str());
        RepUnits_d18O.push_back("permil");
        name.str("");
      }
      if (oControl->Rep_d18OevapI) {
        name << "d18O_ET_interception_species" << i ;
        oControl->RepNC_d18O.push_back(name.str());
        RepUnits_d18O.push_back("permil");
        name.str("");
      }
      if (oControl->Rep_d18OevapS) {
        name << "d18O_ET_soil_species" << i ;
        oControl->RepNC_d18O.push_back(name.str());
        RepUnits_d18O.push_back("permil");
        name.str("");
      }
    } // end loop species
    // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->Rep_d18O_MW1){
        oControl->RepNC_d18O.push_back("d18O_MobileWater_L1");
        RepUnits_d18O.push_back("permil");
      }
      if (oControl->Rep_d18O_MW2){
        oControl->RepNC_d18O.push_back("d18O_MobileWater_L2");
        RepUnits_d18O.push_back("permil");
      }
      if (oControl->Rep_d18O_TB1){
        oControl->RepNC_d18O.push_back("d18O_TightlyBound_L1");
        RepUnits_d18O.push_back("permil");
      }
      if (oControl->Rep_d18O_TB2){
        oControl->RepNC_d18O.push_back("d18O_TightlyBound_L2");
        RepUnits_d18O.push_back("permil");
      }
    }
  }

// Chloride
  if(group == "cCl"){

    if (oControl->Rep_cClprecip){
      oControl->RepNC_cCl.push_back("cCl_Precip");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClcanopy_sum){
      oControl->RepNC_cCl.push_back("cCl_IntrcpWater");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClsnowpack){
      oControl->RepNC_cCl.push_back("cCl_Snowpack");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClsnowmelt){
      oControl->RepNC_cCl.push_back("cCl_Snowmelt");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClponding){
      oControl->RepNC_cCl.push_back("cCl_Ponding");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClchannel){
      oControl->RepNC_cCl.push_back("cCl_Stream");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClinfilt){
      oControl->RepNC_cCl.push_back("cCl_Infiltration");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClsoil1){
      oControl->RepNC_cCl.push_back("cCl_Subsurface_L1");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClsoil2){
      oControl->RepNC_cCl.push_back("cCl_Subsurface_L2");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClsoilUp){
      oControl->RepNC_cCl.push_back("cCl_Subsurface_L1L2");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClsoil3){
      oControl->RepNC_cCl.push_back("cCl_Subsurface_L3");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClsoilAv){
      oControl->RepNC_cCl.push_back("cCl_Subsurface_avg");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClGWall){
      oControl->RepNC_cCl.push_back("cCl_Groundwater");
      RepUnits_cCl.push_back("micromol L-1");
    }
    if (oControl->Rep_cClGWtop){
      oControl->RepNC_cCl.push_back("cCl_WaterTable");
      RepUnits_cCl.push_back("micromol L-1");
    }
    // Species by species
    for (int i = 0; i < oControl->NumSpecs; i++) {  
      if (oControl->Rep_cClcanopy) {
        name << "cCl_IntrcpWater_species" << i ;
        oControl->RepNC_cCl.push_back(name.str());
        RepUnits_cCl.push_back("micromol L-1");
        name.str("");
      }
    } // end loop species
    // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->Rep_cCl_MW1){
        oControl->RepNC_cCl.push_back("cCl_MobileWater_L1");
        RepUnits_cCl.push_back("micromol L-1");
      }
      if (oControl->Rep_cCl_MW2){
        oControl->RepNC_cCl.push_back("cCl_MobileWater_L2");
        RepUnits_cCl.push_back("micromol L-1");
      }
      if (oControl->Rep_cCl_TB1){
        oControl->RepNC_cCl.push_back("cCl_TightlyBound_L1");
        RepUnits_cCl.push_back("micromol L-1");
      }
      if (oControl->Rep_cCl_TB2){
        oControl->RepNC_cCl.push_back("cCl_TightlyBound_L2");
        RepUnits_cCl.push_back("micromol L-1");
      }
    }
  }

// Water ages
  if(group == "Age"){

    if (oControl->Rep_Agecanopy_sum){
      oControl->RepNC_Age.push_back("Age_IntrcpWater");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Agesnowpack){
      oControl->RepNC_Age.push_back("Age_Snowpack");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Agesnowmelt){
      oControl->RepNC_Age.push_back("Age_Snowmelt");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Ageponding){
      oControl->RepNC_Age.push_back("Age_Ponding");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Agechannel){
      oControl->RepNC_Age.push_back("Age_Stream");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Ageinfilt){
      oControl->RepNC_Age.push_back("Age_Infiltration");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Agesoil1){
      oControl->RepNC_Age.push_back("Age_Subsurface_L1");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Agesoil2){
      oControl->RepNC_Age.push_back("Age_Subsurface_L2");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_AgesoilUp){
      oControl->RepNC_Age.push_back("Age_Subsurface_L1L2");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_Agesoil3){
      oControl->RepNC_Age.push_back("Age_Subsurface_L3");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_AgesoilAv){
      oControl->RepNC_Age.push_back("Age_Subsurface_avg");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_AgeGWall){
      oControl->RepNC_Age.push_back("Age_Groundwater");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_AgeGWtop){
      oControl->RepNC_Age.push_back("Age_WaterTable");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_AgeevapS_sum){
      oControl->RepNC_Age.push_back("Age_ET_soil");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_AgeevapI_sum){
      oControl->RepNC_Age.push_back("Age_ET_interception");
      RepUnits_Age.push_back("days");
    }
    if (oControl->Rep_AgeevapT_sum){
      oControl->RepNC_Age.push_back("Age_ET_transpiration");
      RepUnits_Age.push_back("days");
    }
    if(oControl->Rep_AgeGWtoChn){
      oControl->RepNC_Age.push_back("Age_GW_to_Stream") ;
      RepUnits_Age.push_back("days");
    }
    if(oControl->Rep_AgeSrftoChn){
      oControl->RepNC_Age.push_back("Age_Runoff_to_Stream") ;
      RepUnits_Age.push_back("days");
    }

    // Species by species
    for (int i = 0; i < oControl->NumSpecs; i++) {  
      if (oControl->Rep_Agecanopy) {
        name << "Age_IntrcpWater_species" << i ;
        oControl->RepNC_Age.push_back(name.str());
        RepUnits_Age.push_back("days");
        name.str("");
      }
      if (oControl->Rep_AgeevapT) {
        name << "Age_ET_transpiration_species" << i ;
        oControl->RepNC_Age.push_back(name.str());
        RepUnits_Age.push_back("days");
        name.str("");
      }
      if (oControl->Rep_AgeevapI) {
        name << "Age_ET_interception_species" << i ;
        oControl->RepNC_Age.push_back(name.str());
        RepUnits_Age.push_back("days");
        name.str("");
      }
      if (oControl->Rep_AgeevapS) {
        name << "Age_ET_soil_species" << i ;
        oControl->RepNC_Age.push_back(name.str());
        RepUnits_Age.push_back("days");
        name.str("");
      }
    } // end loop species
    // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->Rep_Age_MW1){
        oControl->RepNC_Age.push_back("Age_MobileWater_L1");
        RepUnits_Age.push_back("days");
      }
      if (oControl->Rep_Age_MW2){
        oControl->RepNC_Age.push_back("Age_MobileWater_L2");
        RepUnits_Age.push_back("days");
      }
      if (oControl->Rep_Age_TB1){
        oControl->RepNC_Age.push_back("Age_TightlyBound_L1");
        RepUnits_Age.push_back("days");
      }
      if (oControl->Rep_Age_TB2){
        oControl->RepNC_Age.push_back("Age_TightlyBound_L2");
        RepUnits_Age.push_back("days");
      }
    }
  }

  // ---- Create nc files per  group 
  // only create those with output variables
  if(group == "Climate" and !(oControl->RepNC_Climate.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_Climate.size(); i++){
      outvars.push_back(oControl->RepNC_Climate[i]);
      outunits.push_back(RepUnits_Clim[i]);
    }
  }
  if(group == "HydroS" and !(oControl->RepNC_HydroS.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_HydroS.size(); i++){
      outvars.push_back(oControl->RepNC_HydroS[i]);
      outunits.push_back(RepUnits_HydroS[i]);
    }
  }
  if(group == "HydroQ" and !(oControl->RepNC_HydroQ.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_HydroQ.size(); i++){
      outvars.push_back(oControl->RepNC_HydroQ[i]);
      outunits.push_back(RepUnits_HydroQ[i]);
    }
  }
  if(group == "HydroQacc" and !(oControl->RepNC_HydroQacc.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_HydroQacc.size(); i++){
      outvars.push_back(oControl->RepNC_HydroQacc[i]);
      outunits.push_back(RepUnits_HydroQacc[i]);
    }
  }
  if(group == "Energy" and !(oControl->RepNC_Energy.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_Energy.size(); i++){
      outvars.push_back(oControl->RepNC_Energy[i]);
      outunits.push_back(RepUnits_Energy[i]);
    }
  }
  if(group == "Vegetation" and !(oControl->RepNC_Vegetation.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_Vegetation.size(); i++){
      outvars.push_back(oControl->RepNC_Vegetation[i]);
      outunits.push_back(RepUnits_Vegetation[i]);
    }
  }
  if(group == "d2H" and !(oControl->RepNC_d2H.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_d2H.size(); i++){
      outvars.push_back(oControl->RepNC_d2H[i]);
      outunits.push_back(RepUnits_d2H[i]);
    }
  }
  if(group == "d18O" and !(oControl->RepNC_d18O.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_d18O.size(); i++){
      outvars.push_back(oControl->RepNC_d18O[i]);
      outunits.push_back(RepUnits_d18O[i]);
    }
  }
  if(group == "cCl" and !(oControl->RepNC_cCl.empty())) {
    for (unsigned int i=0; i<oControl->RepNC_cCl.size(); i++){
      outvars.push_back(oControl->RepNC_cCl[i]);
      outunits.push_back(RepUnits_cCl[i]);
    }
  }
  if(group == "Age" and !(oControl->RepNC_Age.empty())) {
  	for (unsigned int i=0; i<oControl->RepNC_Age.size(); i++){
  		outvars.push_back(oControl->RepNC_Age[i]);
  		outunits.push_back(RepUnits_Age[i]);
  	}
  }

	//get basic information
	D_XY = oBasin->getCellSize(); // lateral resolution
	N_X = oBasin->getNumCols();
	START_X = oBasin->getWestCoord();
	N_Y = oBasin->getNumRows();
	START_Y = oBasin->getSouthCoord();
	// only used if outVG = 1
	//N_V = oBasin->getNumSpecies();
	
	//NODATA = oBasin->getModelnodata();

	//declare variable to store data
	REAL8 lats[N_Y], lons[N_X] ;
	REAL8 varout[N_Y][N_X];
	// only used if outVG = 1
	//UINT4 vegs[N_V] ;
	//REAL8 varout_veg[N_V][N_Y][N_X] ;
	
	//prepare the lat and lon values at the central of each grid
	for (UINT4 lon = 0; lon < N_X; lon++)
		lons[lon] = START_X + D_XY * (lon + 0.5);
	for (UINT4 lat = 0; lat < N_Y; lat++)
		lats[lat] = START_Y + D_XY * (lat + 0.5);
	//for (UINT4 veg = 0; veg < N_V; veg++)
	//		vegs[veg] = veg ;

	//put initial NLL values
	for(unsigned i = 0; i < N_Y; i++){
		for(unsigned j = 0; j < N_X; j++){
			varout[i][j] = NODATA;
/*     	if(outVG == 1){
    		for(unsigned v = 0; v < N_V; j++)
     	  	varout_veg[v][i][j] = NODATA;
     	}*/
		}
	}

	//CREATE OUTPUTFILES
	try
	{      

		if (!outvars.empty()){

			//create the file		   
			NcFile fileOut(filepath + filename, NcFile::replace);

			// Define the dimensions. NetCDF will hand back an ncDim object for
			// each.
			NcDim lonDim = fileOut.addDim(LON_NAME, N_X);
			NcDim latDim = fileOut.addDim(LAT_NAME, N_Y);
			NcDim recDim = fileOut.addDim(REC_NAME);  //adds an unlimited dimension

			// Define the coordinate variables.
			NcVar latVar = fileOut.addVar(LAT_NAME, ncDouble, latDim);
			NcVar lonVar = fileOut.addVar(LON_NAME, ncDouble, lonDim);
			NcVar timeVar = fileOut.addVar(REC_NAME, ncDouble, recDim);

			// Define units attributes for coordinate vars. This attaches a
			// text attribute to each of the coordinate variables, containing
			// the units.
			latVar.putAtt(UNITS, LAT_UNITS);
			lonVar.putAtt(UNITS, LON_UNITS);
			timeVar.putAtt(UNITS, TIME_UNITS);

			// Define the netCDF variables should be reported
			// data.
			vector<NcDim> dimVector;
			dimVector.push_back(recDim);
			dimVector.push_back(latDim);
			dimVector.push_back(lonDim);
			// "Static" maps (root fraction, field capacity...)
			vector<NcDim> dimVector_cst;
			dimVector_cst.push_back(latDim);
			dimVector_cst.push_back(lonDim);

			// Write the coordinate variable data to the file.
			latVar.putVar(lats);
			lonVar.putVar(lons);

			vector<size_t> beg_p,cnt_p;
			beg_p.push_back(0);
			beg_p.push_back(0);
			beg_p.push_back(0);
			cnt_p.push_back(1);
			cnt_p.push_back(N_Y);
			cnt_p.push_back(N_X);
			// "Static" maps (root fraction, field capacity...)
  		vector<size_t> beg2_p,cnt2_p;
			beg2_p.push_back(0);
			beg2_p.push_back(0);
			cnt2_p.push_back(N_Y);
			cnt2_p.push_back(N_X);

			// Create variables and assign initial record with nodata value
			for (unsigned var = 0; var < outvars.size(); var++){
				/*if(RepVG[var] == 1){
					NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_cst);
					rec.putAtt(UNITS, outunits[var]);
					rec.putVar(beg2_p,cnt2_p,varout);
				} else {*/
				  NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector);
				  rec.putAtt(UNITS, outunits[var]);
          //rec.setFill(true, -9999);
          //rec.putAtt(MV, -9999);
				  rec.putVar(beg_p,cnt_p,varout);
				//}
			}

			// Global attributes
			fileOut.putAtt("title", "Map of modelled information");
			fileOut.putAtt("source", "EcH2O-iso simulation outputs");

			//created nc file
			cout << "** Successfully created file " << filename << endl;

		}  /* else {
			cout << "*** No state variable or fluxe output should be written as nc file!" << endl;
		}*/

	  // The file is automatically closed by the destructor. This frees
	  // up any internal netCDF resources associated with the file, and
	  // flushes any buffers.
		// return 0;

	}	catch(NcException& e)	{
		cout << e.what() << endl; 
		return NC_ERR;
	}

  return EXIT_SUCCESS;

}

