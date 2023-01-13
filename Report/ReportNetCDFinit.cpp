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
#include <numeric>

//using namespace std;
using namespace netCDF;
using namespace netCDF::exceptions;

// Names of things.
#define LAT_NAME "latitude"
#define LON_NAME "longitude"
#define VEG_NAME "species"
#define CELL_NAME "mask_cells"
#define REC_NAME "time"

string MV = "_Fill_Value_" ;
string  UNITS = "units";
// For the units attributes.
string LAT_UNITS = "meters";
string LON_UNITS = "meters";
string TIME_UNITS = "seconds since the simulation started";
string VEG_UNITS = "-";
string CELL_UNITS = "-";

// Return this code to the OS in case of failure.
constexpr int NC_ERR=2;

// === Reporting multi-dimensional arrays (using netcdf) ----------------------------------------------------

int Report::ReportMapsNCinit(string filepath, string filename, string group){

REAL8 D_XY; // lateral resolution
UINT4 N_X, N_Y, N_V; // dimension lon, lat, species
REAL8 START_X,START_Y; // west and south corner coordinates
// REAL8 NODATA = -9999. ;
// units of variables
vector<string> RepUnits_hydroS, RepUnits_hydroQ, RepUnits_hydroQacc ;
vector<string> RepUnits_clim, RepUnits_energy, RepUnits_vegetation ;
vector<string> RepUnits_d2H, RepUnits_d18O ;
vector<string> RepUnits_cCl, RepUnits_age;

// names of variables, units in netCDF output
vector<string> outvars, outunits ;
vector<int> outveg, outcst ;
//
stringstream name;
int outVEG ;

outvars.clear();
outunits.clear();
outveg.clear();

// For each group / variables, see which variables
// are to be reported ; in each case, add to the
// corresponding name vector (oControl->RepNC_*)
// and local unit vector (RepUnits_*)

// cout << group << endl;

// Climate variables (except tracers) = forcings
if(group == "Climate"){

	if(oControl->Rep_Long_Rad_Down){
		oControl->RepNCmaps_clim.push_back("Ldown") ;
		RepUnits_clim.push_back("W m-2");
	}
	if(oControl->Rep_Short_Rad_Down){
		oControl->RepNCmaps_clim.push_back("Sdown") ;
		RepUnits_clim.push_back("W m-2");
	}
	if(oControl->Rep_Precip){
		oControl->RepNCmaps_clim.push_back("Precip") ;
		RepUnits_clim.push_back("m s-1");
	}
	if(oControl->Rep_Rel_Humidity){
		oControl->RepNCmaps_clim.push_back("RelHum") ;
		RepUnits_clim.push_back("-");
	}
	if(oControl->Rep_Wind_Speed){
		oControl->RepNCmaps_clim.push_back("WindSpeed") ;
		RepUnits_clim.push_back("m s-1");
	}
	if(oControl->Rep_AvgAir_Temperature){
		oControl->RepNCmaps_clim.push_back("AirTemp_avg");
		RepUnits_clim.push_back("degree C");
	}
	if(oControl->Rep_MinAir_Temperature){
		oControl->RepNCmaps_clim.push_back("AirTemp_min") ;
		RepUnits_clim.push_back("degree C");
	}
	if(oControl->Rep_MaxAir_Temperature){
		oControl->RepNCmaps_clim.push_back("AirTemp_max") ;
		RepUnits_clim.push_back("degree C");
	}
}

// Hydrological stores
if(group == "HydroS"){

	if(oControl->Rep_Canopy_Water_Stor_sum){
		oControl->RepNCmaps_hydroS.push_back("CanopyStorage");
		RepUnits_hydroS.push_back("m");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if (oControl->Rep_Canopy_Water_Stor) {
    oControl->RepNCmaps_hydroS.push_back("CanopyStorage_species");
    RepUnits_hydroS.push_back("m");
    oControl->RepVEGmaps_hydroS.push_back(1);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_SWE){
    oControl->RepNCmaps_hydroS.push_back("SnowWaterEquiv");
    RepUnits_hydroS.push_back("m");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Saturation_Area){
    oControl->RepNCmaps_hydroS.push_back("IsSaturated") ;
    RepUnits_hydroS.push_back("fraction");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Ponding_Storage){
    oControl->RepNCmaps_hydroS.push_back("Ponding") ;
    RepUnits_hydroS.push_back("m") ;
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Channel_Storage){
    oControl->RepNCmaps_hydroS.push_back("Stream") ;
    RepUnits_hydroS.push_back("m");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Soil_Water_Content_Average){
    oControl->RepNCmaps_hydroS.push_back("WaterContent_avg") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Soil_Water_Content_12){
    oControl->RepNCmaps_hydroS.push_back("WaterContent_L1L2") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Soil_Water_Content_L1){
    oControl->RepNCmaps_hydroS.push_back("WaterContent_L1") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Soil_Water_Content_L2){
    oControl->RepNCmaps_hydroS.push_back("WaterContent_L2") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Soil_Water_Content_L3){
    oControl->RepNCmaps_hydroS.push_back("WaterContent_L3") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_WaterTableDepth){
    oControl->RepNCmaps_hydroS.push_back("WaterTableDepth") ;
    RepUnits_hydroS.push_back("m");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_WaterTableDepth2){
    oControl->RepNCmaps_hydroS.push_back("WaterTableDepth_perched") ;
    RepUnits_hydroS.push_back("m");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Soil_Sat_Deficit){
    oControl->RepNCmaps_hydroS.push_back("SaturationDeficit") ;
    RepUnits_hydroS.push_back("0-1");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if(oControl->Rep_Groundwater){
    oControl->RepNCmaps_hydroS.push_back("Groundwater") ;
    RepUnits_hydroS.push_back("m");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(0);
  }
  if (oControl->Rep_Field_Capacity_L1){
    oControl->RepNCmaps_hydroS.push_back("FieldCapacity_L1") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(1);
  }
  if (oControl->Rep_Field_Capacity_L2){
    oControl->RepNCmaps_hydroS.push_back("FieldCapacity_L2") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(1);
  }
  if (oControl->Rep_Field_Capacity_L3){
    oControl->RepNCmaps_hydroS.push_back("FieldCapacity_L3") ;
    RepUnits_hydroS.push_back("m3 m-3");
    oControl->RepVEGmaps_hydroS.push_back(0);
    oControl->RepCSTmaps_hydroS.push_back(1);
  }
  if(oControl->sw_trck and oControl->sw_TPD){
    if(oControl->Rep_Moist_MW1){
     oControl->RepNCmaps_hydroS.push_back("WaterContent_MobileWater_L1") ;
     RepUnits_hydroS.push_back("m3 m-3");
     oControl->RepVEGmaps_hydroS.push_back(0);
     oControl->RepCSTmaps_hydroS.push_back(1);
   }
   if(oControl->Rep_Moist_MW2){
     oControl->RepNCmaps_hydroS.push_back("WaterContent_MobileWater_L2") ;
     RepUnits_hydroS.push_back("m3 m-3");
     oControl->RepVEGmaps_hydroS.push_back(0);
     oControl->RepCSTmaps_hydroS.push_back(1);
   }
 }
}

// Hydrological fluxes
if(group == "HydroQ"){

	// Fluxes out
 if(oControl->Rep_Streamflow){
  oControl->RepNCmaps_hydroQ.push_back("Streamflow");
  RepUnits_hydroQ.push_back("m3 s-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Total_ET){
  oControl->RepNCmaps_hydroQ.push_back("ET_total") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Transpiration_sum){
  oControl->RepNCmaps_hydroQ.push_back("ET_transpiration") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Transpi_sum_L1){
  oControl->RepNCmaps_hydroQ.push_back("ET_transpi_L1") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Transpi_sum_L2){
  oControl->RepNCmaps_hydroQ.push_back("ET_transpi_L2") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Transpi_sum_L3){
  oControl->RepNCmaps_hydroQ.push_back("ET_transpi_L3") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Einterception_sum){
  oControl->RepNCmaps_hydroQ.push_back("ET_interception") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Esoil_sum){
  oControl->RepNCmaps_hydroQ.push_back("ET_soil") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Leakage){
  oControl->RepNCmaps_hydroQ.push_back("Leakage") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}

if (oControl->Rep_ETspecies) {
  oControl->RepNCmaps_hydroQ.push_back("ET_total_species") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(1);
}
if (oControl->Rep_Transpiration) {
  oControl->RepNCmaps_hydroQ.push_back("ET_transpiration_species");
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(1);
}
if (oControl->Rep_Einterception) {
  oControl->RepNCmaps_hydroQ.push_back("ET_interception_species");
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(1);
}
if (oControl->Rep_Esoil) {
  oControl->RepNCmaps_hydroQ.push_back("ET_soil_species");
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(1);
}
	// Internal vertical fluxes
if(oControl->Rep_Throughfall){
  oControl->RepNCmaps_hydroQ.push_back("Throughfall") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Melt){
  oControl->RepNCmaps_hydroQ.push_back("Snowmelt");
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Infilt){
  oControl->RepNCmaps_hydroQ.push_back("Infiltration") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Infilt_Cap){
  oControl->RepNCmaps_hydroQ.push_back("Infiltration_Capacity");
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_PercolL2){
  oControl->RepNCmaps_hydroQ.push_back("Percol_to_L2") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_PercolL3){
  oControl->RepNCmaps_hydroQ.push_back("Percol_to_L3") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Recharge){
  oControl->RepNCmaps_hydroQ.push_back("Recharge") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_GW1toChn){
  oControl->RepNCmaps_hydroQ.push_back("SeepL1_to_Stream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_GW2toChn){
  oControl->RepNCmaps_hydroQ.push_back("SeepL2_to_Stream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_GW3toChn){
  oControl->RepNCmaps_hydroQ.push_back("SeepL3_to_Stream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_SrftoChn){
  oControl->RepNCmaps_hydroQ.push_back("Runoff_to_Stream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_Exfilt){
  oControl->RepNCmaps_hydroQ.push_back("Exfiltration") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_ReturnL1){
  oControl->RepNCmaps_hydroQ.push_back("Return_to_L1") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_ReturnL2){
  oControl->RepNCmaps_hydroQ.push_back("Return_to_L2") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
	// Internal lateral fluxes
if(oControl->Rep_LattoChn){
  oControl->RepNCmaps_hydroQ.push_back("Runon_from_upstream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_LattoSrf){
  oControl->RepNCmaps_hydroQ.push_back("Stream_from_upstream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_LattoGW1){
  oControl->RepNCmaps_hydroQ.push_back("GWflowL1_from_upstream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_LattoGW2){
  oControl->RepNCmaps_hydroQ.push_back("GWflowL2_from_upstream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_LattoGW3){
  oControl->RepNCmaps_hydroQ.push_back("GWflowL3_from_upstream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_SrftoLat){
  oControl->RepNCmaps_hydroQ.push_back("Runoff_to_downstream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_ChntoLat){
  oControl->RepNCmaps_hydroQ.push_back("Stream_to_downstream") ;
  RepUnits_hydroQ.push_back("mm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_GW1toLat){
  oControl->RepNCmaps_hydroQ.push_back("GWflowL1_to_downstream") ;
  RepUnits_hydroQ.push_back("mmm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_GW2toLat){
  oControl->RepNCmaps_hydroQ.push_back("GWflowL2_to_downstream") ;
  RepUnits_hydroQ.push_back("mmm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
if(oControl->Rep_GW3toLat){
  oControl->RepNCmaps_hydroQ.push_back("GWflowL3_to_downstream") ;
  RepUnits_hydroQ.push_back("mmm d-1");
  oControl->RepVEGmaps_hydroQ.push_back(0);
}
}

// Cumulative flux values
if(group == "HydroQacc"){

  if(oControl->Rep_EvaporationTacc){
    oControl->RepNCmaps_hydroQacc.push_back("ET_transpiration_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_TranspiL1acc){
    oControl->RepNCmaps_hydroQacc.push_back("ET_transpi_L1_acc") ;
    RepUnits_hydroQ.push_back("m");
  }
  if(oControl->Rep_TranspiL2acc){
    oControl->RepNCmaps_hydroQacc.push_back("ET_transpi_L2_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_TranspiL3acc){
    oControl->RepNCmaps_hydroQacc.push_back("ET_transpi_L3_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_EvaporationIacc){
    oControl->RepNCmaps_hydroQacc.push_back("ET_interception_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_EvaporationSacc){
    oControl->RepNCmaps_hydroQacc.push_back("ET_soil_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_Leakageacc){
    oControl->RepNCmaps_hydroQacc.push_back("Leakage_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_Infiltacc){
    oControl->RepNCmaps_hydroQacc.push_back("Infiltration_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_PercolL2acc){
    oControl->RepNCmaps_hydroQacc.push_back("Percol_to_L2_acc") ;
    RepUnits_hydroQ.push_back("m");
  }
  if(oControl->Rep_PercolL3acc){
    oControl->RepNCmaps_hydroQacc.push_back("Percol_to_L3_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_Rechargeacc){
    oControl->RepNCmaps_hydroQacc.push_back("Recharge_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_GW1toChnacc){
    oControl->RepNCmaps_hydroQacc.push_back("SeepL1_to_Stream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
	if(oControl->Rep_GW2toChnacc){
    oControl->RepNCmaps_hydroQacc.push_back("SeepL2_to_Stream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
	if(oControl->Rep_GW3toChnacc){
    oControl->RepNCmaps_hydroQacc.push_back("SeepL3_to_Stream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_SrftoChnacc){
    oControl->RepNCmaps_hydroQacc.push_back("Runoff_to_Stream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_Exfiltacc){
    oControl->RepNCmaps_hydroQacc.push_back("Exfiltration_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_ReturnL1acc){
    oControl->RepNCmaps_hydroQacc.push_back("Return_to_L1_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_ReturnL2acc){
    oControl->RepNCmaps_hydroQacc.push_back("Return_to_L2_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_LattoSrfacc){
    oControl->RepNCmaps_hydroQacc.push_back("Runon_from_upstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_LattoChnacc){
    oControl->RepNCmaps_hydroQacc.push_back("Stream_from_upstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_LattoGW1acc){
    oControl->RepNCmaps_hydroQacc.push_back("GWflowL1_from_upstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
	if(oControl->Rep_LattoGW2acc){
    oControl->RepNCmaps_hydroQacc.push_back("GWflowL2_from_upstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
	if(oControl->Rep_LattoGW3acc){
    oControl->RepNCmaps_hydroQacc.push_back("GWflowL3_from_upstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_SrftoLatacc){
    oControl->RepNCmaps_hydroQacc.push_back("Runoff_to_downstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_ChntoLatacc){
    oControl->RepNCmaps_hydroQacc.push_back("Stream_to_downstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
  if(oControl->Rep_GW1toLatacc){
    oControl->RepNCmaps_hydroQacc.push_back("GWflowL1_to_downstream_acc") ;
    RepUnits_hydroQacc.push_back("m");
  }
	if(oControl->Rep_GW2toLatacc){
		oControl->RepNCmaps_hydroQacc.push_back("GWflowL2_to_downstream_acc") ;
		RepUnits_hydroQacc.push_back("m");
	}
	if(oControl->Rep_GW3toLatacc){
		oControl->RepNCmaps_hydroQacc.push_back("GWflowL3_to_downstream_acc") ;
		RepUnits_hydroQacc.push_back("m");
	}
}

if(group == "Energy"){

  if(oControl->Rep_Net_Rad_srf){
    oControl->RepNCmaps_energy.push_back("NetRad_srf") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Net_Rad_veg){
    oControl->RepNCmaps_energy.push_back("NetRad_veg") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Net_Rad_tot){
    oControl->RepNCmaps_energy.push_back("NetRad_tot") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Latent_Heat_srf){
    oControl->RepNCmaps_energy.push_back("LatentHeat_srf") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Latent_Heat_veg){
    oControl->RepNCmaps_energy.push_back("LatentHeat_veg") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Latent_Heat_tot){
    oControl->RepNCmaps_energy.push_back("LatentHeat_tot") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Sens_Heat_srf){
    oControl->RepNCmaps_energy.push_back("SensibleHeat_srf") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Sens_Heat_veg){
    oControl->RepNCmaps_energy.push_back("SensibleHeat_veg") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Sens_Heat_tot){
    oControl->RepNCmaps_energy.push_back("SensibleHeat_tot") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Grnd_Heat){
    oControl->RepNCmaps_energy.push_back("GroundHeat") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Snow_Heat){
    oControl->RepNCmaps_energy.push_back("SnowHeat") ;
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Soil_Temperature){
    oControl->RepNCmaps_energy.push_back("SoilTemp") ;
    RepUnits_energy.push_back("degree C");
    oControl->RepVEGmaps_energy.push_back(0);
  }
  if(oControl->Rep_Skin_Temperature){
    oControl->RepNCmaps_energy.push_back("SkinTemp") ;
    RepUnits_energy.push_back("degree C");
    oControl->RepVEGmaps_energy.push_back(0);
  }
	// Species by species
  if (oControl->Rep_Canopy_Temp) {
    oControl->RepNCmaps_energy.push_back("CanopyTemp_species");
    RepUnits_energy.push_back("degree C");
    oControl->RepVEGmaps_energy.push_back(1);
  }
  if (oControl->Rep_Canopy_NetR) {
    oControl->RepNCmaps_energy.push_back("NetRad_veg_species");
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(1);
  }
  if (oControl->Rep_Canopy_LE_E) {
    oControl->RepNCmaps_energy.push_back("LatentHeat_veg_Eintercp_species");
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(1);
  }
  if (oControl->Rep_Canopy_LE_T) {
    oControl->RepNCmaps_energy.push_back("LatentHeat_veg_Etranspi_species");
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(1);
  }
  if (oControl->Rep_Canopy_Sens_Heat) {
    oControl->RepNCmaps_energy.push_back("SensibleHeat_veg_species");
    RepUnits_energy.push_back("W m-2");
    oControl->RepVEGmaps_energy.push_back(1);
  }
}

// --- Vegetation fluxes / state
if(group == "Vegetation"){

  if(oControl->Rep_GPP_sum){
    oControl->RepNCmaps_vegetation.push_back("GPP") ;
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_NPP_sum){
    oControl->RepNCmaps_vegetation.push_back("NPP") ;
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_RootAlloc_sum){
    oControl->RepNCmaps_vegetation.push_back("RootAlloc") ;
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_StemAlloc_sum){
    oControl->RepNCmaps_vegetation.push_back("StemAlloc") ;
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_LeafAlloc_sum){
    oControl->RepNCmaps_vegetation.push_back("LeafAlloc") ;
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_RootMass_sum){
    oControl->RepNCmaps_vegetation.push_back("RootMass") ;
    RepUnits_vegetation.push_back("gC m-2");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_StemMass_sum){
    oControl->RepNCmaps_vegetation.push_back("StemMass") ;
    RepUnits_vegetation.push_back("gC m-2");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_LeafMass_sum){
    oControl->RepNCmaps_vegetation.push_back("LeafMass") ;
    RepUnits_vegetation.push_back("gC m-2");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_RootDecay_sum){
    oControl->RepNCmaps_vegetation.push_back("RootDecay") ;
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if(oControl->Rep_LeafFall_sum){
    oControl->RepNCmaps_vegetation.push_back("LeafFall") ;
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
	// Species by species
  if (oControl->Rep_Veget_frac) {
    oControl->RepNCmaps_vegetation.push_back("p_species");
    RepUnits_vegetation.push_back("fraction");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_Stem_Density) {
    oControl->RepNCmaps_vegetation.push_back("StemDensity_species");
    RepUnits_vegetation.push_back("stem m-2");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_Leaf_Area_Index) {
    oControl->RepNCmaps_vegetation.push_back("LAI_species");
    RepUnits_vegetation.push_back("m2 m-2");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_Stand_Age) {
    oControl->RepNCmaps_vegetation.push_back("StandAge_species");
    RepUnits_vegetation.push_back("years");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_Canopy_Conductance) {
    oControl->RepNCmaps_vegetation.push_back("CanopyConductance_species");
    RepUnits_vegetation.push_back("m s-1");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_GPP) {
    oControl->RepNCmaps_vegetation.push_back("GPP_species");
    RepUnits_vegetation.push_back("gc m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_NPP) {
    oControl->RepNCmaps_vegetation.push_back("NPP_species");
    RepUnits_vegetation.push_back("gC m-2 d-1");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_Basal_Area) {
    oControl->RepNCmaps_vegetation.push_back("BasalArea_species");
    RepUnits_vegetation.push_back("m2");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_Tree_Height) {
    oControl->RepNCmaps_vegetation.push_back("CanopyHeight_species");
    RepUnits_vegetation.push_back("m");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_Root_Mass) {
    oControl->RepNCmaps_vegetation.push_back("RootMass_species");
    RepUnits_vegetation.push_back("gC m-2");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(0);
  }
  if (oControl->Rep_RootFrac1Species) {
    oControl->RepNCmaps_vegetation.push_back("Root_fL1_species");
    RepUnits_vegetation.push_back("fraction");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(1);
  }
  if (oControl->Rep_RootFrac2Species) {
    oControl->RepNCmaps_vegetation.push_back("Root_fL2_species");
    RepUnits_vegetation.push_back("fraction");
    oControl->RepVEGmaps_vegetation.push_back(1);
    oControl->RepCSTmaps_vegetation.push_back(1);
  }

  if (oControl->Rep_RootZone_in_L1){
    oControl->RepNCmaps_vegetation.push_back("RootZone_kL1") ;
    RepUnits_vegetation.push_back("-");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(1);
  }
  if (oControl->Rep_RootZone_in_L2){
    oControl->RepNCmaps_vegetation.push_back("RootZone_kL2") ;
    RepUnits_vegetation.push_back("-");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(1);
  }
  if (oControl->Rep_RootZone_in_L3){
    oControl->RepNCmaps_vegetation.push_back("RootZone_kL3") ;
    RepUnits_vegetation.push_back("-");
    oControl->RepVEGmaps_vegetation.push_back(0);
    oControl->RepCSTmaps_vegetation.push_back(1);
  }

}

// Deuterium
if(group == "d2H"){

  if (oControl->Rep_d2Hprecip){
    oControl->RepNCmaps_d2H.push_back("d2H_Precip");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hcanopy_sum){
    oControl->RepNCmaps_d2H.push_back("d2H_IntrcpWater");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hsnowpack){
    oControl->RepNCmaps_d2H.push_back("d2H_Snowpack");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hsnowmelt){
    oControl->RepNCmaps_d2H.push_back("d2H_Snowmelt");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hponding){
    oControl->RepNCmaps_d2H.push_back("d2H_Ponding");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hchannel){
    oControl->RepNCmaps_d2H.push_back("d2H_Stream");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hinfilt){
    oControl->RepNCmaps_d2H.push_back("d2H_Infiltration");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hsoil1){
    oControl->RepNCmaps_d2H.push_back("d2H_Subsurface_L1");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hsoil2){
    oControl->RepNCmaps_d2H.push_back("d2H_Subsurface_L2");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2HsoilUp){
    oControl->RepNCmaps_d2H.push_back("d2H_Subsurface_L1L2");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2Hsoil3){
    oControl->RepNCmaps_d2H.push_back("d2H_Subsurface_L3");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2HsoilAv){
    oControl->RepNCmaps_d2H.push_back("d2H_Subsurface_avg");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2HGWall){
    oControl->RepNCmaps_d2H.push_back("d2H_Groundwater");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2HGWtop){
    oControl->RepNCmaps_d2H.push_back("d2H_WaterTable");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2HevapS_sum){
    oControl->RepNCmaps_d2H.push_back("d2H_ET_soil");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2HevapI_sum){
    oControl->RepNCmaps_d2H.push_back("d2H_ET_interception");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  if (oControl->Rep_d2HevapT_sum){
    oControl->RepNCmaps_d2H.push_back("d2H_ET_transpiration");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(0);
  }
  // Species by species
  if (oControl->Rep_d2Hcanopy) {
    oControl->RepNCmaps_d2H.push_back("d2H_IntrcpWater_species");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(1);
  }
  if (oControl->Rep_d2HevapT) {
    oControl->RepNCmaps_d2H.push_back("d2H_ET_transpiration_species");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(1);
  }
  if (oControl->Rep_d2HevapI) {
    oControl->RepNCmaps_d2H.push_back("d2H_ET_interception_species");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(1);
  }
  if (oControl->Rep_d2HevapS) {
    oControl->RepNCmaps_d2H.push_back("d2H_ET_soil_species");
    RepUnits_d2H.push_back("permil");
    oControl->RepVEGmaps_d2H.push_back(1);
  } // end species
  // Two-pores tracking case
  if(oControl->sw_TPD){
    if (oControl->Rep_d2H_MW1){
      oControl->RepNCmaps_d2H.push_back("d2H_MobileWater_L1");
      RepUnits_d2H.push_back("permil");
      oControl->RepVEGmaps_d2H.push_back(0);
    }
    if (oControl->Rep_d2H_MW2){
      oControl->RepNCmaps_d2H.push_back("d2H_MobileWater_L2");
      RepUnits_d2H.push_back("permil");
      oControl->RepVEGmaps_d2H.push_back(0);
    }
    if (oControl->Rep_d2H_TB1){
      oControl->RepNCmaps_d2H.push_back("d2H_TightlyBound_L1");
      RepUnits_d2H.push_back("permil");
      oControl->RepVEGmaps_d2H.push_back(0);
    }
    if (oControl->Rep_d2H_TB2){
      oControl->RepNCmaps_d2H.push_back("d2H_TightlyBound_L2");
      RepUnits_d2H.push_back("permil");
      oControl->RepVEGmaps_d2H.push_back(0);
    }
  }
}

// Oxygen 18
if(group == "d18O"){

  if (oControl->Rep_d18Oprecip){
    oControl->RepNCmaps_d18O.push_back("d18O_Precip");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Ocanopy_sum){
    oControl->RepNCmaps_d18O.push_back("d18O_IntrcpWater");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Osnowpack){
    oControl->RepNCmaps_d18O.push_back("d18O_Snowpack");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Osnowmelt){
    oControl->RepNCmaps_d18O.push_back("d18O_Snowmelt");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Oponding){
    oControl->RepNCmaps_d18O.push_back("d18O_Ponding");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Ochannel){
    oControl->RepNCmaps_d18O.push_back("d18O_Stream");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Oinfilt){
    oControl->RepNCmaps_d18O.push_back("d18O_Infiltration");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Osoil1){
    oControl->RepNCmaps_d18O.push_back("d18O_Subsurface_L1");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Osoil2){
    oControl->RepNCmaps_d18O.push_back("d18O_Subsurface_L2");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18OsoilUp){
    oControl->RepNCmaps_d18O.push_back("d18O_Subsurface_L1L2");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18Osoil3){
    oControl->RepNCmaps_d18O.push_back("d18O_Subsurface_L3");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18OsoilAv){
    oControl->RepNCmaps_d18O.push_back("d18O_Subsurface_avg");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18OGWall){
    oControl->RepNCmaps_d18O.push_back("d18O_Groundwater");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18OGWtop){
    oControl->RepNCmaps_d18O.push_back("d18O_WaterTable");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18OevapS_sum){
    oControl->RepNCmaps_d18O.push_back("d18O_ET_soil");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18OevapI_sum){
    oControl->RepNCmaps_d18O.push_back("d18O_ET_interception");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  if (oControl->Rep_d18OevapT_sum){
    oControl->RepNCmaps_d18O.push_back("d18O_ET_transpiration");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(0);
  }
  // Species by species
  if (oControl->Rep_d18Ocanopy) {
    oControl->RepNCmaps_d18O.push_back("d18O_IntrcpWater_species");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(1);
  }
  if (oControl->Rep_d18OevapT) {
    oControl->RepNCmaps_d18O.push_back("d18O_ET_transpiration_species");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(1);
  }
  if (oControl->Rep_d18OevapI) {
    oControl->RepNCmaps_d18O.push_back("d18O_ET_interception_species");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(1);
  }
  if (oControl->Rep_d18OevapS) {
    oControl->RepNCmaps_d18O.push_back("d18O_ET_soil_species");
    RepUnits_d18O.push_back("permil");
    oControl->RepVEGmaps_d18O.push_back(1);
  }
  // end species
  // Two-pores tracking case
  if(oControl->sw_TPD){
    if (oControl->Rep_d18O_MW1){
      oControl->RepNCmaps_d18O.push_back("d18O_MobileWater_L1");
      RepUnits_d18O.push_back("permil");
      oControl->RepVEGmaps_d18O.push_back(0);
    }
    if (oControl->Rep_d18O_MW2){
      oControl->RepNCmaps_d18O.push_back("d18O_MobileWater_L2");
      RepUnits_d18O.push_back("permil");
      oControl->RepVEGmaps_d18O.push_back(0);
    }
    if (oControl->Rep_d18O_TB1){
      oControl->RepNCmaps_d18O.push_back("d18O_TightlyBound_L1");
      RepUnits_d18O.push_back("permil");
      oControl->RepVEGmaps_d18O.push_back(0);
    }
    if (oControl->Rep_d18O_TB2){
      oControl->RepNCmaps_d18O.push_back("d18O_TightlyBound_L2");
      RepUnits_d18O.push_back("permil");
      oControl->RepVEGmaps_d18O.push_back(0);
    }
  }
}

// Chloride
if(group == "cCl"){

  if (oControl->Rep_cClprecip){
    oControl->RepNCmaps_cCl.push_back("cCl_Precip");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClcanopy_sum){
    oControl->RepNCmaps_cCl.push_back("cCl_IntrcpWater");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClsnowpack){
    oControl->RepNCmaps_cCl.push_back("cCl_Snowpack");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClsnowmelt){
    oControl->RepNCmaps_cCl.push_back("cCl_Snowmelt");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClponding){
    oControl->RepNCmaps_cCl.push_back("cCl_Ponding");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClchannel){
    oControl->RepNCmaps_cCl.push_back("cCl_Stream");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClinfilt){
    oControl->RepNCmaps_cCl.push_back("cCl_Infiltration");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClsoil1){
    oControl->RepNCmaps_cCl.push_back("cCl_Subsurface_L1");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClsoil2){
    oControl->RepNCmaps_cCl.push_back("cCl_Subsurface_L2");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClsoilUp){
    oControl->RepNCmaps_cCl.push_back("cCl_Subsurface_L1L2");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClsoil3){
    oControl->RepNCmaps_cCl.push_back("cCl_Subsurface_L3");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClsoilAv){
    oControl->RepNCmaps_cCl.push_back("cCl_Subsurface_avg");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClGWall){
    oControl->RepNCmaps_cCl.push_back("cCl_Groundwater");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  if (oControl->Rep_cClGWtop){
    oControl->RepNCmaps_cCl.push_back("cCl_WaterTable");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(0);
  }
  // Species by species
  if (oControl->Rep_cClcanopy) {
    oControl->RepNCmaps_cCl.push_back("cCl_IntrcpWater_species");
    RepUnits_cCl.push_back("micromol L-1");
    oControl->RepVEGmaps_cCl.push_back(1);
  }
  // end species
  // Two-pores tracking case
  if(oControl->sw_TPD){
    if (oControl->Rep_cCl_MW1){
      oControl->RepNCmaps_cCl.push_back("cCl_MobileWater_L1");
      RepUnits_cCl.push_back("micromol L-1");
      oControl->RepVEGmaps_cCl.push_back(0);
    }
    if (oControl->Rep_cCl_MW2){
      oControl->RepNCmaps_cCl.push_back("cCl_MobileWater_L2");
      RepUnits_cCl.push_back("micromol L-1");
      oControl->RepVEGmaps_cCl.push_back(0);
    }
    if (oControl->Rep_cCl_TB1){
      oControl->RepNCmaps_cCl.push_back("cCl_TightlyBound_L1");
      RepUnits_cCl.push_back("micromol L-1");
      oControl->RepVEGmaps_cCl.push_back(0);
    }
    if (oControl->Rep_cCl_TB2){
      oControl->RepNCmaps_cCl.push_back("cCl_TightlyBound_L2");
      RepUnits_cCl.push_back("micromol L-1");
      oControl->RepVEGmaps_cCl.push_back(0);
    }
  }
}

// Water ages
if(group == "Age"){

  if (oControl->Rep_Agecanopy_sum){
    oControl->RepNCmaps_age.push_back("Age_IntrcpWater");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Agesnowpack){
    oControl->RepNCmaps_age.push_back("Age_Snowpack");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Agesnowmelt){
    oControl->RepNCmaps_age.push_back("Age_Snowmelt");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Ageponding){
    oControl->RepNCmaps_age.push_back("Age_Ponding");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Agechannel){
    oControl->RepNCmaps_age.push_back("Age_Stream");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Ageinfilt){
    oControl->RepNCmaps_age.push_back("Age_Infiltration");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Agesoil1){
    oControl->RepNCmaps_age.push_back("Age_Subsurface_L1");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Agesoil2){
    oControl->RepNCmaps_age.push_back("Age_Subsurface_L2");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_AgesoilUp){
    oControl->RepNCmaps_age.push_back("Age_Subsurface_L1L2");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_Agesoil3){
    oControl->RepNCmaps_age.push_back("Age_Subsurface_L3");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_AgesoilAv){
    oControl->RepNCmaps_age.push_back("Age_Subsurface_avg");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_AgeGWall){
    oControl->RepNCmaps_age.push_back("Age_Groundwater");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_AgeGWtop){
    oControl->RepNCmaps_age.push_back("Age_WaterTable");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_AgeevapS_sum){
    oControl->RepNCmaps_age.push_back("Age_ET_soil");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_AgeevapI_sum){
    oControl->RepNCmaps_age.push_back("Age_ET_interception");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if (oControl->Rep_AgeevapT_sum){
    oControl->RepNCmaps_age.push_back("Age_ET_transpiration");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if(oControl->Rep_AgeGW1toChn){
    oControl->RepNCmaps_age.push_back("Age_SeepL1_to_Stream") ;
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
	if(oControl->Rep_AgeGW2toChn){
    oControl->RepNCmaps_age.push_back("Age_SeepL2_to_Stream") ;
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
	if(oControl->Rep_AgeGW3toChn){
    oControl->RepNCmaps_age.push_back("Age_SeepL3_to_Stream") ;
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }
  if(oControl->Rep_AgeSrftoChn){
    oControl->RepNCmaps_age.push_back("Age_Runoff_to_Stream") ;
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(0);
  }

  // Species by species
  if (oControl->Rep_Agecanopy) {
    oControl->RepNCmaps_age.push_back("Age_IntrcpWater_species");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(1);
  }
  if (oControl->Rep_AgeevapT) {
    oControl->RepNCmaps_age.push_back("Age_ET_transpiration_species");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(1);
  }
  if (oControl->Rep_AgeevapI) {
    oControl->RepNCmaps_age.push_back("Age_ET_interception_species");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(1);
  }
  if (oControl->Rep_AgeevapS) {
    oControl->RepNCmaps_age.push_back("Age_ET_soil_species");
    RepUnits_age.push_back("days");
    oControl->RepVEGmaps_age.push_back(1);
  }
  // end species
  // Two-pores tracking case
  if(oControl->sw_TPD){
    if (oControl->Rep_Age_MW1){
      oControl->RepNCmaps_age.push_back("Age_MobileWater_L1");
      RepUnits_age.push_back("days");
      oControl->RepVEGmaps_age.push_back(0);
    }
    if (oControl->Rep_Age_MW2){
      oControl->RepNCmaps_age.push_back("Age_MobileWater_L2");
      RepUnits_age.push_back("days");
      oControl->RepVEGmaps_age.push_back(0);
    }
    if (oControl->Rep_Age_TB1){
      oControl->RepNCmaps_age.push_back("Age_TightlyBound_L1");
      RepUnits_age.push_back("days");
      oControl->RepVEGmaps_age.push_back(0);
    }
    if (oControl->Rep_Age_TB2){
      oControl->RepNCmaps_age.push_back("Age_TightlyBound_L2");
      RepUnits_age.push_back("days");
      oControl->RepVEGmaps_age.push_back(0);
    }
  }
}

// ---- Create nc files per  group
// only create those with output variables
if(group == "Climate" and !(oControl->RepNCmaps_clim.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_clim.size(); i++){
    outvars.push_back(oControl->RepNCmaps_clim[i]);
    outunits.push_back(RepUnits_clim[i]);
    outveg.push_back(0);
    outcst.push_back(0);
  }
}
if(group == "HydroS" and !(oControl->RepNCmaps_hydroS.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_hydroS.size(); i++){
    outvars.push_back(oControl->RepNCmaps_hydroS[i]);
    outunits.push_back(RepUnits_hydroS[i]);
    outveg.push_back(oControl->RepVEGmaps_hydroS[i]);
    outcst.push_back(oControl->RepCSTmaps_hydroS[i]);
  }
}
if(group == "HydroQ" and !(oControl->RepNCmaps_hydroQ.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_hydroQ.size(); i++){
    outvars.push_back(oControl->RepNCmaps_hydroQ[i]);
    outunits.push_back(RepUnits_hydroQ[i]);
    outveg.push_back(oControl->RepVEGmaps_hydroQ[i]);
    outcst.push_back(0);
  }
}
if(group == "HydroQacc" and !(oControl->RepNCmaps_hydroQacc.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_hydroQacc.size(); i++){
    outvars.push_back(oControl->RepNCmaps_hydroQacc[i]);
    outunits.push_back(RepUnits_hydroQacc[i]);
    outveg.push_back(0);
    outcst.push_back(0);
  }
}
if(group == "Energy" and !(oControl->RepNCmaps_energy.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_energy.size(); i++){
    outvars.push_back(oControl->RepNCmaps_energy[i]);
    outunits.push_back(RepUnits_energy[i]);
    outveg.push_back(oControl->RepVEGmaps_energy[i]);
    outcst.push_back(0);
  }
}
if(group == "Vegetation" and !(oControl->RepNCmaps_vegetation.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_vegetation.size(); i++){
    outvars.push_back(oControl->RepNCmaps_vegetation[i]);
    outunits.push_back(RepUnits_vegetation[i]);
    outveg.push_back(oControl->RepVEGmaps_vegetation[i]);
    outcst.push_back(oControl->RepCSTmaps_vegetation[i]);
  }
}
if(group == "d2H" and !(oControl->RepNCmaps_d2H.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_d2H.size(); i++){
    outvars.push_back(oControl->RepNCmaps_d2H[i]);
    outunits.push_back(RepUnits_d2H[i]);
    outveg.push_back(oControl->RepVEGmaps_d2H[i]);
    outcst.push_back(0);
  }
}
if(group == "d18O" and !(oControl->RepNCmaps_d18O.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_d18O.size(); i++){
    outvars.push_back(oControl->RepNCmaps_d18O[i]);
    outunits.push_back(RepUnits_d18O[i]);
    outveg.push_back(oControl->RepVEGmaps_d18O[i]);
    outcst.push_back(0);
  }
}
if(group == "cCl" and !(oControl->RepNCmaps_cCl.empty())) {
  for (unsigned int i=0; i<oControl->RepNCmaps_cCl.size(); i++){
    outvars.push_back(oControl->RepNCmaps_cCl[i]);
    outunits.push_back(RepUnits_cCl[i]);
    outveg.push_back(oControl->RepVEGmaps_cCl[i]);
    outcst.push_back(0);
  }
}
if(group == "Age" and !(oControl->RepNCmaps_age.empty())) {
	for (unsigned int i=0; i<oControl->RepNCmaps_age.size(); i++){
		outvars.push_back(oControl->RepNCmaps_age[i]);
		outunits.push_back(RepUnits_age[i]);
    outveg.push_back(oControl->RepVEGmaps_age[i]);
    outcst.push_back(0);
  }
}

//get basic information
D_XY = oBasin->getCellSize(); // lateral resolution
N_X = oBasin->getNumCols();
START_X = oBasin->getWestCoord();
N_Y = oBasin->getNumRows();
START_Y = oBasin->getSouthCoord();
// only used if outVEG = 1
N_V = oBasin->getNumSpecies();

//NODATA = oBasin->getModelnodata();
outVEG = accumulate(outveg.begin(),outveg.end(),0) ;

//declare variable to store data
REAL8 lats[N_Y], lons[N_X] ;
REAL8 varout[N_Y][N_X];
// only used if outVEG = 1
UINT4 vegs[N_V] ;
REAL8 varout_veg[N_V][N_Y][N_X] ;

//prepare the lat and lon values at the central of each grid
for (UINT4 lon = 0; lon < N_X; lon++)
  lons[lon] = START_X + D_XY * (lon + 0.5);
for (UINT4 lat = 0; lat < N_Y; lat++)
  lats[lat] = START_Y + D_XY * (lat + 0.5);
for (UINT4 veg = 0; veg < N_V; veg++)
  vegs[veg] = veg ;

//put initial NLL values
for(unsigned j = 0; j < N_Y; j++){
  for(unsigned i = 0; i < N_X; i++){
   varout[j][i] = sqrt(-1);
   if(outVEG > 0){
    for(unsigned v = 0; v < N_V; v++)
     varout_veg[v][j][i] = sqrt(-1);
 }
}
}

//CREATE OUTPUTFILES
try
{

  if (!outvars.empty()){

/*    cout << "outVEG: " << outVEG << endl ;
  for (unsigned var = 0; var < outvars.size(); var++){
    cout << outvars[var] << endl ;
    cout << outveg[var]  << endl ;
    cout << outcst[var]  << endl ;
    cout << oControl->RepVEGmaps_hydroS[var] << endl ;
  }*/

    //cout << "outVEG = "<< outVEG << endl ;

    if(outVEG == 0){ // No vegetation dimension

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
      //NcVar timeVar = fileOut.addVar(REC_NAME, ncDouble, recDim);

      // Define units attributes for coordinate vars. This attaches a
      // text attribute to each of the coordinate variables, containing
      // the units.
      latVar.putAtt(UNITS, LAT_UNITS);
      lonVar.putAtt(UNITS, LON_UNITS);
      //timeVar.putAtt(UNITS, TIME_UNITS);

      // Write the coordinate variable data to the file.
      latVar.putVar(lats);
      lonVar.putVar(lons);

    // Define the netCDF variables should be reported
    // data, and indices
      vector<NcDim> dimVector;
      dimVector.push_back(recDim);
      dimVector.push_back(latDim);
      dimVector.push_back(lonDim);
      vector<size_t> beg_p,cnt_p;
      beg_p.push_back(0);
      beg_p.push_back(0);
      beg_p.push_back(0);
      cnt_p.push_back(1);
      cnt_p.push_back(N_Y);
      cnt_p.push_back(N_X);
    // "Static" maps (root fraction, field capacity...)
      vector<NcDim> dimVector_cst;
      dimVector_cst.push_back(latDim);
      dimVector_cst.push_back(lonDim);
      vector<size_t> begC_p,cntC_p;
      begC_p.push_back(0);
      begC_p.push_back(0);
      cntC_p.push_back(N_Y);
      cntC_p.push_back(N_X);

    // Create variables and assign initial record with nodata value
      for (unsigned var = 0; var < outvars.size(); var++){
        if(outcst[var] == 1){ // Static map
          NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_cst);
          rec.putAtt(UNITS, outunits[var]);
          rec.putVar(begC_p,cntC_p,varout);
        } else { // Tme-varying map
          NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector);
          rec.putAtt(UNITS, outunits[var]);
          //rec.setFill(true, -9999);
          //rec.putAtt(MV, -9999);
          rec.putVar(beg_p,cnt_p,varout);
        }
      }

    // Global attributes
      fileOut.putAtt("title", "Map of modelled information");
      fileOut.putAtt("source", "EcH2O-iso simulation outputs");

    //created nc file
      cout << "** Successfully created file " << filename << endl;

    } else if(outVEG > 0){ // with vegetation dimension

      //create the file
      NcFile fileOut(filepath + filename, NcFile::replace);

    // Define the dimensions. NetCDF will hand back an ncDim object for
    // each.
      NcDim vegDim = fileOut.addDim(VEG_NAME, N_V);
      NcDim latDim = fileOut.addDim(LAT_NAME, N_Y);
      NcDim lonDim = fileOut.addDim(LON_NAME, N_X);
      NcDim recDim = fileOut.addDim(REC_NAME);  //adds an unlimited dimension

      // Define the coordinate variables.
      NcVar lonVar = fileOut.addVar(LON_NAME, ncDouble, lonDim);
      NcVar latVar = fileOut.addVar(LAT_NAME, ncDouble, latDim);
      //NcVar vegVar = fileOut.addVar(VEG_NAME, ncDouble, vegDim);
      //NcVar timeVar = fileOut.addVar(REC_NAME, ncDouble, recDim);

      // Define units attributes for coordinate vars. This attaches a
      // text attribute to each of the coordinate variables, containing
      // the units.
      //vegVar.putAtt(UNITS, VEG_UNITS);
      latVar.putAtt(UNITS, LAT_UNITS);
      lonVar.putAtt(UNITS, LON_UNITS);
      //timeVar.putAtt(UNITS, TIME_UNITS);

      // Write the coordinate variable data to the file.
      //vegVar.putVar(vegs);
      latVar.putVar(lats);
      lonVar.putVar(lons);
      //timeVar.putVar(0);

    // Define the netCDF variables should be reported
    // data, and the corresponding indices
      vector<NcDim> dimVector;
      dimVector.push_back(recDim);
      dimVector.push_back(latDim);
      dimVector.push_back(lonDim);
      vector<size_t> beg_p,cnt_p;
      beg_p.push_back(0);
      beg_p.push_back(0);
      beg_p.push_back(0);
      cnt_p.push_back(1);
      cnt_p.push_back(N_Y);
      cnt_p.push_back(N_X);
    // Maps with vegetation dimension.
      vector<NcDim> dimVector_veg;
      dimVector_veg.push_back(recDim);
      dimVector_veg.push_back(vegDim);
      dimVector_veg.push_back(latDim);
      dimVector_veg.push_back(lonDim);
      vector<size_t> begV_p,cntV_p;
      begV_p.push_back(0);
      begV_p.push_back(0);
      begV_p.push_back(0);
      begV_p.push_back(0);
      cntV_p.push_back(1);
      cntV_p.push_back(N_V);
      cntV_p.push_back(N_Y);
      cntV_p.push_back(N_X);
    // "Static" maps (root fraction, field capacity...)
      vector<NcDim> dimVector_cst;
      dimVector_cst.push_back(latDim);
      dimVector_cst.push_back(lonDim);
      vector<size_t> begC_p,cntC_p;
      begC_p.push_back(0);
      begC_p.push_back(0);
      cntC_p.push_back(N_Y);
      cntC_p.push_back(N_X);
    // "Static" maps with vegetation dimension (root fraction)
      vector<NcDim> dimVector_vegcst;
      dimVector_vegcst.push_back(vegDim);
      dimVector_vegcst.push_back(latDim);
      dimVector_vegcst.push_back(lonDim);
      vector<size_t> begVC_p,cntVC_p;
      begVC_p.push_back(0);
      begVC_p.push_back(0);
      begVC_p.push_back(0);
      cntVC_p.push_back(N_V);
      cntVC_p.push_back(N_Y);
      cntVC_p.push_back(N_X);

    // Create variables and assign initial record with nodata value
      for (unsigned var = 0; var < outvars.size(); var++){
        if(outveg[var] == 1){
          if(outcst[var] == 1){
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_vegcst);
            rec.putAtt(UNITS, outunits[var]);
            rec.putVar(begVC_p,cntVC_p,varout_veg);
          } else {
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_veg);
            rec.putAtt(UNITS, outunits[var]);
            rec.putVar(begV_p,cntV_p,varout_veg);
          }
        } else {
          if(outcst[var] == 1){
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_cst);
            rec.putAtt(UNITS, outunits[var]);
            rec.putVar(begC_p,cntC_p,varout);
          } else {
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector);
            rec.putAtt(UNITS, outunits[var]);
            //rec.setFill(true, -9999);
            //rec.putAtt(MV, -9999);
            rec.putVar(beg_p,cnt_p,varout);
          }
        }
      }

    // Global attributes
      fileOut.putAtt("title", "Map of modelled information");
      fileOut.putAtt("source", "EcH2O-iso simulation outputs");

    //created nc file
      cout << "** Successfully created file " << filename << endl;
    }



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


// === Reporting time series (using netcdf) ----------------------------------------------------

int Report::ReportTsNCinit(string filepath, string filename, string group){

REAL8 D_XY; // lateral resolution
REAL8 START_X,START_Y; // west and south corner coordinates
UINT4 N_C, N_V; // dimension cells, species
// REAL8 NODATA = -9999. ;
// units of variables
vector<string> RepUnits_base, RepUnits_trck ;

int outVEG = 0 ;
// names of variables, units in netCDF output
vector<string> outvars, outunits;
vector<int> outveg, outcst;
//
stringstream name;

outvars.clear();
outunits.clear();
outveg.clear();
outcst.clear();

// For each group / variables, see which variables
// are to be reported ; in each case, add to the
// corresponding name vector (oControl->RepNC_*)
// and local unit vector (RepUnits_*)

//cout << group << endl;

// All non-tracking variables (except tracers)
if(group == "base"){

  if(oControl->RepTs_Long_Rad_Down){
    oControl->RepNCts_base.push_back("Ldown") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Short_Rad_Down){
    oControl->RepNCts_base.push_back("Sdown") ;
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Precip){
    oControl->RepNCts_base.push_back("Precip") ;
    RepUnits_base.push_back("m s-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Rel_Humidity){
    oControl->RepNCts_base.push_back("RelHum") ;
    RepUnits_base.push_back("-");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Wind_Speed){
    oControl->RepNCts_base.push_back("WindSpeed") ;
    RepUnits_base.push_back("m s-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_AvgAir_Temperature){
    oControl->RepNCts_base.push_back("AirTemp_avg");
    RepUnits_base.push_back("degree C");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_MinAir_Temperature){
    oControl->RepNCts_base.push_back("AirTemp_min") ;
    RepUnits_base.push_back("degree C");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_MaxAir_Temperature){
    oControl->RepNCts_base.push_back("AirTemp_max") ;
    RepUnits_base.push_back("degree C");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }

  // Hydrological stores

  if(oControl->RepTs_Canopy_Water_Stor_sum){
    oControl->RepNCts_base.push_back("CanopyStorage");
    RepUnits_base.push_back("m");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if (oControl->RepTs_Canopy_Water_Stor) {
    oControl->RepNCts_base.push_back("CanopyStorage_species");
    RepUnits_base.push_back("m");
    oControl->RepVEGts_base.push_back(1);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_SWE){
    oControl->RepNCts_base.push_back("SnowWaterEquiv");
    RepUnits_base.push_back("m");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Ponding_Storage){
    oControl->RepNCts_base.push_back("Ponding") ;
    RepUnits_base.push_back("m") ;
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Channel_Storage){
    oControl->RepNCts_base.push_back("Stream") ;
    RepUnits_base.push_back("m");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Soil_Water_Content_Average){
    oControl->RepNCts_base.push_back("WaterContent_avg") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Soil_Water_Content_12){
    oControl->RepNCts_base.push_back("WaterContent_L1L2") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Soil_Water_Content_L1){
    oControl->RepNCts_base.push_back("WaterContent_L1") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Soil_Water_Content_L2){
    oControl->RepNCts_base.push_back("WaterContent_L2") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Soil_Water_Content_L3){
    oControl->RepNCts_base.push_back("WaterContent_L3") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_WaterTableDepth){
    oControl->RepNCts_base.push_back("WaterTableDepth") ;
    RepUnits_base.push_back("m");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_WaterTableDepth2){
    oControl->RepNCts_base.push_back("WaterTableDepth_perched") ;
    RepUnits_base.push_back("m");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Soil_Sat_Deficit){
    oControl->RepNCts_base.push_back("SaturationDeficit") ;
    RepUnits_base.push_back("0-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Groundwater){
    oControl->RepNCts_base.push_back("Groundwater") ;
    RepUnits_base.push_back("m");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if (oControl->RepTs_Field_Capacity_L1){
    oControl->RepNCts_base.push_back("FieldCapacity_L1") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(1);
  }
  if (oControl->RepTs_Field_Capacity_L2){
    oControl->RepNCts_base.push_back("FieldCapacity_L2") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(1);
  }
  if (oControl->RepTs_Field_Capacity_L3){
    oControl->RepNCts_base.push_back("FieldCapacity_L3") ;
    RepUnits_base.push_back("m3 m-3");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(1);
  }

// Hydrological fluxes
 //if(group == "HydroQ"){

  // Fluxes out
  if(oControl->RepTs_Streamflow){
    oControl->RepNCts_base.push_back("Streamflow");
    RepUnits_base.push_back("m3 s-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Total_ET){
    oControl->RepNCts_base.push_back("ET_total") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Transpiration_sum){
    oControl->RepNCts_base.push_back("ET_transpiration") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Transpi_sum_L1){
    oControl->RepNCts_base.push_back("ET_transpi_L1") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Transpi_sum_L2){
    oControl->RepNCts_base.push_back("ET_transpi_L2") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Transpi_sum_L3){
    oControl->RepNCts_base.push_back("ET_transpi_L3") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Einterception_sum){
    oControl->RepNCts_base.push_back("ET_interception") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Esoil_sum){
    oControl->RepNCts_base.push_back("ET_soil") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Leakage){
    oControl->RepNCts_base.push_back("Leakage") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }

  if (oControl->RepTs_ETspecies) {
    oControl->RepNCts_base.push_back("ET_total_species") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(1);
    oControl->RepCSTts_base.push_back(0);
  }
  if (oControl->RepTs_Transpiration) {
    oControl->RepNCts_base.push_back("ET_transpiration_species");
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(1);
    oControl->RepCSTts_base.push_back(0);
  }
  if (oControl->RepTs_Einterception) {
    oControl->RepNCts_base.push_back("ET_interception_species");
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(1);
    oControl->RepCSTts_base.push_back(0);
  }
  if (oControl->RepTs_Esoil) {
    oControl->RepNCts_base.push_back("ET_soil_species");
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(1);
    oControl->RepCSTts_base.push_back(0);
  }
  // Internal vertical fluxes
  if(oControl->RepTs_Throughfall){
    oControl->RepNCts_base.push_back("Throughfall") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Melt){
    oControl->RepNCts_base.push_back("Snowmelt");
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Infilt){
    oControl->RepNCts_base.push_back("Infiltration") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Infilt_Cap){
    oControl->RepNCts_base.push_back("Infiltration_Capacity");
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_PercolL2){
    oControl->RepNCts_base.push_back("Percol_to_L2") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_PercolL3){
    oControl->RepNCts_base.push_back("Percol_to_L3") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Recharge){
    oControl->RepNCts_base.push_back("Recharge") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_GW1toChn){
    oControl->RepNCts_base.push_back("SeepL1_to_Stream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
	if(oControl->RepTs_GW2toChn){
    oControl->RepNCts_base.push_back("SeepL2_to_Stream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
	if(oControl->RepTs_GW3toChn){
    oControl->RepNCts_base.push_back("SeepL3_to_Stream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_SrftoChn){
    oControl->RepNCts_base.push_back("Runoff_to_Stream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Exfilt){
    oControl->RepNCts_base.push_back("Exfiltration") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_ReturnL1){
    oControl->RepNCts_base.push_back("Return_to_L1") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_ReturnL2){
    oControl->RepNCts_base.push_back("Return_to_L2") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  // Internal lateral fluxes
  if(oControl->RepTs_LattoChn){
    oControl->RepNCts_base.push_back("Runon_from_upstream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_LattoSrf){
    oControl->RepNCts_base.push_back("Stream_from_upstream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_LattoGW1){
    oControl->RepNCts_base.push_back("GWflowL1_from_upstream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
	if(oControl->RepTs_LattoGW2){
    oControl->RepNCts_base.push_back("GWflowL2_from_upstream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
	if(oControl->RepTs_LattoGW3){
    oControl->RepNCts_base.push_back("GWflowL3_from_upstream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_SrftoLat){
    oControl->RepNCts_base.push_back("Runoff_to_downstream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_ChntoLat){
    oControl->RepNCts_base.push_back("Stream_to_downstream") ;
    RepUnits_base.push_back("mm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_GW1toLat){
    oControl->RepNCts_base.push_back("GWflowL1_to_downstream") ;
    RepUnits_base.push_back("mmm d-1");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
	if(oControl->RepTs_GW2toLat){
		oControl->RepNCts_base.push_back("GWflowL2_to_downstream") ;
		RepUnits_base.push_back("mmm d-1");
		oControl->RepVEGts_base.push_back(0);
		oControl->RepCSTts_base.push_back(0);
	}
	if(oControl->RepTs_GW3toLat){
		oControl->RepNCts_base.push_back("GWflowL3_to_downstream") ;
		RepUnits_base.push_back("mmm d-1");
		oControl->RepVEGts_base.push_back(0);
		oControl->RepCSTts_base.push_back(0);
	}
//}

//if(group == "Energy"){

  if(oControl->RepTs_Net_Rad_srf){
    oControl->RepNCts_base.push_back("NetRad_srf") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Net_Rad_veg){
    oControl->RepNCts_base.push_back("NetRad_veg") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Net_Rad_tot){
    oControl->RepNCts_base.push_back("NetRad_tot") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Latent_Heat_srf){
    oControl->RepNCts_base.push_back("LatentHeat_srf") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Latent_Heat_veg){
    oControl->RepNCts_base.push_back("LatentHeat_veg") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Latent_Heat_tot){
    oControl->RepNCts_base.push_back("LatentHeat_tot") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Sens_Heat_srf){
    oControl->RepNCts_base.push_back("SensibleHeat_srf") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Sens_Heat_veg){
    oControl->RepNCts_base.push_back("SensibleHeat_veg") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Sens_Heat_tot){
    oControl->RepNCts_base.push_back("SensibleHeat_tot") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Grnd_Heat){
    oControl->RepNCts_base.push_back("GroundHeat") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Snow_Heat){
    oControl->RepNCts_base.push_back("SnowHeat") ;
    RepUnits_base.push_back("W m-2");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Soil_Temperature){
    oControl->RepNCts_base.push_back("SoilTemp") ;
    RepUnits_base.push_back("degree C");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if(oControl->RepTs_Skin_Temperature){
    oControl->RepNCts_base.push_back("SkinTemp") ;
    RepUnits_base.push_back("degree C");
    oControl->RepVEGts_base.push_back(0);
    oControl->RepCSTts_base.push_back(0);
  }
  if (oControl->RepTs_Canopy_Temp) {
    oControl->RepNCts_base.push_back("CanopyTemp_species");
    RepUnits_base.push_back("degree C");
    oControl->RepVEGts_base.push_back(1);
    oControl->RepCSTts_base.push_back(0);
  }
  if (oControl->RepTs_Canopy_NetR) {
   oControl->RepNCts_base.push_back("NetRad_veg_species");
   RepUnits_base.push_back("W m-2");
   oControl->RepVEGts_base.push_back(1);
   oControl->RepCSTts_base.push_back(0);
 }
 if (oControl->RepTs_Canopy_LE_E) {
  oControl->RepNCts_base.push_back("LatentHeat_veg_Eintercp_species");
  RepUnits_base.push_back("W m-2");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Canopy_LE_T) {
 oControl->RepNCts_base.push_back("LatentHeat_veg_Etranspi_species");
 RepUnits_base.push_back("W m-2");
 oControl->RepVEGts_base.push_back(1);
 oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Canopy_Sens_Heat) {
 oControl->RepNCts_base.push_back("SensibleHeat_veg_species");
 RepUnits_base.push_back("W m-2");
 oControl->RepVEGts_base.push_back(1);
 oControl->RepCSTts_base.push_back(0);
}

// --- Vegetation fluxes / state
if(oControl->RepTs_GPP_sum){
  oControl->RepNCts_base.push_back("GPP") ;
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_NPP_sum){
  oControl->RepNCts_base.push_back("NPP") ;
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_RootAlloc_sum){
  oControl->RepNCts_base.push_back("RootAlloc") ;
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_StemAlloc_sum){
  oControl->RepNCts_base.push_back("StemAlloc") ;
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_LeafAlloc_sum){
  oControl->RepNCts_base.push_back("LeafAlloc") ;
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_RootMass_sum){
  oControl->RepNCts_base.push_back("RootMass") ;
  RepUnits_base.push_back("gC m-2");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_StemMass_sum){
  oControl->RepNCts_base.push_back("StemMass") ;
  RepUnits_base.push_back("gC m-2");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_LeafMass_sum){
  oControl->RepNCts_base.push_back("LeafMass") ;
  RepUnits_base.push_back("gC m-2");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_RootDecay_sum){
  oControl->RepNCts_base.push_back("RootDecay") ;
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if(oControl->RepTs_LeafFall_sum){
  oControl->RepNCts_base.push_back("LeafFall") ;
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(0);
  oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Veget_frac) {
 oControl->RepNCts_base.push_back("p_species");
 RepUnits_base.push_back("fraction");
 oControl->RepVEGts_base.push_back(1);
 oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Stem_Density) {
  oControl->RepNCts_base.push_back("StemDensity_species");
  RepUnits_base.push_back("stem m-2");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Leaf_Area_Index) {
  oControl->RepNCts_base.push_back("LAI_species");
  RepUnits_base.push_back("m2 m-2");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(0);
}
/* if (oControl->RepTs_Stand_Age) {
oControl->RepNCts_base.push_back("StandAge_species");
RepUnits_base.push_back("years");
oControl->RepVEGts_base.push_back(1);
oControl->RepCSTts_base.push_back(0);
}*/
if (oControl->RepTs_Canopy_Conductance) {
 oControl->RepNCts_base.push_back("CanopyConductance_species");
 RepUnits_base.push_back("m s-1");
 oControl->RepVEGts_base.push_back(1);
 oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_GPP) {
  oControl->RepNCts_base.push_back("GPP_species");
  RepUnits_base.push_back("gc m-2 d-1");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_NPP) {
  oControl->RepNCts_base.push_back("NPP_species");
  RepUnits_base.push_back("gC m-2 d-1");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Basal_Area) {
 oControl->RepNCts_base.push_back("BasalArea_species");
 RepUnits_base.push_back("m2");
 oControl->RepVEGts_base.push_back(1);
 oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Tree_Height) {
  oControl->RepNCts_base.push_back("CanopyHeight_species");
  RepUnits_base.push_back("m");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_Root_Mass) {
  oControl->RepNCts_base.push_back("RootMass_species");
  RepUnits_base.push_back("gC m-2");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(0);
}
if (oControl->RepTs_RootFrac1Species) {
  oControl->RepNCts_base.push_back("Root_fL1_species");
  RepUnits_base.push_back("fraction");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(1);
}
if (oControl->RepTs_RootFrac2Species) {
  oControl->RepNCts_base.push_back("Root_fL2_species");
  RepUnits_base.push_back("fraction");
  oControl->RepVEGts_base.push_back(1);
  oControl->RepCSTts_base.push_back(1);
}
}

// Tracking stuff
if(group == "trck"){

  if(oControl->sw_TPD){
    if(oControl->RepTs_Moist_MW1){
      oControl->RepNCts_base.push_back("WaterContent_MobileWater_L1") ;
      RepUnits_base.push_back("m3 m-3");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(1);
    }

    if(oControl->RepTs_Moist_MW2){
      oControl->RepNCts_base.push_back("WaterContent_MobileWater_L2") ;
      RepUnits_base.push_back("m3 m-3");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(1);
    }
  }

  // d2H-related
  if(oControl->sw_2H){

    if (oControl->RepTs_d2Hprecip){
      oControl->RepNCts_trck.push_back("d2H_Precip");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hcanopy_sum){
      oControl->RepNCts_trck.push_back("d2H_IntrcpWater");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hsnowpack){
      oControl->RepNCts_trck.push_back("d2H_Snowpack");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hsnowmelt){
      oControl->RepNCts_trck.push_back("d2H_Snowmelt");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hponding){
      oControl->RepNCts_trck.push_back("d2H_Ponding");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hchannel){
      oControl->RepNCts_trck.push_back("d2H_Stream");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hinfilt){
      oControl->RepNCts_trck.push_back("d2H_Infiltration");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hsoil1){
      oControl->RepNCts_trck.push_back("d2H_Subsurface_L1");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hsoil2){
      oControl->RepNCts_trck.push_back("d2H_Subsurface_L2");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HsoilUp){
      oControl->RepNCts_trck.push_back("d2H_Subsurface_L1L2");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hsoil3){
      oControl->RepNCts_trck.push_back("d2H_Subsurface_L3");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HsoilAv){
      oControl->RepNCts_trck.push_back("d2H_Subsurface_avg");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HGWall){
      oControl->RepNCts_trck.push_back("d2H_Groundwater");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HGWtop){
      oControl->RepNCts_trck.push_back("d2H_WaterTable");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HevapS_sum){
      oControl->RepNCts_trck.push_back("d2H_ET_soil");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HevapI_sum){
      oControl->RepNCts_trck.push_back("d2H_ET_interception");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HevapT_sum){
      oControl->RepNCts_trck.push_back("d2H_ET_transpiration");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2Hcanopy) {
      oControl->RepNCts_trck.push_back("d2H_IntrcpWater_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HevapT) {
      oControl->RepNCts_trck.push_back("d2H_ET_transpiration_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HevapI) {
      oControl->RepNCts_trck.push_back("d2H_ET_interception_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d2HevapS) {
      oControl->RepNCts_trck.push_back("d2H_ET_soil_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }

  // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->RepTs_d2H_MW1){
        oControl->RepNCts_trck.push_back("d2H_MobileWater_L1");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_d2H_MW2){
        oControl->RepNCts_trck.push_back("d2H_MobileWater_L2");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_d2H_TB1){
        oControl->RepNCts_trck.push_back("d2H_TightlyBound_L1");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_d2H_TB2){
        oControl->RepNCts_trck.push_back("d2H_TightlyBound_L2");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
    }
  }

  // d18O-related
  if(oControl->sw_18O){

    if (oControl->RepTs_d18Oprecip){
      oControl->RepNCts_trck.push_back("d18O_Precip");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Ocanopy_sum){
      oControl->RepNCts_trck.push_back("d18O_IntrcpWater");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Osnowpack){
      oControl->RepNCts_trck.push_back("d18O_Snowpack");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Osnowmelt){
      oControl->RepNCts_trck.push_back("d18O_Snowmelt");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Oponding){
      oControl->RepNCts_trck.push_back("d18O_Ponding");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Ochannel){
      oControl->RepNCts_trck.push_back("d18O_Stream");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Oinfilt){
      oControl->RepNCts_trck.push_back("d18O_Infiltration");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Osoil1){
      oControl->RepNCts_trck.push_back("d18O_Subsurface_L1");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Osoil2){
      oControl->RepNCts_trck.push_back("d18O_Subsurface_L2");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OsoilUp){
      oControl->RepNCts_trck.push_back("d18O_Subsurface_L1L2");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Osoil3){
      oControl->RepNCts_trck.push_back("d18O_Subsurface_L3");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OsoilAv){
      oControl->RepNCts_trck.push_back("d18O_Subsurface_avg");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OGWall){
      oControl->RepNCts_trck.push_back("d18O_Groundwater");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OGWtop){
      oControl->RepNCts_trck.push_back("d18O_WaterTable");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OevapS_sum){
      oControl->RepNCts_trck.push_back("d18O_ET_soil");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OevapI_sum){
      oControl->RepNCts_trck.push_back("d18O_ET_interception");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OevapT_sum){
      oControl->RepNCts_trck.push_back("d18O_ET_transpiration");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18Ocanopy) {
      oControl->RepNCts_trck.push_back("d18O_IntrcpWater_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OevapT) {
      oControl->RepNCts_trck.push_back("d18O_ET_transpiration_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OevapI) {
      oControl->RepNCts_trck.push_back("d18O_ET_interception_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_d18OevapS) {
      oControl->RepNCts_trck.push_back("d18O_ET_soil_species");
      RepUnits_trck.push_back("permil");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }

  // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->RepTs_d18O_MW1){
        oControl->RepNCts_trck.push_back("d18O_MobileWater_L1");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_d18O_MW2){
        oControl->RepNCts_trck.push_back("d18O_MobileWater_L2");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_d18O_TB1){
        oControl->RepNCts_trck.push_back("d18O_TightlyBound_L1");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_d18O_TB2){
        oControl->RepNCts_trck.push_back("d18O_TightlyBound_L2");
        RepUnits_trck.push_back("permil");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
    }
  }

    // cCl-related
  if(oControl->sw_Cl){

    if (oControl->RepTs_cClprecip){
      oControl->RepNCts_trck.push_back("cCl_Precip");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClcanopy_sum){
      oControl->RepNCts_trck.push_back("cCl_IntrcpWater");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClsnowpack){
      oControl->RepNCts_trck.push_back("cCl_Snowpack");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClsnowmelt){
      oControl->RepNCts_trck.push_back("cCl_Snowmelt");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClponding){
      oControl->RepNCts_trck.push_back("cCl_Ponding");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClchannel){
      oControl->RepNCts_trck.push_back("cCl_Stream");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClinfilt){
      oControl->RepNCts_trck.push_back("cCl_Infiltration");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClsoil1){
      oControl->RepNCts_trck.push_back("cCl_Subsurface_L1");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClsoil2){
      oControl->RepNCts_trck.push_back("cCl_Subsurface_L2");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClsoilUp){
      oControl->RepNCts_trck.push_back("cCl_Subsurface_L1L2");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClsoil3){
      oControl->RepNCts_trck.push_back("cCl_Subsurface_L3");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClsoilAv){
      oControl->RepNCts_trck.push_back("cCl_Subsurface_avg");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClGWall){
      oControl->RepNCts_trck.push_back("cCl_Groundwater");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClGWtop){
      oControl->RepNCts_trck.push_back("cCl_WaterTable");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_cClcanopy) {
      oControl->RepNCts_trck.push_back("cCl_IntrcpWater_species");
      RepUnits_trck.push_back("micromol L-1");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }

  // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->RepTs_cCl_MW1){
        oControl->RepNCts_trck.push_back("cCl_MobileWater_L1");
        RepUnits_trck.push_back("micromol L-1");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_cCl_MW2){
        oControl->RepNCts_trck.push_back("cCl_MobileWater_L2");
        RepUnits_trck.push_back("micromol L-1");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_cCl_TB1){
        oControl->RepNCts_trck.push_back("cCl_TightlyBound_L1");
        RepUnits_trck.push_back("micromol L-1");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_cCl_TB2){
        oControl->RepNCts_trck.push_back("cCl_TightlyBound_L2");
        RepUnits_trck.push_back("micromol L-1");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
    }
  }

    // Age-related
  if(oControl->sw_Age){

    if (oControl->RepTs_Agecanopy_sum){
      oControl->RepNCts_trck.push_back("Age_IntrcpWater");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Agesnowpack){
      oControl->RepNCts_trck.push_back("Age_Snowpack");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Agesnowmelt){
      oControl->RepNCts_trck.push_back("Age_Snowmelt");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Ageponding){
      oControl->RepNCts_trck.push_back("Age_Ponding");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Agechannel){
      oControl->RepNCts_trck.push_back("Age_Stream");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Ageinfilt){
      oControl->RepNCts_trck.push_back("Age_Infiltration");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Agesoil1){
      oControl->RepNCts_trck.push_back("Age_Subsurface_L1");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Agesoil2){
      oControl->RepNCts_trck.push_back("Age_Subsurface_L2");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgesoilUp){
      oControl->RepNCts_trck.push_back("Age_Subsurface_L1L2");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Agesoil3){
      oControl->RepNCts_trck.push_back("Age_Subsurface_L3");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgesoilAv){
      oControl->RepNCts_trck.push_back("Age_Subsurface_avg");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeGWall){
      oControl->RepNCts_trck.push_back("Age_Groundwater");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeGWtop){
      oControl->RepNCts_trck.push_back("Age_WaterTable");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeevapS_sum){
      oControl->RepNCts_trck.push_back("Age_ET_soil");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeevapI_sum){
      oControl->RepNCts_trck.push_back("Age_ET_interception");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeevapT_sum){
      oControl->RepNCts_trck.push_back("Age_ET_transpiration");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(0);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_Agecanopy) {
      oControl->RepNCts_trck.push_back("Age_IntrcpWater_species");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeevapT) {
      oControl->RepNCts_trck.push_back("Age_ET_transpiration_species");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeevapI) {
      oControl->RepNCts_trck.push_back("Age_ET_interception_species");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }
    if (oControl->RepTs_AgeevapS) {
      oControl->RepNCts_trck.push_back("Age_ET_soil_species");
      RepUnits_trck.push_back("days");
      oControl->RepVEGts_trck.push_back(1);
      oControl->RepCSTts_trck.push_back(0);
    }

  // Two-pores tracking case
    if(oControl->sw_TPD){
      if (oControl->RepTs_Age_MW1){
        oControl->RepNCts_trck.push_back("Age_MobileWater_L1");
        RepUnits_trck.push_back("days");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_Age_MW2){
        oControl->RepNCts_trck.push_back("Age_MobileWater_L2");
        RepUnits_trck.push_back("days");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_Age_TB1){
        oControl->RepNCts_trck.push_back("Age_TightlyBound_L1");
        RepUnits_trck.push_back("days");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
      if (oControl->RepTs_Age_TB2){
        oControl->RepNCts_trck.push_back("Age_TightlyBound_L2");
        RepUnits_trck.push_back("days");
        oControl->RepVEGts_trck.push_back(0);
        oControl->RepCSTts_trck.push_back(0);
      }
    }
  }
}

// ---- Create nc files per  group
// only create those with output variables
if(group == "base" and !(oControl->RepNCts_base.empty())) {
  for (unsigned int i=0; i<oControl->RepNCts_base.size(); i++){
    outvars.push_back(oControl->RepNCts_base[i]);
    outunits.push_back(RepUnits_base[i]);
    outveg.push_back(oControl->RepVEGts_base[i]) ;
    outcst.push_back(oControl->RepCSTts_base[i]) ;

/*    cout <<  oControl->RepNCts_base[i] << " " ;
    cout << RepUnits_base[i] << " " ;
    cout << oControl->RepVEGts_base[i] << " " ;
    cout << oControl->RepCSTts_base[i] << endl ;*/
  }
}
if(group == "trck" and !(oControl->RepNCts_trck.empty())) {
  for (unsigned int i=0; i<oControl->RepNCts_trck.size(); i++){
    outvars.push_back(oControl->RepNCts_trck[i]);
    outunits.push_back(RepUnits_trck[i]);
    outveg.push_back(oControl->RepVEGts_trck[i]) ;
    outcst.push_back(oControl->RepCSTts_trck[i]) ;

    /*cout <<  oControl->RepNCts_trck[i] << " " ;
    cout << RepUnits_trck[i] << " " ;
    cout << oControl->RepVEGts_trck[i] << " " ;
    cout << oControl->RepCSTts_trck[i] << endl ;*/
  }
}

// Get domain info
D_XY = oBasin->getCellSize(); // lateral resolution
START_X = oBasin->getWestCoord();
START_Y = oBasin->getSouthCoord();
// Number of time series cells
N_C = oReport->mask.cells.size();
// only used if outVEG = 1
N_V = oBasin->getNumSpecies();

//NODATA = oBasin->getModelnodata();
outVEG = accumulate(outveg.begin(),outveg.end(),0) ;

//declare variable to store data
REAL8 lats[N_C], lons[N_C], cells[N_C] ;
REAL8 varout[N_C];
// only used if outVEG = 1
UINT4 vegs[N_V] ;
REAL8 varout_veg[N_V][N_C] ;

// cell index and lat and lon values at the central of each cell
for (UINT4 cell = 0; cell < N_C; cell++){
  cells[cell] = cell + 1 ;
  lons[cell] = START_X + D_XY * (oReport->mask.cells[cell].col + 0.5);
  lats[cell] = START_Y + D_XY * (oReport->mask.cells[cell].row + 0.5);
}
for (UINT4 veg = 0; veg < N_V; veg++)
  vegs[veg] = veg ;

//put initial nna values
for(unsigned i = 0; i < N_C; i++){
  varout[i] = sqrt(-1);
  if(outVEG > 0){
    for(unsigned v = 0; v < N_V; v++)
      varout_veg[v][i] = sqrt(-1);
  }
}

//CREATE OUTPUTFILES
try
{

  if (!outvars.empty()){

    //cout << "outVEG = "<< outVEG << endl ;

    if(outVEG == 0){ // No vegetation dimension

      //create the file
      NcFile fileOut(filepath + filename, NcFile::replace);

    // Define the dimensions. NetCDF will hand back an ncDim object for
    // each.
      NcDim cellDim = fileOut.addDim(CELL_NAME, N_C);
      NcDim recDim = fileOut.addDim(REC_NAME);  //adds an unlimited dimension

    // Define the coordinate variables.
      NcVar cellVar = fileOut.addVar(CELL_NAME, ncDouble, cellDim);
      NcVar latVar = fileOut.addVar(LAT_NAME, ncDouble, cellDim);
      NcVar lonVar = fileOut.addVar(LON_NAME, ncDouble, cellDim);
    //NcVar timeVar = fileOut.addVar(REC_NAME, ncDouble, recDim);

    // Define units attributes for coordinate vars. This attaches a
    // text attribute to each of the coordinate variables, containing
    // the units.
      cellVar.putAtt(UNITS, CELL_UNITS);
    //timeVar.putAtt(UNITS, TIME_UNITS);

    // Define the netCDF variables should be reported
    // data.
      vector<NcDim> dimVector;
      dimVector.push_back(recDim);
      dimVector.push_back(cellDim);
      vector<NcDim> dimVector_cst;
      dimVector.push_back(cellDim);

    // Write the coordinate variable data to the file.
      cellVar.putVar(cells);

      vector<size_t> beg_p,cnt_p;
      beg_p.push_back(0);
      beg_p.push_back(0);
      cnt_p.push_back(1);
      cnt_p.push_back(N_C);
      vector<size_t> begC_p,cntC_p;
      beg_p.push_back(0);
      cnt_p.push_back(N_C);

    // Create variables and assign initial record with nodata value
      for (unsigned var = 0; var < outvars.size(); var++){

/*        cout << outvars[var] << endl ;
        cout << outveg[var] << endl ;
        cout << outcst[var] << endl ;*/

        if(outcst[var] == 1){ // Static map
          NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_cst);
          rec.putAtt(UNITS, outunits[var]);
          rec.putVar(begC_p,cntC_p,varout);
        } else { // Tme-varying map
          NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector);
          rec.putAtt(UNITS, outunits[var]);
          //rec.setFill(true, -9999);
          //rec.putAtt(MV, -9999);
          rec.putVar(beg_p,cnt_p,varout);
        }
      }

    // Global attributes
      fileOut.putAtt("title", "Time series of modelled information");
      fileOut.putAtt("source", "EcH2O-iso simulation outputs");

    //created nc file
      cout << "** Successfully created file " << filename << endl;

    } else if(outVEG > 0){ // with vegetation dimension

      //create the file
      NcFile fileOut(filepath + filename, NcFile::replace);

    // Define the dimensions. NetCDF will hand back an ncDim object for
    // each.
      NcDim vegDim = fileOut.addDim(VEG_NAME, N_V);
      NcDim cellDim = fileOut.addDim(CELL_NAME, N_C);
      NcDim recDim = fileOut.addDim(REC_NAME);  //adds an unlimited dimension

    // Define the coordinate variables.
      //NcVar vegVar = fileOut.addVar(VEG_NAME, ncDouble, vegDim);
      NcVar cellVar = fileOut.addVar(CELL_NAME, ncDouble, cellDim);
      NcVar latVar = fileOut.addVar(LAT_NAME, ncDouble, cellDim);
      NcVar lonVar = fileOut.addVar(LON_NAME, ncDouble, cellDim);
      //NcVar timeVar = fileOut.addVar(REC_NAME, ncDouble, recDim);

    // Define units attributes for coordinate vars. This attaches a
    // text attribute to each of the coordinate variables, containing
    // the units.
      cellVar.putAtt(UNITS, CELL_UNITS);
    //timeVar.putAtt(UNITS, TIME_UNITS);
      //vegVar.putAtt(UNITS, VEG_UNITS);
      latVar.putAtt(UNITS, LAT_UNITS);
      lonVar.putAtt(UNITS, LON_UNITS);
      //timeVar.putAtt(UNITS, TIME_UNITS);

      // Write the coordinate variable data to the file.
      //vegVar.putVar(vegs);
      cellVar.putVar(cells);
      latVar.putVar(lats);
      lonVar.putVar(lons);
      //timeVar.putVar(0);


    // Define the netCDF variables should be reported
    // data.
      vector<NcDim> dimVector;
      dimVector.push_back(recDim);
      dimVector.push_back(cellDim);
    // Time series with vegetation dimension.
      vector<NcDim> dimVector_veg;
      dimVector_veg.push_back(recDim);
      dimVector_veg.push_back(vegDim);
      dimVector_veg.push_back(cellDim);
    // "Static" series
      vector<NcDim> dimVector_cst;
      dimVector_cst.push_back(cellDim);
    // "Static" series with vegetation dimension.
      vector<NcDim> dimVector_vegcst;
      dimVector_vegcst.push_back(vegDim);
      dimVector_vegcst.push_back(cellDim);

      vector<size_t> beg_p,cnt_p;
      beg_p.push_back(0);
      beg_p.push_back(0);
      cnt_p.push_back(1);
      cnt_p.push_back(N_C);
    // Time series with vegetation dimension.
      vector<size_t> begV_p,cntV_p;
      begV_p.push_back(0);
      begV_p.push_back(0);
      begV_p.push_back(0);
      cntV_p.push_back(1);
      cntV_p.push_back(N_V);
      cntV_p.push_back(N_C);
      // "Static" series
      vector<size_t> begC_p,cntC_p;
      begC_p.push_back(0);
      cntC_p.push_back(N_C);
      // "Static" series with vegetation dimension.
      vector<size_t> begVC_p,cntVC_p;
      begVC_p.push_back(0);
      begVC_p.push_back(0);
      cntVC_p.push_back(N_V);
      cntVC_p.push_back(N_C);

    // Create variables and assign initial record with nodata value
      for (unsigned var = 0; var < outvars.size(); var++){
        if(outveg[var] == 1){
          if(outcst[var] == 1){ // Static map
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_vegcst);
            rec.putAtt(UNITS, outunits[var]);
            rec.putVar(begVC_p,cntVC_p,varout_veg);
          } else { // Tme-varying map
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_veg);
            rec.putAtt(UNITS, outunits[var]);
            //rec.setFill(true, -9999);
            //rec.putAtt(MV, -9999);
            rec.putVar(begV_p,cntV_p,varout_veg);
          }
        } else {
          if(outcst[var] == 1){ // Static map
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector_cst);
            rec.putAtt(UNITS, outunits[var]);
            rec.putVar(begC_p,cntC_p,varout);
          } else { // Tme-varying map
            NcVar rec = fileOut.addVar(outvars[var], ncDouble, dimVector);
            rec.putAtt(UNITS, outunits[var]);
            //rec.setFill(true, -9999);
            //rec.putAtt(MV, -9999);
            rec.putVar(beg_p,cnt_p,varout);
          }
        }
      }

    // Global attributes
      fileOut.putAtt("title", "Time series of modelled information");
      fileOut.putAtt("source", "EcH2O-iso simulation outputs");

    //created nc file
      cout << "** Successfully created file " << filename << endl;

    }

}  /* else {
    cout << "*** No state variable or fluxe output should be written as nc file!" << endl;
  }*/

  // The file is automatically closed by the destructor. This frees
  // up any internal netCDF resources associated with the file, and
  // flushes any buffers.
  // return 0;

  } catch(NcException& e) {
    cout << e.what() << endl;
    return NC_ERR;
  }

  return EXIT_SUCCESS;

}
