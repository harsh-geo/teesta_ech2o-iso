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
 * Report2maps.cpp
 *
 *  Created on: Aug 19, 2010
 *      Author: Marco.Maneta
 */

#include "Sativa.h"
#include <netcdf>
#include <iostream>
#include <string>
using namespace std;
using namespace netCDF;
using namespace netCDF::exceptions;

// Return this code to the OS in case of failure.
constexpr int NC_ERR=2;

// === Reporting multi-dimensional arrays (using netcdf) ----------------------------------------------------

int Report2Arrays(int nc_init){

  vector<string> groups ;
  string filename ;  
  vector<string> outvars ;
  UINT4 r, c;
  UINT4 N_X = oBasin->getNumCols();
  UINT4 N_Y = oBasin->getNumRows();
  grid *tmp;
  // unit conversion factor (from object to netcdf)
  REAL8 conv_factor ; 

  // Initialize netcdf files for each (flagged) output group
  // + fill up the groups' record of variables to be stored
  if(nc_init == 1){

    cout << endl << "Initializing netcdf outputs..." << endl ;

    // Climate variables (for diagnostic)
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
      oControl->fn_outMaps_Climate, "Climate");
    // Water stores
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
      oControl->fn_outMaps_HydroS, "HydroS");
    // Water fluxes
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
      oControl->fn_outMaps_HydroQ, "HydroQ");
    // Water fluxes cumulated
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
      oControl->fn_outMaps_HydroQacc, "HydroQacc");
    // Energy exchanges and variables
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
      oControl->fn_outMaps_Energy, "Energy");
    // Vegetation fluxes and variables
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
      oControl->fn_outMaps_Vegetation, "Vegetation");
    // Deuterium in water fluxes/stores
    if(oControl->sw_trck && oControl->sw_2H)
      oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
        oControl->fn_outMaps_d2H, "d2H");
    // Oxygen 18 in water fluxes/stores
    if(oControl->sw_trck && oControl->sw_18O)
      oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
        oControl->fn_outMaps_d18O, "d18O");
    // Chloride in water fluxes/stores
    if(oControl->sw_trck && oControl->sw_Cl)
      oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
        oControl->fn_outMaps_cCl, "cCl");
    // Water age in water fluxes/stores
    if(oControl->sw_trck && oControl->sw_Age)
      oReport->ReportMapsNCinit(oControl->path_ResultsFolder, 
        oControl->fn_outMaps_Age, "Age");
  }
  
  groups.clear() ;

  // Fill the temporary groups variables for writing later
  if(!(oControl->RepNC_Climate.empty()))
    groups.push_back("Climate");
  if(!(oControl->RepNC_HydroS.empty()))
    groups.push_back("HydroS");
  if(!(oControl->RepNC_HydroQ.empty()))
    groups.push_back("HydroQ");
  if(!(oControl->RepNC_HydroQacc.empty()))
    groups.push_back("HydroQacc");
  if(!(oControl->RepNC_Energy.empty()))
    groups.push_back("Energy");
  if(!(oControl->RepNC_Vegetation.empty()))
    groups.push_back("Vegetation");
  if(!(oControl->RepNC_d2H.empty()))
    groups.push_back("d2H") ;
  if(!(oControl->RepNC_d18O.empty()))
    groups.push_back("d18O");
  if(!(oControl->RepNC_cCl.empty()))
    groups.push_back("cCl");
  if(!(oControl->RepNC_Age.empty()))
    groups.push_back("Age");

  // Update with timestamp (in seconds since beginning of simulation)
  vector<size_t> begt_p, cntt_p;
  cntt_p.push_back(1);

  //Get using the current_ts_count for the start index of new record 
  vector<size_t> beg_p, cnt_p; 
  beg_p.push_back(oControl->current_ts_count-1);
  beg_p.push_back(0);
  beg_p.push_back(0);
  cnt_p.push_back(1);
  cnt_p.push_back(N_Y);
  cnt_p.push_back(N_X);

  // Loops on groups to get all nc variable, associate with objects and write
  for (unsigned grp = 0; grp < groups.size(); grp++){

    if(groups[grp] == "Climate" && !(oControl->RepNC_Climate.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_Climate ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_Climate.size(); i++){
        outvars.push_back(oControl->RepNC_Climate[i]);
      }
    }

    if(groups[grp] == "HydroS" && !(oControl->RepNC_HydroS.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_HydroS ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_HydroS.size(); i++){
        outvars.push_back(oControl->RepNC_HydroS[i]);
      }
    }

    if(groups[grp] == "HydroQ" && !(oControl->RepNC_HydroQ.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_HydroQ ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_HydroQ.size(); i++){
        outvars.push_back(oControl->RepNC_HydroQ[i]);
      }
    }

    if(groups[grp] == "HydroQacc" && !(oControl->RepNC_HydroQacc.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_HydroQacc ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_HydroQacc.size(); i++){
        outvars.push_back(oControl->RepNC_HydroQacc[i]);
      }
    }

    if(groups[grp] == "Energy" && !(oControl->RepNC_Energy.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_Energy ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_Energy.size(); i++){
        outvars.push_back(oControl->RepNC_Energy[i]);
      }
    }

    if(groups[grp] == "Vegetation" && !(oControl->RepNC_Vegetation.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_Vegetation ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_Vegetation.size(); i++){
        outvars.push_back(oControl->RepNC_Vegetation[i]);
      }
    }

    if(groups[grp] == "d2H" && !(oControl->RepNC_d2H.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_d2H ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_d2H.size(); i++){
        outvars.push_back(oControl->RepNC_d2H[i]);
      }
    }

    if(groups[grp] == "d18O" && !(oControl->RepNC_d18O.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_d18O ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_d18O.size(); i++){
        outvars.push_back(oControl->RepNC_d18O[i]);
      }
    }

    if(groups[grp] == "cCl" && !(oControl->RepNC_cCl.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_cCl ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_cCl.size(); i++){
        outvars.push_back(oControl->RepNC_cCl[i]);
      }
    }

    if(groups[grp] == "Age" && !(oControl->RepNC_Age.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_Age ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNC_Age.size(); i++){
        outvars.push_back(oControl->RepNC_Age[i]);
      }
    }

    // cout << groups[grp] << endl ;
    // cout << filename << endl ;

/*    for (unsigned int i=0; i<outvars.size(); i++)
      cout << outvars[i] << " "; 
    cout << endl ;*/

    try

    {

      //open the Age nc file
      NcFile fileOut(filename, NcFile::write);
      if(fileOut.isNull()){
        cout << "ERROR*** file " << filename << " doesn't exist!" << endl;
        return NC_ERR;
      }

      // -- Record (time) dimension/variable: get and update for each group file
      NcVar timeVar = fileOut.getVar("time");
      NcDim timeDim = fileOut.getDim("time");
      if(timeVar.isNull()){
        cout << "ERROR*** variable time doesn't exist!" << endl;
        return NC_ERR;
      }
      // Update with timestamp (in seconds since beginning of simulation)
      // cout << timeDim.getSize() << endl ;
      //begt_p.clear();
      begt_p.push_back(timeDim.getSize()); // indexing the record location (starts at 0)
      timeVar.putVar(begt_p, cntt_p, &oControl->current_t_step);

      // Get the variable to be updated
      NcVar curVar ;
      string varname ;
      stringstream name ;

      // Loop on variables of each group
      for (unsigned var = 0; var < outvars.size(); var++){

        // Prepare the variable name, fetch it from the file
        varname = outvars[var];
        curVar = fileOut.getVar(varname);
        if(curVar.isNull()){
          cout << "ERROR*** variable "<< varname << " doesn't exist!" << endl;
          return NC_ERR;
        }

        conv_factor = 1 ;

        // -------------------------------------------------
        // Find the corresponding value matrix

        // --- Climatic inputs
        if(varname == "Ldown")
          tmp = oAtmosphere->getIncomingLongWave() ;
        if(varname == "Sdown")
          tmp = oAtmosphere->getIncomingShortWave() ;
        if(varname == "Precip")
          tmp = oAtmosphere->getPrecipitation();
        if(varname == "RelHum")
          tmp = oAtmosphere->getRelativeHumidty();
        if(varname == "WindSpeed")
          tmp = oAtmosphere->getWindSpeed();
        if(varname == "AirTemp_avg")
          tmp = oAtmosphere->getTemperature();
        if(varname == "AirTemp_min")
          tmp = oAtmosphere->getMinTemperature();
        if(varname == "AirTemp_max")
          tmp = oAtmosphere->getMaxTemperature();

        // --- Hydro storage
        if(varname == "CanopyStorage")
          tmp = oBasin->getCanopyStorage() ;
        // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) {         
          name << "CanopyStorage_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getCanopyWaterStor(s)  ;
          name.str("");
        }
        if(varname == "SnowWaterEquiv")
          tmp = oBasin->getSnowWaterEquiv() ;
        if(varname == "IsSaturated")
          tmp = oBasin->getSatArea() ;
        if(varname == "Ponding")
          tmp = oBasin->getPondingWater() ;
        if(varname == "Stream")
          tmp = oBasin->getChannelWater() ;
        if(varname == "WaterContent_avg")
          tmp = oBasin->getSoilMoist_av() ;
        if(varname == "WaterContent_L1L2")
          tmp = oBasin->getSoilMoist_12() ;
        if(varname == "WaterContent_L1")
          tmp = oBasin->getSoilMoist1() ;
        if(varname == "WaterContent_L2")
          tmp = oBasin->getSoilMoist2() ;
        if(varname == "WaterContent_L3")
          tmp = oBasin->getSoilMoist3() ;
        if(varname == "WaterTableDepth")
          tmp = oBasin->getWaterTableDepth() ;
        if(varname == "WaterTableDepth_perched")
          tmp = oBasin->getWaterTableDepth2() ;
        if(varname == "SaturationDeficit")
          tmp = oBasin->getSaturationDeficit() ;
        if(varname == "Groundwater")
          tmp = oBasin->getGrndWater() ;
        if (varname == "FieldCapacity_L1")
          tmp = oBasin->getFieldCapacityL1() ;
        if (varname == "FieldCapacity_L2")
          tmp = oBasin->getFieldCapacityL2() ;
        if (varname == "FieldCapacity_L3")
          tmp = oBasin->getFieldCapacityL3() ;
        if(varname == "WaterContent_MobileWater_L1")
          tmp = oBasin->getMoistureMW1() ;
        if(varname == "WaterContent_MobileWater_L2")
          tmp = oBasin->getMoistureMW2() ;

        // Hydro fluxes out
        if(varname == "Streamflow"){
          tmp = oBasin->getStreamflow();
          conv_factor = 1 ; // to keep m3.s-1 (all other flux are bump up to *.d-1)
        }
        if(varname == "ET_total"){
          tmp = oBasin->getEvaporation() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "ET_transpiration"){
          tmp = oBasin->getTranspiration_all() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "ET_transpi_L1"){
          tmp = oBasin->getFluxTranspiL1() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "ET_transpi_L2"){
          tmp = oBasin->getFluxTranspiL2() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "ET_transpi_L3"){
          tmp = oBasin->getFluxTranspiL3() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "ET_interception"){
          tmp = oBasin->getEvaporationI_all() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "ET_soil"){
          tmp = oBasin->getEvaporationS_all() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Leakage"){
          tmp = oBasin->getFluxLeakage() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) { 

          name << "ET_total_species" << s ;
          if(varname == name.str()) {     
            tmp = oBasin->getETspecies(s) ;
            conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
          }
          name.str("");

          name << "ET_transpiration_species" << s ;
          if(varname == name.str()){
            tmp = oBasin->getTranspiration(s) ;
            conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
          }
          name.str("");

          name << "ET_interception_species" << s ;
          if(varname == name.str()){
            tmp = oBasin->getEinterception(s) ;
            conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
          }
          name.str("");

          name << "ET_soil_species" << s ;
          if(varname == name.str()){
            tmp = oBasin->getEsoil(s) ;
            conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
          }
          name.str("");
        }

    // Internal vertical fluxes
        if(varname == "Throughfall"){
          tmp = oBasin->getFluxThroughfall() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Snowmelt"){
          tmp = oBasin->getFluxSnowmelt();
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Infiltration"){
          tmp = oBasin->getFluxInfilt() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Infiltration_Capacity"){
          tmp = oBasin->getInfiltCap();
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Percol_to_L2"){
          tmp = oBasin->getFluxPercolL2() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Percol_to_L3"){
          tmp = oBasin->getFluxPercolL3() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Recharge"){
          tmp = oBasin->getFluxRecharge() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "GW_to_Stream"){
          tmp = oBasin->getFluxGWtoChn() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Runoff_to_Stream"){
          tmp = oBasin->getFluxSrftoChn() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Exfiltration"){
          tmp = oBasin->getFluxExfilt() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Return_to_L1"){
          tmp = oBasin->getFluxL2toL1() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Return_to_L2"){
          tmp = oBasin->getFluxL3toL2() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }

    // Internal lateral fluxes
        if(varname == "Runon_from_upstream"){
          tmp = oBasin->getFluxLattoSrf() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Stream_from_upstream"){
          tmp = oBasin->getFluxLattoChn() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "GWflow_from_upstream"){
          tmp = oBasin->getFluxLattoGW() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Runoff_to_downstream"){
          tmp = oBasin->getFluxSrftoLat() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "Stream_to_downstream"){
          tmp = oBasin->getFluxChntoLat() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }
        if(varname == "GWflow_to_downstream"){
          tmp = oBasin->getFluxGWtoLat() ;
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        }

    // Cumulative values
        if(varname == "ET_transpiration_acc")
          tmp = oBasin->getAccEvaporationT() ;
        if(varname == "ET_transpi_L1_acc")
          tmp = oBasin->getAccTranspiL1() ;
        if(varname == "ET_transpi_L2_acc")
          tmp = oBasin->getAccTranspiL2() ;
        if(varname == "ET_transpi_L3_acc")
          tmp = oBasin->getAccTranspiL3() ;
        if(varname == "ET_interception_acc")
          tmp = oBasin->getAccEvaporationI() ;
        if(varname == "ET_soil_acc")
          tmp = oBasin->getAccEvaporationS() ;
        if(varname == "Leakage_acc")
          tmp = oBasin->getAccLeakage() ;
        if(varname == "Infiltration_acc")
          tmp = oBasin->getAccInfilt() ;
        if(varname == "Percol_to_L2_acc")
          tmp = oBasin->getAccPercolL2() ;
        if(varname == "Percol_to_L3_acc")
          tmp = oBasin->getAccPercolL3() ;
        if(varname == "Recharge_acc")
          tmp = oBasin->getAccRecharge() ;
        if(varname == "GW_to_Stream_acc")
          tmp = oBasin->getAccGWtoChn() ;
        if(varname == "Runoff_to_Stream_acc")
          tmp = oBasin->getAccSrftoChn() ;
        if(varname == "Exfiltration_acc")
          tmp = oBasin->getAccExfilt() ;
        if(varname == "Return_to_L1_acc")
          tmp = oBasin->getAccL2toL1() ;
        if(varname == "Return_to_L2_acc")
          tmp = oBasin->getAccL3toL2() ;
        if(varname == "Runon_from_upstream_acc")
          tmp = oBasin->getAccLattoSrf() ;
        if(varname == "Stream_from_upstream_acc")
          tmp = oBasin->getAccLattoChn() ;
        if(varname == "GWflow_from_upstream_acc")
          tmp = oBasin->getAccLattoGW() ;
        if(varname == "Runoff_to_downstream_acc")
          tmp = oBasin->getAccSrftoLat() ;
        if(varname == "Stream_to_downstream_acc")
          tmp = oBasin->getAccChntoLat() ;
        if(varname == "GWflow_to_downstream_acc")
          tmp = oBasin->getAccGWtoLat() ;

    // Energy flux / state
        if(varname == "NetRad_srf")
          tmp = oBasin->getNetRad_srf();
        if(varname == "NetRad_veg")
          tmp = oBasin->getNetRad_veg();
        if(varname == "NetRad_tot")
          tmp = oBasin->getNetRad_tot();
        if(varname == "LatentHeat_srf")
          tmp = oBasin->getLatheat_srf();
        if(varname == "LatentHeat_veg")
          tmp = oBasin->getLatheat_veg() ;
        if(varname == "LatentHeat_tot")
          tmp = oBasin->getLatheat_tot() ;
        if(varname == "SensibleHeat_srf")
          tmp = oBasin->getSensHeat_srf() ;
        if(varname == "SensibleHeat_veg")
          tmp = oBasin->getSensHeat_veg() ;
        if(varname == "SensibleHeat_tot")
          tmp = oBasin->getSensHeat_tot() ;
        if(varname == "GroundHeat")
          tmp = oBasin->getGrndHeat();
        if(varname == "SnowHeat")
          tmp = oBasin->getSnwHeat() ;
        if(varname == "SoilTemp")
          tmp = oBasin->getSoilTemp() ;
        if(varname == "SkinTemp")
          tmp = oBasin->getSkinTemp() ;
            // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) { 

          name << "CanopyTemp_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getCanopyTemp(s)  ;
          name.str("");

          name << "NetRad_veg_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getCanopyNetRad(s)  ;
          name.str("");

          name << "LatentHeat_veg_Eintercp_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getCanopyLatHeatE(s)  ;
          name.str("");

          name << "LatentHeat_veg_Etranspi_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getCanopyLatHeatT(s)  ;
          name.str("");

          name << "SensibleHeat_veg_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getCanopySensHeat(s)  ;
          name.str("");
        }

    // Vegetation fluxes / state
        if(varname == "GPP"){
          tmp = oBasin->getGPP_all() ;
          conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        }
        if(varname == "NPP"){
          tmp = oBasin->getNPP_all() ;
          conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        }
        if(varname == "RootAlloc"){
          tmp = oBasin->getRootAlloc_all() ;
          conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        }
        if(varname == "StemAlloc"){
          tmp = oBasin->getStemAlloc_all() ;
          conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        }
        if(varname == "LeafAlloc"){
          tmp = oBasin->getLeafAlloc_all() ;
          conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        }
        if(varname == "RootMass")
          tmp = oBasin->getRootMass_all() ;
        if(varname == "StemMass")
          tmp = oBasin->getStemMass_all() ;
        if(varname == "LeafMass")
          tmp = oBasin->getLeafMass_all() ;
        if(varname == "RootDecay"){
          tmp = oBasin->getRootDecay_all() ;
          conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        }
        if(varname == "LeafFall"){
          tmp = oBasin->getLeafFall_all() ;
          conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        }
    // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) { 

          name << "p_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getVegetFrac(s) ;
          name.str("");

          name << "StemDensity_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getStemDensity(s) ;
          name.str("");

          name << "LAI_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getLAI(s) ;
          name.str("");

          name << "StandAge_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getStandAge(s) ;
          name.str("");

          name << "CanopyConductance_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getCanopyCond(s) ;
          name.str("");

          name << "GPP_species" << s ;
          if(varname == name.str()){
            tmp = oBasin->getGPP(s) ;
            conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
          }
          name.str("");

          name << "NPP_species" << s ;
          if(varname == name.str()){
            tmp = oBasin->getNPP(s) ;
            conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
          }
          name.str("");

          name << "BasalArea_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getBasalArea(s) ;
          name.str("");

          name << "CanopyHeight_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getTreeHeight(s) ;
          name.str("");

          name << "RootMass_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getRootMass(s)  ;
          name.str("");

          name << "Root_fL1_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getRootFrac1(s) ;
          name.str("");

          name << "Root_fL2_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getRootFrac2(s) ;
          name.str("");
        }
        if(varname == "RootZone_kL1")
          tmp = oBasin->getProotzoneL1() ;
        if(varname == "RootZone_kL2")
          tmp = oBasin->getProotzoneL2() ;
        if(varname == "RootZone_kL3")
          tmp = oBasin->getProotzoneL3() ;

        // --- Deuterium
        if(varname == "d2H_Precip")
          tmp = oAtmosphere->getd2Hprecip() ;
        if(varname == "d2H_IntrcpWater")
          tmp = oTracking->getd2Hcanopy_sum() ;
        if(varname == "d2H_Snowpack")
          tmp = oTracking->getd2Hsnowpack() ;
        if(varname == "d2H_Snowmelt")
          tmp = oTracking->getd2Hsnowmelt();
        if(varname == "d2H_Ponding")
          tmp = oTracking->getd2Hponding() ;
        if(varname == "d2H_Stream")
          tmp = oTracking->getd2Hchannel() ;
        if(varname == "d2H_Infiltration")
          tmp = oTracking->getd2Hinfilt();
        if(varname == "d2H_Subsurface_L1L2")
          tmp = oTracking->getd2Hsoil_12() ;
        if(varname == "d2H_Subsurface_L1")
          tmp = oTracking->getd2Hsoil1() ;
        if(varname == "d2H_Subsurface_L2")
          tmp = oTracking->getd2Hsoil2() ;
        if(varname == "d2H_Subsurface_L3")
          tmp = oTracking->getd2Hsoil3() ;
        if(varname == "d2H_Subsurface_avg")
          tmp = oTracking->getd2Hsoil_Av() ;
        if(varname == "d2H_Groundwater")
          tmp = oTracking->getd2HGWall() ;
        if(varname == "d2H_WaterTable")
          tmp = oTracking->getd2HGWtop() ;
        if(varname == "d2H_ET_soil")
          tmp = oTracking->getd2HevapS_sum() ;
        if(varname == "d2H_ET_interception")
          tmp = oTracking->getd2HevapI_sum();
        if(varname == "d2H_ET_tranpiration")
          tmp = oTracking->getd2HevapT_sum();
/*        if(varname == "d2H_GW_to_Stream")
          tmp = oTracking->getd2HGWtoChn() ;
        if(varname == "d2H_Runoff_to_Stream")
          tmp = oTracking->getd2HSrftoChn() ;*/
        if(varname == "d2H_Recharge")
          tmp = oTracking->getd2Hrecharge() ;
        if(varname == "d2H_MobileWater_L1")
          tmp = oTracking->getd2H_MW1() ;
        if(varname == "d2H_MobileWater_L2")
          tmp = oTracking->getd2H_MW2() ;
        if(varname == "d2H_TightlyBound_L1")
          tmp = oTracking->getd2H_TB1() ;
        if(varname == "d2H_TightlyBound_L2")
          tmp = oTracking->getd2H_TB2() ;
    // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) { 

          name << "d2H_ET_interception_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd2HevapI(s);
          name.str("");

          name << "d2H_ET_transpi_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd2HevapT(s);
          name.str("");

          name << "d2H_ET_soil_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd2HevapS(s);
          name.str("");

          name << "d2H_IntrcpWater_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd2Hcanopy(s)  ;
          name.str("");

        }

        // -- Oxygen 18
        if(varname == "d18O_Precip")
          tmp = oAtmosphere->getd18Oprecip() ;
        if(varname == "d18O_IntrcpWater")
          tmp = oTracking->getd18Ocanopy_sum() ;
        if(varname == "d18O_Snowpack")
          tmp = oTracking->getd18Osnowpack() ;
        if(varname == "d18O_Snowmelt")
          tmp = oTracking->getd18Osnowmelt();
        if(varname == "d18O_Ponding")
          tmp = oTracking->getd18Oponding() ;
        if(varname == "d18O_Stream")
          tmp = oTracking->getd18Ochannel() ;
        if(varname == "d18O_Infiltration")
          tmp = oTracking->getd18Oinfilt();
        if(varname == "d18O_Subsurface_L1L2")
          tmp = oTracking->getd18Osoil_12() ;
        if(varname == "d18O_Subsurface_L1")
          tmp = oTracking->getd18Osoil1() ;
        if(varname == "d18O_Subsurface_L2")
          tmp = oTracking->getd18Osoil2() ;
        if(varname == "d18O_Subsurface_L3")
          tmp = oTracking->getd18Osoil3() ;
        if(varname == "d18O_Subsurface_avg")
          tmp = oTracking->getd18Osoil_Av() ;
        if(varname == "d18O_Groundwater")
          tmp = oTracking->getd18OGWall() ;
        if(varname == "d18O_WaterTable")
          tmp = oTracking->getd18OGWtop() ;
        if(varname == "d18O_ET_soil")
          tmp = oTracking->getd18OevapS_sum() ;
        if(varname == "d18O_ET_interception")
          tmp = oTracking->getd18OevapI_sum();
        if(varname == "d18O_ET_tranpiration")
          tmp = oTracking->getd18OevapT_sum();
/*        if(varname == "d18O_GW_to_Stream")
          tmp = oTracking->getd18OGWtoChn() ;
        if(varname == "d18O_Runoff_to_Stream")
          tmp = oTracking->getd18OSrftoChn() ;*/
        if(varname == "d18O_Recharge")
          tmp = oTracking->getd18Orecharge() ;
        if(varname == "d18O_MobileWater_L1")
          tmp = oTracking->getd18O_MW1() ;
        if(varname == "d18O_MobileWater_L2")
          tmp = oTracking->getd18O_MW2() ;
        if(varname == "d18O_TightlyBound_L1")
          tmp = oTracking->getd18O_TB1() ;
        if(varname == "d18O_TightlyBound_L2")
          tmp = oTracking->getd18O_TB2() ;
    // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) { 

          name << "d18O_ET_interception_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd18OevapI(s);
          name.str("");

          name << "d18O_ET_transpi_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd18OevapT(s);
          name.str("");

          name << "d18O_ET_soil_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd18OevapS(s);
          name.str("");

          name << "d18O_IntrcpWater_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getd18Ocanopy(s)  ;
          name.str("");

        }

// -- Cloride
        if(varname == "cCl_Precip")
          tmp = oAtmosphere->getcClprecip() ;
        if(varname == "cCl_IntrcpWater")
          tmp = oTracking->getcClcanopy_sum() ;
        if(varname == "cCl_Snowpack")
          tmp = oTracking->getcClsnowpack() ;
        if(varname == "cCl_Snowmelt")
          tmp = oTracking->getcClsnowmelt();
        if(varname == "cCl_Ponding")
          tmp = oTracking->getcClponding() ;
        if(varname == "cCl_Stream")
          tmp = oTracking->getcClchannel() ;
        if(varname == "cCl_Infiltration")
          tmp = oTracking->getcClinfilt();
        if(varname == "cCl_Subsurface_L1L2")
          tmp = oTracking->getcClsoil_12() ;
        if(varname == "cCl_Subsurface_L1")
          tmp = oTracking->getcClsoil1() ;
        if(varname == "cCl_Subsurface_L2")
          tmp = oTracking->getcClsoil2() ;
        if(varname == "cCl_Subsurface_L3")
          tmp = oTracking->getcClsoil3() ;
        if(varname == "cCl_Subsurface_avg")
          tmp = oTracking->getcClsoil_Av() ;
        if(varname == "cCl_Groundwater")
          tmp = oTracking->getcClGWall() ;
        if(varname == "cCl_WaterTable")
          tmp = oTracking->getcClGWtop() ;
/*        if(varname == "cCl_GW_to_Stream")
          tmp = oTracking->getcClGWtoChn() ;
        if(varname == "cCl_Runoff_to_Stream")
          tmp = oTracking->getcClSrftoChn() ;*/
        if(varname == "cCl_Recharge")
          tmp = oTracking->getcClrecharge() ;
        if(varname == "cCl_MobileWater_L1")
          tmp = oTracking->getcCl_MW1() ;
        if(varname == "cCl_MobileWater_L2")
          tmp = oTracking->getcCl_MW2() ;
        if(varname == "cCl_TightlyBound_L1")
          tmp = oTracking->getcCl_TB1() ;
        if(varname == "cCl_TightlyBound_L2")
          tmp = oTracking->getcCl_TB2() ;
    // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) { 

          name << "cCl_IntrcpWater_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getcClcanopy(s)  ;
          name.str("");

        }

      // --- Ages
        if(varname == "Age_IntrcpWater")
          tmp = oTracking->getAgecanopy_sum() ;
        if(varname == "Age_Snowpack")
          tmp = oTracking->getAgesnowpack() ;
        if(varname == "Age_Snowmelt")
          tmp = oTracking->getAgesnowmelt();
        if(varname == "Age_Ponding")
          tmp = oTracking->getAgeponding() ;
        if(varname == "Age_Stream")
          tmp = oTracking->getAgechannel() ;
        if(varname == "Age_Infiltration")
          tmp = oTracking->getAgeinfilt();
        if(varname == "Age_Subsurface_L1L2")
          tmp = oTracking->getAgesoil_12() ;
        if(varname == "Age_Subsurface_L1")
          tmp = oTracking->getAgesoil1() ;
        if(varname == "Age_Subsurface_L2")
          tmp = oTracking->getAgesoil2() ;
        if(varname == "Age_Subsurface_L3")
          tmp = oTracking->getAgesoil3() ;
        if(varname == "Age_Subsurface_avg")
          tmp = oTracking->getAgesoil_Av() ;
        if(varname == "Age_Groundwater")
          tmp = oTracking->getAgeGWall() ;
        if(varname == "Age_WaterTable")
          tmp = oTracking->getAgeGWtop() ;
        if(varname == "Age_ET_soil")
          tmp = oTracking->getAgeevapS_sum() ;
        if(varname == "Age_ET_interception")
          tmp = oTracking->getAgeevapI_sum();
        if(varname == "Age_ET_tranpiration")
          tmp = oTracking->getAgeevapT_sum();
        if(varname == "Age_GW_to_Stream")
          tmp = oTracking->getAgeGWtoChn() ;
        if(varname == "Age_Runoff_to_Stream")
          tmp = oTracking->getAgeSrftoChn() ;
        if(varname == "Age_Recharge")
          tmp = oTracking->getAgerecharge() ;
        if(varname == "Age_MobileWater_L1")
          tmp = oTracking->getAge_MW1() ;
        if(varname == "Age_MobileWater_L2")
          tmp = oTracking->getAge_MW2() ;
        if(varname == "Age_MobileWater_L1L2")
          tmp = oTracking->getAge_MW12() ;
        if(varname == "Age_TightlyBound_L1")
          tmp = oTracking->getAge_TB1() ;
        if(varname == "Age_TightlyBound_L2")
          tmp = oTracking->getAge_TB2() ;
        if(varname == "Age_TightlyBound_L1L2")
          tmp = oTracking->getAge_TB12() ;

    // Species by species
        for (int s = 0; s < oControl->NumSpecs; s++) { 

          name << "Age_ET_interception_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getAgeevapI(s);
          name.str("");

          name << "Age_ET_transpi_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getAgeevapT(s);
          name.str("");

          name << "Age_ET_soil_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getAgeevapS(s);
          name.str("");

          name << "Age_IntrcpWater_species" << s ;
          if(varname == name.str())
            tmp = oBasin->getAgecanopy(s)  ;
          name.str("");

        }

      // -------------------------------------------------

    // Matrix to be written
        REAL8 varout[N_Y][N_X] ;
    // fill up with nan by default
        std::fill(*varout, *varout + N_X*N_Y, sqrt(-1));
    // fill up in domain cells only
        // + reverting latitude indices and unit conversion factor
        for (unsigned int j = 0; j < oBasin->getSortedGrid().cells.size(); j++) {
          r = oBasin->getSortedGrid().cells[j].row;
          c = oBasin->getSortedGrid().cells[j].col;
          // For Precip signatures, check there is Precip 
          if(varname =="d2H_Precip" or varname=="d18O_Precip" or
            varname=="cCl_Precip"){
            if(oAtmosphere->getPrecipitation()->matrix[r][c]<RNDOFFERR)
              varout[N_Y-r-1][c] = sqrt(-1) ;
            else
              varout[N_Y-r-1][c] = tmp->matrix[r][c]*conv_factor;  

          } else // most cases 
            varout[N_Y-r-1][c] = tmp->matrix[r][c]*conv_factor;
        }   

    // Finally update variable  
        curVar.putVar(beg_p,cnt_p,varout);

    } // End loop on variables

    // close of nc takes place in destructor
    //return 0;
    } // End try
    catch(NcException& e)
    {
      e.what();
      cout<<"NetCDF warning! (you've probably done something wrong...)"<<endl;    
      return NC_ERR;
    }  
  }

  return EXIT_SUCCESS;
}



