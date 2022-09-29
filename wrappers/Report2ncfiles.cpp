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

int Report2ncMaps(int nc_init){

  UINT4 r, c;
  UINT4 N_X = oBasin->getNumCols();
  UINT4 N_Y = oBasin->getNumRows();
  UINT4 N_V = oControl->NumSpecs ;

  // Local stuff
  string filename ;
  vector<string> groups ;
  vector<string> outvars ;
  vector<int> outveg, outcst ;
  grid *tmp = {};
  vector<grid*> tmp_veg ;
  // unit conversion factor (from object to netcdf)
  REAL8 conv_factor ;

  // Initialize netcdf files for each (flagged) output group
  // + fill up the groups' record of variables to be stored
  if(nc_init == 1){

    try{
      cout << endl << "Initializing netcdf output maps..." << endl ;

      // Climate variables (for diagnostic)

      if(oControl->fn_outMaps_clim.length() > 0)
	oReport->ReportMapsNCinit(oControl->path_ResultsFolder,
				  oControl->fn_outMaps_clim, "Climate");
      else
	throw string("No output file name for climate maps...");

    // Water stores
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder,
      oControl->fn_outMaps_hydroS, "HydroS");
    // Water fluxes
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder,
      oControl->fn_outMaps_hydroQ, "HydroQ");
    // Water fluxes cumulated
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder,
      oControl->fn_outMaps_hydroQacc, "HydroQacc");
    // Energy exchanges and variables
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder,
      oControl->fn_outMaps_energy, "Energy");
    // Vegetation fluxes and variables
    oReport->ReportMapsNCinit(oControl->path_ResultsFolder,
      oControl->fn_outMaps_vegetation, "Vegetation");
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
        oControl->fn_outMaps_age, "Age");

   }catch(const std::exception &e){
    cout << e.what() << endl;
    throw;
  }
  }

  groups.clear() ;

  // Fill the temporary groups variables for writing later
  if(!(oControl->RepNCmaps_clim.empty()))
    groups.push_back("Climate");
  if(!(oControl->RepNCmaps_hydroS.empty()))
    groups.push_back("HydroS");
  if(!(oControl->RepNCmaps_hydroQ.empty()))
    groups.push_back("HydroQ");
  if(!(oControl->RepNCmaps_hydroQacc.empty()))
    groups.push_back("HydroQacc");
  if(!(oControl->RepNCmaps_energy.empty()))
    groups.push_back("Energy");
  if(!(oControl->RepNCmaps_vegetation.empty()))
    groups.push_back("Vegetation");
  if(!(oControl->RepNCmaps_d2H.empty()))
    groups.push_back("d2H") ;
  if(!(oControl->RepNCmaps_d18O.empty()))
    groups.push_back("d18O");
  if(!(oControl->RepNCmaps_cCl.empty()))
    groups.push_back("cCl");
  if(!(oControl->RepNCmaps_age.empty()))
    groups.push_back("Age");

  //Get using the current_ts_count for the start index of new record
  vector<size_t> beg_p, cnt_p;
  beg_p.push_back(oControl->current_ts_count-1);
  //cout << (oControl->current_t_step-oControl->reportMap_start)/oControl->reportMap_times << endl;
  //beg_p.push_back((oControl->current_t_step-oControl->reportMap_start)/oControl->reportMap_times);
  beg_p.push_back(0);
  beg_p.push_back(0);
  cnt_p.push_back(1);
  cnt_p.push_back(N_Y);
  cnt_p.push_back(N_X);
  // Maps with vegetation dimension.
  vector<size_t> begV_p,cntV_p;
  begV_p.push_back(oControl->current_ts_count-1);
  //beg_p.push_back((oControl->current_t_step-oControl->reportMap_start)/oControl->reportMap_times);
  begV_p.push_back(0);
  begV_p.push_back(0);
  begV_p.push_back(0);
  cntV_p.push_back(1);
  cntV_p.push_back(N_V);
  cntV_p.push_back(N_Y);
  cntV_p.push_back(N_X);
  // "Static" maps (root fraction, field capacity...)
  vector<size_t> begC_p,cntC_p;
  begC_p.push_back(0);
  begC_p.push_back(0);
  cntC_p.push_back(N_Y);
  cntC_p.push_back(N_X);
  // "Static" maps with vegetation dimension (root fraction)
  vector<size_t> begVC_p,cntVC_p;
  begVC_p.push_back(0);
  begVC_p.push_back(0);
  begVC_p.push_back(0);
  cntVC_p.push_back(N_V);
  cntVC_p.push_back(N_Y);
  cntVC_p.push_back(N_X);


  // Loops on groups to get all nc variable, associate with objects and write
  for (unsigned grp = 0; grp < groups.size(); grp++){

    outvars.clear();
    outveg.clear();
    outcst.clear();

    if(groups[grp] == "Climate" && !(oControl->RepNCmaps_clim.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_clim ;
      for (unsigned int i=0; i<oControl->RepNCmaps_clim.size(); i++){
        outvars.push_back(oControl->RepNCmaps_clim[i]);
        outveg.push_back(0);
        outcst.push_back(0);
      }
    }

    if(groups[grp] == "HydroS" && !(oControl->RepNCmaps_hydroS.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_hydroS ;
      for (unsigned int i=0; i<oControl->RepNCmaps_hydroS.size(); i++){
        outvars.push_back(oControl->RepNCmaps_hydroS[i]);
        outveg.push_back(oControl->RepVEGmaps_hydroS[i]);
        outcst.push_back(oControl->RepCSTmaps_hydroS[i]);
      }
    }

    if(groups[grp] == "HydroQ" && !(oControl->RepNCmaps_hydroQ.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_hydroQ ;
      for (unsigned int i=0; i<oControl->RepNCmaps_hydroQ.size(); i++){
        outvars.push_back(oControl->RepNCmaps_hydroQ[i]);
        outveg.push_back(oControl->RepVEGmaps_hydroQ[i]);
        outcst.push_back(0); // always dynamic
      }
    }

    if(groups[grp] == "HydroQacc" && !(oControl->RepNCmaps_hydroQacc.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_hydroQacc ;
      for (unsigned int i=0; i<oControl->RepNCmaps_hydroQacc.size(); i++){
        outvars.push_back(oControl->RepNCmaps_hydroQacc[i]);
        outveg.push_back(0); // always dynamic
        outcst.push_back(0); // always dynamic
      }
    }

    if(groups[grp] == "Energy" && !(oControl->RepNCmaps_energy.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_energy ;
      for (unsigned int i=0; i<oControl->RepNCmaps_energy.size(); i++){
        outvars.push_back(oControl->RepNCmaps_energy[i]);
        outveg.push_back(oControl->RepVEGmaps_energy[i]);
        outcst.push_back(0); // always dynamic
      }
    }

    if(groups[grp] == "Vegetation" && !(oControl->RepNCmaps_vegetation.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_vegetation ;
      for (unsigned int i=0; i<oControl->RepNCmaps_vegetation.size(); i++){
        outvars.push_back(oControl->RepNCmaps_vegetation[i]);
        outveg.push_back(oControl->RepVEGmaps_vegetation[i]);
        outcst.push_back(oControl->RepCSTmaps_vegetation[i]);
      }
    }

    if(groups[grp] == "d2H" && !(oControl->RepNCmaps_d2H.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_d2H ;
      for (unsigned int i=0; i<oControl->RepNCmaps_d2H.size(); i++){
        outvars.push_back(oControl->RepNCmaps_d2H[i]);
        outveg.push_back(oControl->RepVEGmaps_d2H[i]);
        outcst.push_back(0); // always dynamic
      }
    }

    if(groups[grp] == "d18O" && !(oControl->RepNCmaps_d18O.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_d18O ;
      for (unsigned int i=0; i<oControl->RepNCmaps_d18O.size(); i++){
        outvars.push_back(oControl->RepNCmaps_d18O[i]);
        outveg.push_back(oControl->RepVEGmaps_d18O[i]);
        outcst.push_back(0); // always dynamic
      }
    }

    if(groups[grp] == "cCl" && !(oControl->RepNCmaps_cCl.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_cCl ;
      for (unsigned int i=0; i<oControl->RepNCmaps_cCl.size(); i++){
        outvars.push_back(oControl->RepNCmaps_cCl[i]);
        outveg.push_back(oControl->RepVEGmaps_cCl[i]);
        outcst.push_back(0); // always dynamic
      }
    }

    if(groups[grp] == "Age" && !(oControl->RepNCmaps_age.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outMaps_age ;
      for (unsigned int i=0; i<oControl->RepNCmaps_age.size(); i++){
        outvars.push_back(oControl->RepNCmaps_age[i]);
        outveg.push_back(oControl->RepVEGmaps_age[i]);
        outcst.push_back(0); // always dynamic
      }
    }

    // -- Open netcdf file and

    try

    {

      //open the Age nc file
      NcFile fileOut(filename, NcFile::write);
      if(fileOut.isNull()){
        cout << "ERROR*** file " << filename << " doesn't exist!" << endl;
        return NC_ERR;
      }

      /* BUGGY for now, leaving the time dimension without real timestamps values
      // -- Record (time) dimension/variable: get and update for each group file
      NcVar timeVar = fileOut.getVar("time");
      NcDim timeDim = fileOut.getDim("time");
      if(timeVar.isNull()){
        cout << "ERROR*** variable time doesn't exist!" << endl;
        return NC_ERR;
      }
      // Update with timestamp (in seconds since beginning of simulation)
      cout << timeDim.getSize() << endl ;
      //begt_p.clear();
      vector<size_t> begt_p, cntt_p;
      cntt_p.push_back(1);
      begt_p.push_back(timeDim.getSize()) ;
      if(timeDim.getSize() > 1){
        timeVar.putVar(begt_p, cntt_p, &oControl->current_t_step);
        cout << "adding..." << oControl->current_t_step << endl;
      }
      else
        begt_p.push_back(timeDim.getSize()); // indexing the record location (starts at 0)
      cout << begt_p[0] << endl ;
      */

      // Get the variable to be updated
      NcVar curVar ;
      string varname ;

      // Loop on variables of each group
      for (unsigned var = 0; var < outvars.size(); var++){

        // Prepare the variable name, fetch it from the file
        varname = outvars[var];
        // DEBUG cout << outvars[var] << "-1..." << endl ;
        curVar = fileOut.getVar(varname);
        if(curVar.isNull()){
          cout << "ERROR*** variable "<< varname << " doesn't exist!" << endl;
          return NC_ERR;
        }

        // Matrix to be written
        REAL8 varout[N_Y][N_X] ;
        REAL8 varout_veg[N_V][N_Y][N_X] ;
        // fill up with nan by default
        std::fill(*varout, *varout + N_X*N_Y, sqrt(-1));
        if(outveg[var] == 1){
          for(unsigned v = 0; v < N_V; v++)
            std::fill(*varout_veg[v], *varout_veg[v] + N_X*N_Y, sqrt(-1));
        }
        conv_factor = 1 ;

        // First, check that it's not a c"static" variable already output
        if(outcst[var] == 0 or (outcst[var] == 1 and nc_init == 1)) {

          // DEBUG cout << outvars[var] << "-2..." << endl;

          // Find the corresponding value matrix
          if(outveg[var] == 1)
            tmp_veg = oReport->Report2ncVarVeg(varname, conv_factor, N_V) ;
          else
            tmp = oReport->Report2ncVar(varname, conv_factor) ;

          // cout << "get matrix OK..." << endl ;

          // Reformat: fill up in domain cells only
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
            } else if (outveg[var] == 1) {// vegetation-dependent
              for (UINT4 s = 0; s < N_V; s++)
                varout_veg[s][N_Y-r-1][c] = tmp_veg[s]->matrix[r][c]*conv_factor ;
            } else // most cases
              varout[N_Y-r-1][c] = tmp->matrix[r][c]*conv_factor;
          }
          //cout << "reformat OK..." << endl ;

          // Finally update/write variable
          // DEBUG cout << outveg[var] << " " << outcst[var] << endl ;
          if(outveg[var] == 1 and outcst[var] == 0)
            curVar.putVar(begV_p,cntV_p,varout_veg);
          if(outveg[var] == 1 and outcst[var] == 1)
            curVar.putVar(begVC_p,cntVC_p,varout_veg);
          if(outveg[var] == 0 and outcst[var] == 0)
            curVar.putVar(beg_p,cnt_p,varout);
          if(outveg[var] == 0 and outcst[var] == 1)
            curVar.putVar(begC_p,cntC_p,varout);

          //cout << "written OK..." << endl ;

        }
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


// === Reporting time series (using netcdf) ----------------------------------------------------

int Report2ncTs(int nc_init){

  UINT4 r, c;
  UINT4 N_V = oControl->NumSpecs ;
  // Time series cells (VectCells object)
  UINT4 N_C = oReport->mask.cells.size();

  // Local stuff
  string filename ;
  vector<string> groups ;
  vector<string> outvars ;
  vector<int> outveg, outcst ;
  grid *tmp = {};
  vector<grid*> tmp_veg ;
  // unit conversion factor (from object to netcdf)
  REAL8 conv_factor ;

  // Initialize netcdf files for each (flagged) output group
  // + fill up the groups' record of variables to be stored
  if(nc_init == 1){

    cout << endl << "Initializing netcdf output time series..." << endl ;

    // Non-tracking variables
    oReport->ReportTsNCinit(oControl->path_ResultsFolder,
      oControl->fn_outTs_base, "base");
    // Tracking-related
    if(oControl->sw_trck)
      oReport->ReportTsNCinit(oControl->path_ResultsFolder,
        oControl->fn_outTs_trck, "trck");
  }

  groups.clear() ;

  // Fill the temporary groups variables for writing later
  if(!(oControl->RepNCts_base.empty()))
    groups.push_back("base");
  if(!(oControl->RepNCts_trck.empty()))
    groups.push_back("trck");

  // Update with timestamp (in seconds since beginning of simulation)
  //vector<size_t> begt_p, cntt_p;
  //cntt_p.push_back(1);

  //Get using the current_ts_count for the start index of new record
  vector<size_t> beg_p, cnt_p;
  beg_p.push_back(oControl->current_ts_count-1);
  beg_p.push_back(0);
  cnt_p.push_back(1);
  cnt_p.push_back(N_C);
  // Time series with vegetation dimension.
  vector<size_t> begV_p,cntV_p;
  begV_p.push_back(oControl->current_ts_count-1);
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

  // Loops on groups to get all nc variable, associate with objects and write
  for (unsigned grp = 0; grp < groups.size(); grp++){

    outvars.clear();
    outveg.clear() ;
    outcst.clear() ;

    if(groups[grp] == "base" && !(oControl->RepNCts_base.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outTs_base ;

      for (unsigned int i=0; i<oControl->RepNCts_base.size(); i++){
        outvars.push_back(oControl->RepNCts_base[i]);
        outveg.push_back(oControl->RepVEGts_base[i]);
        outcst.push_back(oControl->RepCSTts_base[i]);
/*        cout <<  oControl->RepNCts_base[i] << " " ;
        cout << oControl->RepVEGts_base[i] << " " ;
        cout << oControl->RepCSTts_base[i] << endl ;*/
      }
    }

    if(groups[grp] == "trck" && !(oControl->RepNCts_trck.empty())){
      filename = oControl->path_ResultsFolder + oControl->fn_outTs_trck ;
      outvars.clear();
      for (unsigned int i=0; i<oControl->RepNCts_trck.size(); i++){
        outvars.push_back(oControl->RepNCts_trck[i]);
        outveg.push_back(oControl->RepVEGts_trck[i]);
        outcst.push_back(oControl->RepCSTts_trck[i]);
        /*cout <<  oControl->RepNCts_trck[i] << " " ;
        cout << oControl->RepVEGts_trck[i] << " " ;
        cout << oControl->RepCSTts_trck[i] << endl ;*/
      }
    }

  // Open netcdf file and write
    try

    {
      //open the Age nc file
      NcFile fileOut(filename, NcFile::write);
      if(fileOut.isNull()){
        cout << "ERROR*** file " << filename << " doesn't exist!" << endl;
        return NC_ERR;
      }

    /* BUGGY for now, leaving the time dimension without real timestamps values
    // -- Record (time) dimension/variable: get and update for each group file
    NcVar timeVar = fileOut.getVar("time");
    NcDim timeDim = fileOut.getDim("time");
    if(timeVar.isNull()){
      cout << "ERROR*** variable time doesn't exist!" << endl;
      return NC_ERR;
    }
    // Update with timestamp (in seconds since beginning of simulation)
    cout << timeDim.getSize() << endl ;
    begt_p.clear();
    begt_p.push_back(timeDim.getSize()); // indexing the record location (starts at 0)
    timeVar.putVar(begt_p, cntt_p, &oControl->current_t_step);
    */

    // Get the variable to be updated
      NcVar curVar ;
      string varname ;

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
        // Matrix to be written
        REAL8 varout[N_C] ;
        REAL8 varout_veg[N_V][N_C] ;

        // Check that it's not a c"static" variable already output
        if(outcst[var] == 0 or (outcst[var] == 1 and nc_init == 1)) {

          // Find the corresponding value matrix
          if(outveg[var] == 1)
            tmp_veg = oReport->Report2ncVarVeg(varname, conv_factor, N_V) ;
          else
            tmp = oReport->Report2ncVar(varname, conv_factor) ;

          // Reformat: fill up in domain cells only
          // + reverting latitude indices and unit conversion factor
          for (unsigned int j = 0; j < N_C; j++) {
            r = oReport->mask.cells[j].row;
            c = oReport->mask.cells[j].col;
            // For Precip signatures, check there is Precip
            if(varname =="d2H_Precip" or varname=="d18O_Precip" or
              varname=="cCl_Precip"){
              if(oAtmosphere->getPrecipitation()->matrix[r][c]<RNDOFFERR)
                varout[j] = sqrt(-1) ;
              else
                varout[j] = tmp->matrix[r][c]*conv_factor;
            } else if (outveg[var] == 1) {// vegetation-dependent
              for (UINT4 s = 0; s < N_V; s++)
                varout_veg[s][j] = tmp_veg[s]->matrix[r][c]*conv_factor ;

            } else// most cases
              varout[j] = tmp->matrix[r][c]*conv_factor;
          }

          // Finally update/write variable
          if(outveg[var] == 1 and outcst[var] == 0)
            curVar.putVar(begV_p,cntV_p,varout_veg);
          if(outveg[var] == 1 and outcst[var] == 1)
            curVar.putVar(begVC_p,cntVC_p,varout_veg);
          if(outveg[var] == 0 and outcst[var] == 0)
            curVar.putVar(beg_p,cnt_p,varout);
          if(outveg[var] == 0 and outcst[var] == 1)
            curVar.putVar(begC_p,cntC_p,varout);

        }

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

// === Finding the corresponding value matrix for netcdf outputs ---------------

grid* Report::Report2ncVar(string varname, REAL8 &conv_factor){

  grid *tmp ;

      // --- Climatic inputs
  if(varname == "Ldown")
    return oAtmosphere->getIncomingLongWave() ;
  if(varname == "Sdown")
    return  oAtmosphere->getIncomingShortWave() ;
  if(varname == "Precip")
    return  oAtmosphere->getPrecipitation();
  if(varname == "RelHum")
    return  oAtmosphere->getRelativeHumidty();
  if(varname == "WindSpeed")
    return  oAtmosphere->getWindSpeed();
  if(varname == "AirTemp_avg")
    return  oAtmosphere->getTemperature();
  if(varname == "AirTemp_min")
    return  oAtmosphere->getMinTemperature();
  if(varname == "AirTemp_max")
    return  oAtmosphere->getMaxTemperature();

      // --- Hydro storage
  if(varname == "CanopyStorage")
    return  oBasin->getCanopyStorage() ;
  if(varname == "SnowWaterEquiv")
    return  oBasin->getSnowWaterEquiv() ;
  if(varname == "IsSaturated")
    return  oBasin->getSatArea() ;
  if(varname == "Ponding")
    return  oBasin->getPondingWater() ;
  if(varname == "Stream")
    return  oBasin->getChannelWater() ;
  if(varname == "WaterContent_avg")
    return  oBasin->getSoilMoist_av() ;
  if(varname == "WaterContent_L1L2")
    return  oBasin->getSoilMoist_12() ;
  if(varname == "WaterContent_L1")
    return  oBasin->getSoilMoist1() ;
  if(varname == "WaterContent_L2")
    return  oBasin->getSoilMoist2() ;
  if(varname == "WaterContent_L3")
    return  oBasin->getSoilMoist3() ;
  if(varname == "WaterTableDepth")
    return  oBasin->getWaterTableDepth() ;
  if(varname == "WaterTableDepth_perched")
    return  oBasin->getWaterTableDepth2() ;
  if(varname == "SaturationDeficit")
    return  oBasin->getSaturationDeficit() ;
  if(varname == "Groundwater")
    return  oBasin->getGrndWater() ;
  if (varname == "FieldCapacity_L1")
    return  oBasin->getFieldCapacityL1() ;
  if (varname == "FieldCapacity_L2")
    return  oBasin->getFieldCapacityL2() ;
  if (varname == "FieldCapacity_L3")
    return  oBasin->getFieldCapacityL3() ;
  if(varname == "WaterContent_MobileWater_L1")
    return  oBasin->getMoistureMW1() ;
  if(varname == "WaterContent_MobileWater_L2")
    return  oBasin->getMoistureMW2() ;

      // Hydro fluxes out
  if(varname == "Streamflow"){
    conv_factor = 1 ; // to keep m3.s-1 (all other flux are bump up to *.d-1)
    return  oBasin->getStreamflow();
  }
  if(varname == "ET_total"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getEvaporation() ;
  }
  if(varname == "ET_transpiration"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getTranspiration_all() ;
  }
  if(varname == "ET_transpi_L1"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxTranspiL1() ;
  }
  if(varname == "ET_transpi_L2"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxTranspiL2() ;
  }
  if(varname == "ET_transpi_L3"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxTranspiL3() ;
  }
  if(varname == "ET_interception"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getEvaporationI_all() ;
  }
  if(varname == "ET_soil"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getEvaporationS_all() ;
  }
  if(varname == "Leakage"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxLeakage() ;
  }

// Internal vertical fluxes
  if(varname == "Throughfall"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxThroughfall() ;
  }
  if(varname == "Snowmelt"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxSnowmelt();
  }
  if(varname == "Infiltration"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxInfilt() ;
  }
  if(varname == "Infiltration_Capacity"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getInfiltCap();
  }
  if(varname == "Percol_to_L2"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxPercolL2() ;
  }
  if(varname == "Percol_to_L3"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxPercolL3() ;
  }
  if(varname == "Recharge"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxRecharge() ;
  }
  if(varname == "SeepL1_to_Stream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxGW1toChn() ;
  }
  if(varname == "SeepL2_to_Stream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxGW2toChn() ;
  }
  if(varname == "SeepL3_to_Stream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxGW3toChn() ;
  }
  if(varname == "Runoff_to_Stream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxSrftoChn() ;
  }
  if(varname == "Exfiltration"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxExfilt() ;
  }
  if(varname == "Return_to_L1"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxL2toL1() ;
  }
  if(varname == "Return_to_L2"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxL3toL2() ;
  }

// Internal lateral fluxes
  if(varname == "Runon_from_upstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxLattoSrf() ;
  }
  if(varname == "Stream_from_upstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxLattoChn() ;
  }
  if(varname == "GWflowL1_from_upstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxLattoGW1() ;
  }
  if(varname == "GWflowL2_from_upstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxLattoGW2() ;
  }
  if(varname == "GWflowL3_from_upstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxLattoGW3() ;
  }
  if(varname == "Runoff_to_downstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxSrftoLat() ;
  }
  if(varname == "Stream_to_downstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxChntoLat() ;
  }
  if(varname == "GWflowL1_to_downstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxGW1toLat() ;
  }
  if(varname == "GWflowL2_to_downstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxGW2toLat() ;
  }
  if(varname == "GWflowL3_to_downstream"){
    conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
    return  oBasin->getFluxGW3toLat() ;
  }

// Cumulative values
  if(varname == "ET_transpiration_acc")
    return  oBasin->getAccEvaporationT() ;
  if(varname == "ET_transpi_L1_acc")
    return  oBasin->getAccTranspiL1() ;
  if(varname == "ET_transpi_L2_acc")
    return  oBasin->getAccTranspiL2() ;
  if(varname == "ET_transpi_L3_acc")
    return  oBasin->getAccTranspiL3() ;
  if(varname == "ET_interception_acc")
    return  oBasin->getAccEvaporationI() ;
  if(varname == "ET_soil_acc")
    return  oBasin->getAccEvaporationS() ;
  if(varname == "Leakage_acc")
    return  oBasin->getAccLeakage() ;
  if(varname == "Infiltration_acc")
    return  oBasin->getAccInfilt() ;
  if(varname == "Percol_to_L2_acc")
    return  oBasin->getAccPercolL2() ;
  if(varname == "Percol_to_L3_acc")
    return  oBasin->getAccPercolL3() ;
  if(varname == "Recharge_acc")
    return  oBasin->getAccRecharge() ;
  if(varname == "SeepL1_to_Stream_acc")
    return  oBasin->getAccGW1toChn() ;
  if(varname == "SeepL2_to_Stream_acc")
    return  oBasin->getAccGW2toChn() ;
  if(varname == "SeepL3_to_Stream_acc")
    return  oBasin->getAccGW3toChn() ;
  if(varname == "Runoff_to_Stream_acc")
    return  oBasin->getAccSrftoChn() ;
  if(varname == "Exfiltration_acc")
    return  oBasin->getAccExfilt() ;
  if(varname == "Return_to_L1_acc")
    return  oBasin->getAccL2toL1() ;
  if(varname == "Return_to_L2_acc")
    return  oBasin->getAccL3toL2() ;
  if(varname == "Runon_from_upstream_acc")
    return  oBasin->getAccLattoSrf() ;
  if(varname == "Stream_from_upstream_acc")
    return  oBasin->getAccLattoChn() ;
  if(varname == "GWflowL1_from_upstream_acc")
    return  oBasin->getAccLattoGW1() ;
  if(varname == "GWflowL2_from_upstream_acc")
    return  oBasin->getAccLattoGW2() ;
  if(varname == "GWflowL3_from_upstream_acc")
    return  oBasin->getAccLattoGW3() ;
  if(varname == "Runoff_to_downstream_acc")
    return  oBasin->getAccSrftoLat() ;
  if(varname == "Stream_to_downstream_acc")
    return  oBasin->getAccChntoLat() ;
  if(varname == "GWflowL1_to_downstream_acc")
    return  oBasin->getAccGW1toLat() ;
  if(varname == "GWflowL2_to_downstream_acc")
    return  oBasin->getAccGW2toLat() ;
  if(varname == "GWflowL3_to_downstream_acc")
    return  oBasin->getAccGW3toLat() ;

// Energy flux / state
  if(varname == "NetRad_srf")
    return  oBasin->getNetRad_srf();
  if(varname == "NetRad_veg")
    return  oBasin->getNetRad_veg();
  if(varname == "NetRad_tot")
    return  oBasin->getNetRad_tot();
  if(varname == "LatentHeat_srf")
    return  oBasin->getLatheat_srf();
  if(varname == "LatentHeat_veg")
    return  oBasin->getLatheat_veg() ;
  if(varname == "LatentHeat_tot")
    return  oBasin->getLatheat_tot() ;
  if(varname == "SensibleHeat_srf")
    return  oBasin->getSensHeat_srf() ;
  if(varname == "SensibleHeat_veg")
    return  oBasin->getSensHeat_veg() ;
  if(varname == "SensibleHeat_tot")
    return  oBasin->getSensHeat_tot() ;
  if(varname == "GroundHeat")
    return  oBasin->getGrndHeat();
  if(varname == "SnowHeat")
    return  oBasin->getSnwHeat() ;
  if(varname == "SoilTemp")
    return  oBasin->getSoilTemp() ;
  if(varname == "SkinTemp")
    return  oBasin->getSkinTemp() ;

// Vegetation fluxes / state
  if(varname == "GPP"){
    conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
    return  oBasin->getGPP_all() ;
  }
  if(varname == "NPP"){
    conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
    return  oBasin->getNPP_all() ;
  }
  if(varname == "RootAlloc"){
    conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
    return  oBasin->getRootAlloc_all() ;
  }
  if(varname == "StemAlloc"){
    conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
    return  oBasin->getStemAlloc_all() ;
  }
  if(varname == "LeafAlloc"){
    conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
    return  oBasin->getLeafAlloc_all() ;
  }
  if(varname == "RootMass")
    return  oBasin->getRootMass_all() ;
  if(varname == "StemMass")
    return  oBasin->getStemMass_all() ;
  if(varname == "LeafMass")
    return  oBasin->getLeafMass_all() ;
  if(varname == "RootDecay"){
    conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
    return  oBasin->getRootDecay_all() ;
  }
  if(varname == "LeafFall"){
    conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
    return  oBasin->getLeafFall_all() ;
  }

  if(varname == "RootZone_kL1")
    return oBasin->getProotzoneL1() ;
  if(varname == "RootZone_kL2")
    return oBasin->getProotzoneL2() ;
  if(varname == "RootZone_kL3")
    return oBasin->getProotzoneL3() ;

  // --- Deuterium
  if(varname == "d2H_Precip")
    return  oAtmosphere->getd2Hprecip() ;
  if(varname == "d2H_IntrcpWater")
    return  oTracking->getd2Hcanopy_sum() ;
  if(varname == "d2H_Snowpack")
    return  oTracking->getd2Hsnowpack() ;
  if(varname == "d2H_Snowmelt")
    return  oTracking->getd2Hsnowmelt();
  if(varname == "d2H_Ponding")
    return  oTracking->getd2Hponding() ;
  if(varname == "d2H_Stream")
    return  oTracking->getd2Hchannel() ;
  if(varname == "d2H_Infiltration")
    return  oTracking->getd2Hinfilt();
  if(varname == "d2H_Subsurface_L1L2")
    return  oTracking->getd2Hsoil_12() ;
  if(varname == "d2H_Subsurface_L1")
    return  oTracking->getd2Hsoil1() ;
  if(varname == "d2H_Subsurface_L2")
    return  oTracking->getd2Hsoil2() ;
  if(varname == "d2H_Subsurface_L3")
    return  oTracking->getd2Hsoil3() ;
  if(varname == "d2H_Subsurface_avg")
    return  oTracking->getd2Hsoil_Av() ;
  if(varname == "d2H_Groundwater")
    return  oTracking->getd2HGWall() ;
  if(varname == "d2H_WaterTable")
    return  oTracking->getd2HGWtop() ;
  if(varname == "d2H_ET_soil")
    return  oTracking->getd2HevapS_sum() ;
  if(varname == "d2H_ET_interception")
    return  oTracking->getd2HevapI_sum();
  if(varname == "d2H_ET_transpiration")
    return  oTracking->getd2HevapT_sum();
  //if(varname == "d2H_GW_to_Stream")
  //  return  oTracking->getd2HGWtoChn() ;
  //if(varname == "d2H_Runoff_to_Stream")
  //  return  oTracking->getd2HSrftoChn() ;
  if(varname == "d2H_Recharge")
    return  oTracking->getd2Hrecharge() ;
  if(varname == "d2H_MobileWater_L1")
    return  oTracking->getd2H_MW1() ;
  if(varname == "d2H_MobileWater_L2")
    return  oTracking->getd2H_MW2() ;
  if(varname == "d2H_TightlyBound_L1")
    return  oTracking->getd2H_TB1() ;
  if(varname == "d2H_TightlyBound_L2")
    return  oTracking->getd2H_TB2() ;

  // -- Oxygen 18
  if(varname == "d18O_Precip")
    return  oAtmosphere->getd18Oprecip() ;
  if(varname == "d18O_IntrcpWater")
    return  oTracking->getd18Ocanopy_sum() ;
  if(varname == "d18O_Snowpack")
    return  oTracking->getd18Osnowpack() ;
  if(varname == "d18O_Snowmelt")
    return  oTracking->getd18Osnowmelt();
  if(varname == "d18O_Ponding")
    return  oTracking->getd18Oponding() ;
  if(varname == "d18O_Stream")
    return  oTracking->getd18Ochannel() ;
  if(varname == "d18O_Infiltration")
    return  oTracking->getd18Oinfilt();
  if(varname == "d18O_Subsurface_L1L2")
    return  oTracking->getd18Osoil_12() ;
  if(varname == "d18O_Subsurface_L1")
    return  oTracking->getd18Osoil1() ;
  if(varname == "d18O_Subsurface_L2")
    return  oTracking->getd18Osoil2() ;
  if(varname == "d18O_Subsurface_L3")
    return  oTracking->getd18Osoil3() ;
  if(varname == "d18O_Subsurface_avg")
    return  oTracking->getd18Osoil_Av() ;
  if(varname == "d18O_Groundwater")
    return  oTracking->getd18OGWall() ;
  if(varname == "d18O_WaterTable")
    return  oTracking->getd18OGWtop() ;
  if(varname == "d18O_ET_soil")
    return  oTracking->getd18OevapS_sum() ;
  if(varname == "d18O_ET_interception")
    return  oTracking->getd18OevapI_sum();
  if(varname == "d18O_ET_transpiration")
    return  oTracking->getd18OevapT_sum();
  //if(varname == "d18O_GW_to_Stream")
  //  return  oTracking->getd18OGWtoChn() ;
  //if(varname == "d18O_Runoff_to_Stream")
  //  return  oTracking->getd18OSrftoChn() ;
  if(varname == "d18O_Recharge")
    return  oTracking->getd18Orecharge() ;
  if(varname == "d18O_MobileWater_L1")
    return  oTracking->getd18O_MW1() ;
  if(varname == "d18O_MobileWater_L2")
    return  oTracking->getd18O_MW2() ;
  if(varname == "d18O_TightlyBound_L1")
    return  oTracking->getd18O_TB1() ;
  if(varname == "d18O_TightlyBound_L2")
    return  oTracking->getd18O_TB2() ;

// -- Cloride
  if(varname == "cCl_Precip")
    return  oAtmosphere->getcClprecip() ;
  if(varname == "cCl_IntrcpWater")
    return  oTracking->getcClcanopy_sum() ;
  if(varname == "cCl_Snowpack")
    return  oTracking->getcClsnowpack() ;
  if(varname == "cCl_Snowmelt")
    return  oTracking->getcClsnowmelt();
  if(varname == "cCl_Ponding")
    return  oTracking->getcClponding() ;
  if(varname == "cCl_Stream")
    return  oTracking->getcClchannel() ;
  if(varname == "cCl_Infiltration")
    return  oTracking->getcClinfilt();
  if(varname == "cCl_Subsurface_L1L2")
    return  oTracking->getcClsoil_12() ;
  if(varname == "cCl_Subsurface_L1")
    return  oTracking->getcClsoil1() ;
  if(varname == "cCl_Subsurface_L2")
    return  oTracking->getcClsoil2() ;
  if(varname == "cCl_Subsurface_L3")
    return  oTracking->getcClsoil3() ;
  if(varname == "cCl_Subsurface_avg")
    return  oTracking->getcClsoil_Av() ;
  if(varname == "cCl_Groundwater")
    return  oTracking->getcClGWall() ;
  if(varname == "cCl_WaterTable")
    return  oTracking->getcClGWtop() ;
  //if(varname == "cCl_GW_to_Stream")
  //  return  oTracking->getcClGWtoChn() ;
  //if(varname == "cCl_Runoff_to_Stream")
  //  return  oTracking->getcClSrftoChn() ;
  if(varname == "cCl_Recharge")
    return  oTracking->getcClrecharge() ;
  if(varname == "cCl_MobileWater_L1")
    return  oTracking->getcCl_MW1() ;
  if(varname == "cCl_MobileWater_L2")
    return  oTracking->getcCl_MW2() ;
  if(varname == "cCl_TightlyBound_L1")
    return  oTracking->getcCl_TB1() ;
  if(varname == "cCl_TightlyBound_L2")
    return  oTracking->getcCl_TB2() ;

// --- Ages
  if(varname == "Age_IntrcpWater")
    return  oTracking->getAgecanopy_sum() ;
  if(varname == "Age_Snowpack")
    return  oTracking->getAgesnowpack() ;
  if(varname == "Age_Snowmelt")
    return  oTracking->getAgesnowmelt();
  if(varname == "Age_Ponding")
    return  oTracking->getAgeponding() ;
  if(varname == "Age_Stream")
    return  oTracking->getAgechannel() ;
  if(varname == "Age_Infiltration")
    return  oTracking->getAgeinfilt();
  if(varname == "Age_Subsurface_L1L2")
    return  oTracking->getAgesoil_12() ;
  if(varname == "Age_Subsurface_L1")
    return  oTracking->getAgesoil1() ;
  if(varname == "Age_Subsurface_L2")
    return  oTracking->getAgesoil2() ;
  if(varname == "Age_Subsurface_L3")
    return  oTracking->getAgesoil3() ;
  if(varname == "Age_Subsurface_avg")
    return  oTracking->getAgesoil_Av() ;
  if(varname == "Age_Groundwater")
    return  oTracking->getAgeGWall() ;
  if(varname == "Age_WaterTable")
    return  oTracking->getAgeGWtop() ;
  if(varname == "Age_ET_soil")
    return  oTracking->getAgeevapS_sum() ;
  if(varname == "Age_ET_interception")
    return  oTracking->getAgeevapI_sum();
  if(varname == "Age_ET_transpiration")
    return  oTracking->getAgeevapT_sum();
  if(varname == "Age_SeepL1_to_Stream")
    return  oTracking->getAgeGW1toChn() ;
  if(varname == "Age_SeepL2_to_Stream")
    return  oTracking->getAgeGW2toChn() ;
  if(varname == "Age_SeepL3_to_Stream")
    return  oTracking->getAgeGW3toChn() ;
  if(varname == "Age_Runoff_to_Stream")
    return  oTracking->getAgeSrftoChn() ;
  if(varname == "Age_Recharge")
    return  oTracking->getAgerecharge() ;
  if(varname == "Age_MobileWater_L1")
    return  oTracking->getAge_MW1() ;
  if(varname == "Age_MobileWater_L2")
    return  oTracking->getAge_MW2() ;
  if(varname == "Age_MobileWater_L1L2")
    return  oTracking->getAge_MW12() ;
  if(varname == "Age_TightlyBound_L1")
    return  oTracking->getAge_TB1() ;
  if(varname == "Age_TightlyBound_L2")
    return  oTracking->getAge_TB2() ;
  if(varname == "Age_TightlyBound_L1L2")
    return  oTracking->getAge_TB12() ;


  return tmp ;
}

// === Finding the corresponding value matrix for netcdf outputs ---------------

vector<grid*> Report::Report2ncVarVeg(string varname, REAL8 &conv_factor, UINT4 N_V){

// -------------------------------------------------

  vector<grid*> tmp_veg ;

  for (UINT4 s = 0; s < N_V; s++) {

      // --- Hydro storage
    if(varname == "CanopyStorage_species")
      tmp_veg.push_back(oBasin->getCanopyWaterStor(s));

      // Hydro fluxes out
    if(varname == "ET_total_species"){
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
          tmp_veg.push_back(oBasin->getETspecies(s));
        }
        if(varname == "ET_transpiration_species"){
          conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
          tmp_veg.push_back(oBasin->getTranspiration(s)) ;
        }
        if(varname == "ET_interception_species"){
        conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        tmp_veg.push_back(oBasin->getEinterception(s)) ;
      }
      if(varname == "ET_soil_species"){
        conv_factor = 8.64e7 ; // from m.s-1 to mm.d-1 (more readable)
        tmp_veg.push_back(oBasin->getEsoil(s)) ;
      }

  // Energy flux / state
      if(varname == "CanopyTemp_species")
        tmp_veg.push_back(oBasin->getCanopyTemp(s)) ;
      if(varname == "NetRad_veg_species")
        tmp_veg.push_back(oBasin->getCanopyNetRad(s)) ;
      if(varname == "LatentHeat_veg_Eintercp_species")
        tmp_veg.push_back(oBasin->getCanopyLatHeatE(s)) ;
      if(varname == "LatentHeat_veg_Etranspi_species")
        tmp_veg.push_back(oBasin->getCanopyLatHeatT(s)) ;
      if(varname == "SensibleHeat_veg_species")
        tmp_veg.push_back(oBasin->getCanopySensHeat(s)) ;

  // Vegetation fluxes / state
      if(varname == "p_species")
        tmp_veg.push_back(oBasin->getVegetFrac(s)) ;
      if(varname == "StemDensity_species")
        tmp_veg.push_back(oBasin->getStemDensity(s)) ;
      if(varname == "LAI_species")
        tmp_veg.push_back(oBasin->getLAI(s)) ;
      if(varname == "StandAge_species")
        tmp_veg.push_back(oBasin->getStandAge(s)) ;
      if(varname == "CanopyConductance_species")
        tmp_veg.push_back(oBasin->getCanopyCond(s)) ;
      if(varname == "GPP_species"){
        conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        tmp_veg.push_back(oBasin->getGPP(s)) ;
      }
      if(varname == "NPP_species"){
        conv_factor = 86400 ; // from gC.m2.s-1 to gC.m2.d-1 (more readable)
        tmp_veg.push_back(oBasin->getNPP(s)) ;
      }
      if(varname == "BasalArea_species")
        tmp_veg.push_back(oBasin->getBasalArea(s)) ;
      if(varname == "CanopyHeight_species")
        tmp_veg.push_back(oBasin->getTreeHeight(s)) ;
      if(varname == "RootMass_species" )
        tmp_veg.push_back(oBasin->getRootMass(s))  ;
      if(varname == "Root_fL1_species")
        tmp_veg.push_back(oBasin->getRootFrac1(s)) ;
      if(varname == "Root_fL2_species")
        tmp_veg.push_back(oBasin->getRootFrac2(s)) ;

      // --- Deuterium
      if(varname == "d2H_ET_interception_species" )
        tmp_veg.push_back(oBasin->getd2HevapI(s));
      if(varname == "d2H_ET_transpiration_species")
        tmp_veg.push_back(oBasin->getd2HevapT(s));
      if(varname == "d2H_ET_soil_species")
        tmp_veg.push_back(oBasin->getd2HevapS(s));
      if(varname == "d2H_IntrcpWater_species")
        tmp_veg.push_back(oBasin->getd2Hcanopy(s));

      // -- Oxygen 18
      if(varname == "d18O_ET_interception_species" )
        tmp_veg.push_back(oBasin->getd18OevapI(s));
      if(varname == "d18O_ET_transpiration_species")
        tmp_veg.push_back(oBasin->getd18OevapT(s));
      if(varname == "d18O_ET_soil_species")
        tmp_veg.push_back(oBasin->getd18OevapS(s));
      if(varname == "d18O_IntrcpWater_species")
        tmp_veg.push_back(oBasin->getd18Ocanopy(s));

      // -- Chloride
      if(varname == "cCl_IntrcpWater_species")
        tmp_veg.push_back(oBasin->getcClcanopy(s));

      // -- Age
      if(varname == "Age_ET_interception_species" )
        tmp_veg.push_back(oBasin->getAgeevapI(s));
      if(varname == "Age_ET_transpiration_species")
        tmp_veg.push_back(oBasin->getAgeevapT(s));
      if(varname == "Age_ET_soil_species")
        tmp_veg.push_back(oBasin->getAgeevapS(s));
      if(varname == "Age_IntrcpWater_species")
        tmp_veg.push_back(oBasin->getAgecanopy(s));
    }

    return tmp_veg;

  }
