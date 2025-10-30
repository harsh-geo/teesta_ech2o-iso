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
 * AtmosphConstruct.cpp
 *
 *  Created on: Oct 14, 2009
 *      Author: Marco Maneta
 */

#include <errno.h>
#include <cstring>
#include "Atmosphere.h"

Atmosphere::Atmosphere(Control &ctrl){

  //reset the errno value to ensure that any errors in loading the binaries inputs are not
  // "leftovers" from BasinConstruct failures
  errno = 0;

  try{

    //Read the zones map and writes the dimensions of the grid
    _zones = new grid(ctrl.path_ClimMapsFolder + ctrl.fn_climzones,
		      ctrl.MapType);
    _NRows = _zones->r;
    _NCols = _zones->c;
    _dx = _zones->dx;
    CountNumZones(); //Reads the _zones grid and fills variable _nzones with the number of zones. This is the number of zones in the zone map
    _NZns = 0; //set to zero the initial zones in the climate time series files. This is the number of zones in the climate time series


    _vSsortedGridTotalCellNumber = 0;
#pragma omp parallel for
    for (unsigned int i = 0; i < _nzones; i++) {
      _vSortedGrid[i].cells = SortGrid(_vSortedGrid[i].zone).cells; // fills the vectCells with actual domain cells (no nodata)
#pragma omp atomic
      _vSsortedGridTotalCellNumber += _vSortedGrid[i].cells.size();
    }


    /*constructs the object using the basemap so
      attributes (lat, long, nodata...) are copied*/
    _Ldown = new grid(*_zones);
    _Sdown = new grid (*_zones);
    _Tp = new grid (*_zones);
    _MaxTp = new grid (*_zones);
    _MinTp = new grid (*_zones);
    _Precip = new grid (*_zones);
    _Rel_humid = new grid (*_zones);
    _Wind_speed = new grid (*_zones);
    _Irrig = NULL;

    _d2Hprecip = NULL;
    _d18Oprecip = NULL;
    _cClprecip = NULL;

    _d2Hair = NULL ;
    _d18Oair = NULL ;

    _d2Hirrig = NULL;
    _d18Oirrig = NULL;
    _cClirrig = NULL;

    *_Ldown = *_zones;
    *_Sdown = *_zones;
    *_Tp = *_zones;
    *_MaxTp = *_zones;
    *_MinTp = *_zones;
    *_Precip = *_zones;
    *_Rel_humid = *_zones;
    *_Wind_speed = *_zones;

    // Tracking
    if(ctrl.sw_trck && ctrl.sw_2H){
      _d2Hprecip = new grid(*_zones);
      *_d2Hprecip = *_zones;
    }
    if(ctrl.sw_trck && ctrl.sw_18O){
      _d18Oprecip = new grid(*_zones);
      *_d18Oprecip = *_zones;
    }
    if(ctrl.sw_trck && ctrl.sw_Cl){
      _cClprecip = new grid(*_zones);
      *_cClprecip = *_zones;
    }

    if(ctrl.sw_trck and ctrl.sw_frac){
      if(ctrl.sw_2H and ctrl.toggle_dair == 1){
        _d2Hair = new grid(*_zones);
        *_d2Hair = *_zones;
      }

      if(ctrl.sw_18O and ctrl.toggle_dair == 1){
        _d18Oair = new grid(*_zones);
        *_d18Oair = *_zones;
      }
    }

    // Irrigation
    if(ctrl.sw_irrig){
      _Irrig = new grid(*_zones);
      *_Irrig = *_zones;
      // Tracking
      if(ctrl.sw_trck && ctrl.sw_2H){
        _d2Hirrig = new grid(*_zones);
        *_d2Hirrig = *_zones;
      }
      if(ctrl.sw_trck && ctrl.sw_18O){
        _d18Oirrig = new grid(*_zones);
        *_d18Oirrig = *_zones;
      }
      if(ctrl.sw_trck && ctrl.sw_Cl){
        _cClirrig = new grid(*_zones);
        *_cClirrig = *_zones;
      }
    }

    _isohyet = new grid(ctrl.path_ClimMapsFolder + ctrl.fn_isohyet, ctrl.MapType);
    _snow_rain_temp = new grid(ctrl.path_BasinFolder + ctrl.fn_SnowRainTemp, ctrl.MapType);
    //_rain_snow_temp = ctrl.snow_rain_temp;

    /*open climate data files*/

    try {
      ifLdown.open((ctrl.path_ClimMapsFolder + ctrl.fn_Ldown).c_str(),
		   ios::binary);
      if (errno != 0)
	throw ctrl.fn_Ldown; //echo_filenotfound_exception(ctrl.fn_Ldown.c_str(), "Dang! File not found: ");
      ifSdown.open((ctrl.path_ClimMapsFolder + ctrl.fn_Sdown).c_str(),
		   ios::binary);
      if (errno != 0)
	throw ctrl.fn_Sdown; //echo_filenotfound_exception(ctrl.fn_Sdown.c_str(), "Dang! File not found: ");
      ifTp.open((ctrl.path_ClimMapsFolder + ctrl.fn_temp).c_str(),
		ios::binary);
      if (errno != 0)
	throw ctrl.fn_temp;
      ifMaxTp.open((ctrl.path_ClimMapsFolder + ctrl.fn_maxTemp).c_str(),
		   ios::binary);
      if (errno != 0)
	throw ctrl.fn_maxTemp;
      ifMinTp.open((ctrl.path_ClimMapsFolder + ctrl.fn_minTemp).c_str(),
		   ios::binary);
      if (errno != 0)
	throw ctrl.fn_minTemp;
      ifPrecip.open((ctrl.path_ClimMapsFolder + ctrl.fn_precip).c_str(),
		    ios::binary);
      if (errno != 0)
	throw ctrl.fn_precip;
      ifRelHumid.open(
		      (ctrl.path_ClimMapsFolder + ctrl.fn_rel_humid).c_str(),
		      ios::binary);
      if (errno != 0)
	throw ctrl.fn_rel_humid;
      ifWindSpeed.open(
		       (ctrl.path_ClimMapsFolder + ctrl.fn_wind_speed).c_str(),
		       ios::binary);
      if (errno != 0)
	throw ctrl.fn_wind_speed;

      // Tracking
      if(ctrl.sw_trck and ctrl.sw_2H){

	ifd2Hprecip.open((ctrl.path_ClimMapsFolder + ctrl.fn_d2H_precip).c_str(), ios::binary);
	if(errno!=0) throw ctrl.fn_d2H_precip;}

      if(ctrl.sw_trck and ctrl.sw_18O){
	ifd18Oprecip.open((ctrl.path_ClimMapsFolder + ctrl.fn_d18O_precip).c_str(), ios::binary);
	if(errno!=0) throw ctrl.fn_d18O_precip;}

      if(ctrl.sw_trck and ctrl.sw_Cl){
	ifcClprecip.open((ctrl.path_ClimMapsFolder + ctrl.fn_cCl_precip).c_str(), ios::binary);
	if(errno!=0) throw ctrl.fn_cCl_precip;}

      if(ctrl.sw_trck and ctrl.sw_frac){

        if(ctrl.sw_2H and ctrl.toggle_dair == 1){
  ifd2Hair.open((ctrl.path_ClimMapsFolder + ctrl.fn_d2H_air).c_str(), ios::binary);
  if(errno!=0) throw ctrl.fn_d2H_air;}

      if(ctrl.sw_18O and ctrl.toggle_dair == 1){
  ifd18Oair.open((ctrl.path_ClimMapsFolder + ctrl.fn_d18O_air).c_str(), ios::binary);
  if(errno!=0) throw ctrl.fn_d18O_air;}
      }


    // Irrigation inputs
    if(ctrl.sw_irrig){
      ifIrrig.open((ctrl.path_ClimMapsFolder + ctrl.fn_irrig).c_str(),
        ios::binary);
      if (errno != 0)
        throw ctrl.fn_irrig;
      // Tracking
      if(ctrl.sw_trck and ctrl.sw_2H){
  ifd2Hirrig.open((ctrl.path_ClimMapsFolder + ctrl.fn_d2H_irrig).c_str(), ios::binary);
  if(errno!=0) throw ctrl.fn_d2H_irrig;
}

      if(ctrl.sw_trck and ctrl.sw_18O){
  ifd18Oirrig.open((ctrl.path_ClimMapsFolder + ctrl.fn_d18O_irrig).c_str(), ios::binary);
  if(errno!=0) throw ctrl.fn_d18O_irrig;
}

      if(ctrl.sw_trck and ctrl.sw_Cl){
  ifcClirrig.open((ctrl.path_ClimMapsFolder + ctrl.fn_cCl_irrig).c_str(), ios::binary);
  if(errno!=0) throw ctrl.fn_cCl_irrig;
}
    }

    }
    catch (string e){
      cout << "Dang!!: cannot find/read the " << e << " file: error " << strerror(errno) << endl;
      throw;
    }

#ifdef _OPENMP
    UINT4 number_threads;
    number_threads = omp_get_num_threads();
#endif
    size_t errCount = 0;
    UINT4 need_threads = 8;
    // if(ctrl.sw_trck and ctrl.sw_2H)
    //   need_threads ++ ;
    // if(ctrl.sw_trck and ctrl.sw_18O)
    //   need_threads ++ ;
    // if(ctrl.sw_trck and ctrl.sw_Cl)
    //   need_threads ++ ;
#pragma omp parallel num_threads(need_threads) default(none) \
    shared(cout, errCount, ctrl) if (number_threads > 1)
    {
      try {
#pragma omp sections
	{
	  //Initiate Climate map returns the number of data written
#pragma omp section
	  {
	    if (InitiateClimateMap(ifLdown, *_Ldown) != _vSsortedGridTotalCellNumber)
	      throw string("incoming longwave");

	    // Tracking: build d2H maps
	    if(ctrl.sw_trck and ctrl.sw_2H)
	      
	      if(InitiateClimateMap(ifd2Hprecip, *_d2Hprecip)
		 != _vSsortedGridTotalCellNumber)
		throw string("2H in precip");
        

	  }
#pragma omp section
	  {
	    if (InitiateClimateMap(ifSdown, *_Sdown) != _vSsortedGridTotalCellNumber)
	      throw string("short wave");
	       // Tracking: build d2H maps
	    if(ctrl.sw_trck and ctrl.sw_2H){
	      if(ctrl.sw_irrig)
            if(InitiateClimateMap(ifd2Hirrig, *_d2Hirrig)
	       != _vSsortedGridTotalCellNumber)
              throw string("2H in irrigation");
        }
	  }
#pragma omp section
	  {
	    if (InitiateClimateMap(ifTp, *_Tp) != _vSsortedGridTotalCellNumber)
	    throw string("average air temperature");
	  }
#pragma omp section
	  {
	   if (InitiateClimateMap(ifMaxTp, *_MaxTp) != _vSsortedGridTotalCellNumber)
	      throw string("maximum air temperature");

      // Tracking: build d2H in air moisture maps
      if(ctrl.sw_trck and ctrl.sw_frac){
        if(ctrl.sw_2H and ctrl.toggle_dair == 1){
          if(InitiateClimateMap(ifd2Hair, *_d2Hair) != _vSsortedGridTotalCellNumber)
            throw string("2H air signature");
        }
      }
	  }

#pragma omp section
	  {
	    if (InitiateClimateMap(ifMinTp, *_MinTp) != _vSsortedGridTotalCellNumber)
	      throw string("minimum air temperature");

      // Tracking: build d18O in air moisture maps
      if(ctrl.sw_trck and ctrl.sw_frac){
        if(ctrl.sw_18O and ctrl.toggle_dair == 1){
          if(InitiateClimateMap(ifd18Oair, *_d18Oair) != _vSsortedGridTotalCellNumber)
            throw string("18O air signature");
        }
      }
	  }

#pragma omp section
	  {
	    if (InitiateClimateMap(ifPrecip, *_Precip) != _vSsortedGridTotalCellNumber)
	      throw string("precipitation");
	    AdjustPrecip(); // adjust precipitation with the isohyet map

      if(ctrl.sw_irrig)
        if (InitiateClimateMap(ifIrrig, *_Irrig)
            != _vSsortedGridTotalCellNumber)
            throw string("irrigation");

	  }

#pragma omp section
	  {
	    if (InitiateClimateMap(ifRelHumid, *_Rel_humid)	!= _vSsortedGridTotalCellNumber)
	      throw string("relative humidity");

	    // Tracking: build d18O maps
	    if(ctrl.sw_trck and ctrl.sw_18O){
        if(InitiateClimateMap(ifd18Oprecip, *_d18Oprecip) != _vSsortedGridTotalCellNumber)
		         throw string("18O in precip");
          if(ctrl.sw_irrig)
            if(InitiateClimateMap(ifd18Oirrig, *_d18Oirrig) != _vSsortedGridTotalCellNumber)
              throw string("18O in irrigation");
      }

	  }
#pragma omp section
	  {
	    if (InitiateClimateMap(ifWindSpeed, *_Wind_speed)
		!= _vSsortedGridTotalCellNumber)
	      throw string("windspeed");

	    // Tracking: build cCl maps
	    if(ctrl.sw_trck and ctrl.sw_Cl){
        if(InitiateClimateMap(ifcClprecip, *_cClprecip)
          != _vSsortedGridTotalCellNumber)
          throw string("Cl concentration");
        if(ctrl.sw_irrig)
          if(InitiateClimateMap(ifcClirrig, *_cClirrig)
            != _vSsortedGridTotalCellNumber)
            throw string("cCl in irrigation");
      }

	  } //sections
  }
      } catch (string &e) {
#pragma omp critical
	{
	  cout << "Error: some sections of the domain was not filled with "
	       << e << " data." << endl << "Please verify that all the climate zones"
	    " in the map are presented in the binary climate data file " << endl << "and that the n climate"
	    " zones present are the first n zones in the binary climate data file " << endl;


	  ++errCount;
	}
      } //catch
    }//parallel region

    if (errCount != 0)
      throw;

  } catch (...) {
    cerr << "Cleaning the atmosphere..." << "\n";

    //clean up the mess...
    if (_zones)
      delete _zones;
    if (_zoneId)
      delete[] _zoneId;

    delete _Ldown;
    delete _Sdown;
    delete _Tp;
    delete _MaxTp;
    delete _MinTp;
    delete _Precip;
    delete _Irrig;
    delete _Rel_humid;
    delete _Wind_speed;
    if(_d2Hprecip)
      delete _d2Hprecip;
    if(_d18Oprecip)
      delete _d18Oprecip;
    if(_cClprecip)
      delete _cClprecip;
    if(_d2Hair)
      delete _d2Hair;
    if(_d18Oair)
      delete _d18Oair;
    if(_d2Hirrig)
      delete _d2Hirrig;
    if(_d18Oirrig)
      delete _d18Oirrig;
    if(_cClirrig)
      delete _cClirrig;

    if (_isohyet)
      delete _isohyet;

    throw;
    }
}
