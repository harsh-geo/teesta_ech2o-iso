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
 * IsotopeConstruct.cpp
 *
 *  Created on: Nov 14, 2016
 *      Author: Sylvain Kuppel
 */

#include "Tracking.h"
#include <errno.h>
#include <stdio.h>
#include <string.h>

Tracking::Tracking(Control &ctrl, Basin &bsn)
{

  // reset errno just to make sure that any constructor error here are not
  // "leftovers" from earlier constrcutors' failures
  errno = 0;

  _Ntrc = 0 ;
  _TracerList.clear() ;
  _AgeDomain = NULL ;
  _TurbulentFactor = NULL ;

  if(!ctrl.sw_trck){
    ctrl.sw_2H = 0;
    ctrl.sw_18O = 0;
    ctrl.sw_Cl = 0;
    ctrl.sw_Age = 0;
    ctrl.sw_fMelt = 0;
    ctrl.sw_fGWlat = 0;
    ctrl.sw_fGWlat1 = 0;
    ctrl.sw_fGWlat2 = 0;
    ctrl.sw_fGWlat3 = 0;
    ctrl.sw_fGWseep = 0;
    ctrl.sw_fGWseep1 = 0;
    ctrl.sw_fGWseep2 = 0;
    ctrl.sw_fGWseep3 = 0;
  }

  if(ctrl.sw_2H){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("2H") ;
  }
  if(ctrl.sw_18O){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("18O") ;
  }
  if(ctrl.sw_Cl){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("Cl") ;
  }
  if(ctrl.sw_Age){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("Age") ;
  }
  if(ctrl.sw_fMelt){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fMelt") ;
  }
  if(ctrl.sw_fGWlat){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWlat") ;
  }
  if(ctrl.sw_fGWlat1){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWlat1") ;
  }
  if(ctrl.sw_fGWlat2){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWlat2") ;
  }
  if(ctrl.sw_fGWlat3){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWlat3") ;
  }
  if(ctrl.sw_fGWseep){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWseep") ;
  }
  if(ctrl.sw_fGWseep1){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWseep1") ;
  }
  if(ctrl.sw_fGWseep2){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWseep2") ;
  }
  if(ctrl.sw_fGWseep3){
    _Ntrc = _Ntrc + 1 ;
    _TracerList.push_back("fGWseep3") ;
  }

  try{

    //creates tracers structure with default constructor
    _tracers = new Tracer[_Ntrc];
    
    if(ctrl.sw_Age){
      // Age domain
      std::ifstream file((ctrl.path_BasinFolder + ctrl.fn_AgeDomain).c_str());
      if (file.is_open()){
	       //if (access((ctrl.path_BasinFolder + ctrl.fn_AgeDomain).c_str(), F_OK) != -1) {
         printf("Age domain file found! Ages will only be incremented in this 'control volume'...\n");
         _AgeDomain = new grid(ctrl.path_BasinFolder + ctrl.fn_AgeDomain, ctrl.MapType);
      } else {
        printf("Age domain file not found! Using the whole simulation domain as 'control volume'...\n");
        _AgeDomain = new grid(ctrl.path_BasinFolder + ctrl.fn_dem, ctrl.MapType);
      }
    } else
      _AgeDomain = new grid(ctrl.path_BasinFolder + ctrl.fn_dem, ctrl.MapType);

    // Turbulent factor for kinetic fractionation, only needed fo isotopes if fractionation activated
    if((ctrl.sw_2H or ctrl.sw_18O) and ctrl.sw_frac)
      _TurbulentFactor = new grid(*_AgeDomain) ;
    
    // Create grids in each _tracers instance
    for (unsigned int k = 0; k < _Ntrc; k++){
      _tracers[k].CreateGrids(_AgeDomain) ;
      _tracers[k]._name = _TracerList[k] ;
    }

    SetTracersStateVarsMaps(bsn, ctrl);

    try {
      //Partial check of maps mainly to make sure no no data is written within the valid domain
      CheckMapsTrck(ctrl, bsn);
      /*if(errno!=0){
	     cout << "Error creating tracking maps: " << endl;
	      throw string("  ");
      }*/

      // If Two-pore domain, initialize the maps based on inputs maps
      if(ctrl.sw_TPD)
        CalcInitTPD(bsn, ctrl);
	       /*if(errno!=0){
	        cout << "Error calculating the initial tightly-bound / mobile tracking signatures: " << endl;
	         throw string("  ");
	        }*/

    } catch (string e){

      cout << "Check the  " << e << " maps, error " << strerror(errno) << endl;
      throw;
    }

  } catch (std::bad_alloc &)
    { cerr << "Cleaning up the tracking..." << "\n";
      if(_AgeDomain)
	     delete _AgeDomain;
      if (_TurbulentFactor)
        delete _TurbulentFactor;
      if(_tracers)
	     delete[] _tracers;

      throw;
    }
}
