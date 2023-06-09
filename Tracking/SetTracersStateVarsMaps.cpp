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
* SetTracersStateVarsMaps.cpp
*
*  Created on: Dec 22, 2022
*      Author: Sylvain Kuppel
*/

#include "Tracking.h"

void Tracking::SetTracersStateVarsMaps(Basin &bas, Control &ctrl){

  //UINT4 r,c;
  string fn_snowpack, fn_surface ;
  string fn_soilL1, fn_soilL2, fn_soilL3;

  //for PCRASTER maps

  try{
    if (!ctrl.MapType.compare("csf")) {

      for (unsigned int k = 0; k < _Ntrc; k++) {

        //loads the maps to their respective grids
        // // d2H, d18O, Age and cl
        // if(_TracerList[k] == "2H" || _TracerList[k] == "18O" ||
        //    _TracerList[k] == "Cl" || _TracerList[k] == "Age"){

	if(_TracerList[k] == "2H"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_d2H_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_d2H_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_d2H_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_d2H_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_d2H_soilL3 ;
	}
	
	if(_TracerList[k] == "18O"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_d18O_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_d18O_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_d18O_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_d18O_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_d18O_soilL3 ;
	}
	
	if(_TracerList[k] == "Age"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_Age_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_Age_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_Age_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_Age_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_Age_soilL3 ;
	}
	
	if(_TracerList[k] == "Cl"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_cCl_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_cCl_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL3 ;
	}
	
	if(_TracerList[k] == "Cl"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_cCl_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_cCl_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL3 ;
	}
	
	if(_TracerList[k] == "fMelt"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fMelt_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fMelt_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fMelt_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fMelt_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fMelt_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWlat"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWlat_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWlat_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWlat_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWlat_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWlat_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWlat1"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWlat1_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWlat1_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWlat1_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWlat1_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWlat1_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWlat2"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWlat2_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWlat2_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWlat2_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWlat2_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWlat2_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWlat3"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWlat3_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWlat3_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWlat3_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWlat3_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWlat3_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWseep"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWseep_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWseep_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWseep_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWseep_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWseep_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWseep1"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWseep1_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWseep1_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWseep1_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWseep1_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWseep1_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWseep2"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWseep2_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWseep2_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWseep2_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWseep2_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWseep2_soilL3 ;
	}
	
	if(_TracerList[k] == "fGWseep3"){
	  fn_snowpack = ctrl.path_BasinFolder+ctrl.fn_fGWseep3_snowpack ;
	  fn_surface = ctrl.path_BasinFolder+ctrl.fn_fGWseep3_surface ;
	  fn_soilL1 = ctrl.path_BasinFolder+ctrl.fn_fGWseep3_soilL1 ;
	  fn_soilL2 = ctrl.path_BasinFolder+ctrl.fn_fGWseep3_soilL2 ;
	  fn_soilL3 = ctrl.path_BasinFolder+ctrl.fn_fGWseep3_soilL3 ;
	}
	
        //   cout <<  fn_snowpack << endl ;
        //   cout << fn_surface  << endl ;
        //   cout << fn_soilL1  << endl ;
        //   cout << fn_soilL2  << endl ;
        // cout << fn_soilL3  << endl ;


	// Snowpack
	if(_tracers[k]._snowpack->PCRMap2grid(fn_snowpack) ==-1)
	  throw fn_snowpack ;
	// Surface (ponding and channel use th esame initial value)
	if(_tracers[k]._ponding->PCRMap2grid(fn_surface) == -1 ||
	   _tracers[k]._channel->PCRMap2grid(fn_surface) == -1 )
	  throw fn_surface;
	// soil L1
	if(_tracers[k]._soilL1->PCRMap2grid(fn_soilL1) ==-1)
	  throw fn_soilL1;
          // soil L2
	if(_tracers[k]._soilL2->PCRMap2grid(fn_soilL2) ==-1)
	  throw fn_soilL2;
	// soil L3
	if(_tracers[k]._soilL3->PCRMap2grid(fn_soilL3) ==-1)
	  throw fn_soilL3;

        //} // end if 2H, d18O...

        // if(_TracerList[k] != "2H" && _TracerList[k] && "18O" ||
        //    _TracerList[k] == "Cl" || _TracerList[k] == "Age"){
        // for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
        //
      	// 	r = _vSortedGrid.cells[j].row;
      	// 	c = _vSortedGrid.cells[j].col;

      } // end loop tracers
    } // end if csf
    else{

      cerr << "Reading forest state vars from maps not implemented yet for ascii maps. Pleas, use csf (PCRASTER) maps" << endl;
      exit(EXIT_FAILURE);
    }
  }catch(string &e){
    cerr << "Initial tracking map " << e << " not found" << endl;
    exit(EXIT_FAILURE);
  }

}
