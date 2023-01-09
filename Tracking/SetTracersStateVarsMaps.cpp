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
  string fn;

  //for PCRASTER maps

  try{
    if (!ctrl.MapType.compare("csf")) {

      for (unsigned int k = 0; k < _Ntrc; k++) {

        //loads the maps to their respective grids

        // Snowpack : initialize only for non-virtual tracers
        if(_TracerList[k] == "2H")
          fn = ctrl.path_BasinFolder+ctrl.fn_d2H_snowpack ;
        if(_TracerList[k] == "18O")
          fn = ctrl.path_BasinFolder+ctrl.fn_d18O_snowpack ;
        if(_TracerList[k] == "Cl")
          fn = ctrl.path_BasinFolder+ctrl.fn_cCl_snowpack ;
        if(_TracerList[k] == "Age")
          fn = ctrl.path_BasinFolder+ctrl.fn_Age_snowpack ;

        if(_TracerList[k] == "2H" or _TracerList[k] == "18O" or
           _TracerList[k] == "Cl" or _TracerList[k] == "Age"){
          if(_tracers[k]._snowpack->PCRMap2grid(fn) ==-1)
            throw fn;
        }

        // surface : initialize only for non-virtual tracers
        if(_TracerList[k] == "2H")
          fn = ctrl.path_BasinFolder+ctrl.fn_d2H_surface ;
        if(_TracerList[k] == "18O")
          fn = ctrl.path_BasinFolder+ctrl.fn_d18O_surface ;
        if(_TracerList[k] == "Cl")
          fn = ctrl.path_BasinFolder+ctrl.fn_cCl_surface ;
        if(_TracerList[k] == "Age")
          fn = ctrl.path_BasinFolder+ctrl.fn_Age_surface ;

        if(_TracerList[k] == "2H" or _TracerList[k] == "18O" or
           _TracerList[k] == "Cl" or _TracerList[k] == "Age"){
          if(_tracers[k]._ponding->PCRMap2grid(fn) ==-1)
            throw fn;
          if(_tracers[k]._channel->PCRMap2grid(fn) ==-1)
            throw fn;
        }

        // soilL1 : initialize only for non-virtual tracers
        if(_TracerList[k] == "2H")
          fn = ctrl.path_BasinFolder+ctrl.fn_d2H_soilL1 ;
        if(_TracerList[k] == "18O")
          fn = ctrl.path_BasinFolder+ctrl.fn_d18O_soilL1 ;
        if(_TracerList[k] == "Cl")
          fn = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL1 ;
        if(_TracerList[k] == "Age")
          fn = ctrl.path_BasinFolder+ctrl.fn_Age_soilL1 ;

        if(_TracerList[k] == "2H" or _TracerList[k] == "18O" or
           _TracerList[k] == "Cl" or _TracerList[k] == "Age"){
          if(_tracers[k]._soilL1->PCRMap2grid(fn) ==-1)
            throw fn;
        }

        // soilL2 : initialize only for non-virtual tracers
        if(_TracerList[k] == "2H")
          fn = ctrl.path_BasinFolder+ctrl.fn_d2H_soilL2 ;
        if(_TracerList[k] == "18O")
          fn = ctrl.path_BasinFolder+ctrl.fn_d18O_soilL2 ;
        if(_TracerList[k] == "Cl")
          fn = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL2 ;
        if(_TracerList[k] == "Age")
          fn = ctrl.path_BasinFolder+ctrl.fn_Age_soilL2 ;

        if(_TracerList[k] == "2H" or _TracerList[k] == "18O" or
           _TracerList[k] == "Cl" or _TracerList[k] == "Age"){
          if(_tracers[k]._soilL2->PCRMap2grid(fn) ==-1)
            throw fn;
        }

        // soilL3 : initialize only for non-virtual tracers
        if(_TracerList[k] == "2H")
          fn = ctrl.path_BasinFolder+ctrl.fn_d2H_soilL3 ;
        if(_TracerList[k] == "18O")
          fn = ctrl.path_BasinFolder+ctrl.fn_d18O_soilL3 ;
        if(_TracerList[k] == "Cl")
          fn = ctrl.path_BasinFolder+ctrl.fn_cCl_soilL3 ;
        if(_TracerList[k] == "Age")
          fn = ctrl.path_BasinFolder+ctrl.fn_Age_soilL3 ;

        if(_TracerList[k] == "2H" or _TracerList[k] == "18O" or
           _TracerList[k] == "Cl" or _TracerList[k] == "Age"){
          if(_tracers[k]._soilL3->PCRMap2grid(fn) ==-1)
            throw fn;
        }

        // if(_TracerList[k] != "2H" && _TracerList[k] && "18O" or
        //    _TracerList[k] == "Cl" or _TracerList[k] == "Age"){
        // for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
        //
      	// 	r = _vSortedGrid.cells[j].row;
      	// 	c = _vSortedGrid.cells[j].col;

        /*// Initial age
        fn.str(""); fn << "age_" << j << ".map";
        if(_tracers[k]._AGE->PCRMap2grid(ctrl.path_BasinFolder + fn.str())==-1)
          throw fn.str();
        // Basal area
        fn.str(""); fn << "bas_" << j << ".map";
        if(_tracers[k]._BasalArea->PCRMap2grid(ctrl.path_BasinFolder + fn.str())==-1)
          throw fn.str();
        // Initial height
        fn.str(""); fn << "hgt_" << j << ".map";
        if(_tracers[k]._Height->PCRMap2grid(ctrl.path_BasinFolder + fn.str())==-1)
          throw fn.str();
        // Initial stem density
        fn.str(""); fn << "ntr_" << j << ".map";
        if(_tracers[k]._StemDensity->PCRMap2grid(ctrl.path_BasinFolder + fn.str())==-1)
          throw fn.str();
        // Initial root density
        fn.str(""); fn << "root_" << j << ".map";
        if(_tracers[k]._RootMass->PCRMap2grid(ctrl.path_BasinFolder + fn.str())==-1)
          throw fn.str();
*/
      }
    }
    else{

      cerr << "Reading forest state vars from maps not implemented yet for ascii maps. Pleas, use csf (PCRASTER) maps" << endl;
      exit(EXIT_FAILURE);
    }
  }catch(string &e){
    cerr << "Initial forest map " << e << " not found" << endl;
    exit(EXIT_FAILURE);
  }

}
