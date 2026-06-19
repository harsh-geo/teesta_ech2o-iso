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
* ForestConstruct.cpp
*
*  Created on: May 5, 2010
*      Author: Marco.Maneta
*/

#include "Forest.h"
#include <errno.h>
#include <string.h>
#include "Tracer.h"

Forest::Forest(Basin &bas, Control &ctrl)
{

  stringstream fn;

  errno = 0;

  try{

    //Read the base map and writes the dimensions of the grid
    _patches = new grid(ctrl.path_BasinFolder + ctrl.fn_patches, ctrl.MapType);
    _NRows = _patches->r;
    _NCols = _patches->c;
    _dx = _patches->dx;
    _Nsp = ctrl.NumSpecs + 1; //num of species plus bare soil

    /*sorts the basin with data cells according
    * to the ldd after _DEM and _ldd have been created*/
    _vSortedGrid = SortGrid();

    _species = new Grove[_Nsp]; //creates Grove array with default constructor

    for (UINT4 i = 0; i < _Nsp; i++){ //initializes the grids in each Grove object

      _species[i].CreateGrids(_patches);

      // If LAI is prescribed over time
      if(i < _Nsp - 1 and ctrl.toggle_veg_dyn == 2){
        // Read file
        fn.str(""); fn << ctrl.fn_LAI_timeseries << "_" << i << ".bin";
        try{
          _species[i].ifLAI.open((ctrl.path_ClimMapsFolder + fn.str()).c_str(), ios::binary);
          if(errno!=0) throw fn.str();
        } catch (string e) {
          cout << "Dang!!: cannot find/read the " << e << "  file: error " << strerror(errno) << endl;
          throw;
        }

        //Initiate LAI map using the txt-read values
        //cout << "species " << i << ", input LAI file: " << fn.str() << endl ;
        InitiateVegForcing(_species[i].ifLAI, *_species[i]._LAI);
      }

      // If root profile is prescribed over time
      if(i < _Nsp - 1 and ctrl.toggle_fRWU > 1){
        // Read file
        fn.str(""); fn << ctrl.fn_Kroot_timeseries << "_" << i << ".bin";
        try{
          _species[i].ifKroot.open((ctrl.path_ClimMapsFolder + fn.str()).c_str(), ios::binary);
          if(errno!=0) throw fn.str();
        } catch (string e) {
          cout << "Dang!!: cannot find/read the " << e << "  file: error " << strerror(errno) << endl;
          throw;
        }

        //Initiate LAI map using the txt-read values
        cout << "species " << i << ", input LAI file: " << fn.str() << endl ;
        InitiateVegForcing(_species[i].ifKroot, *_species[i]._RootProfile);

      }
    }

    SetSpeciesParameters(ctrl);

    if(!ctrl.ForestStateVarsInputType.compare("tables"))
      SetStateVarsTabs(bas, ctrl);
    else if(!ctrl.ForestStateVarsInputType.compare("maps"))
      SetStateVarsMaps(bas, ctrl);
    else{
      cerr << "Illegal type " << ctrl.ForestStateVarsInputType << endl;
      throw;
    }

    //SetSpeciesParameters(ctrl);

    checkForestDatabase(); //check the sanity of the database

    // Tracking: need to get some info before traking constrcut itself...

    _Ntrc = 0 ;
    _TracerList.clear() ;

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

    // vegetation-dependent vectors of maps
    for (UINT4 i = 0; i < _Nsp; i++){
      //initializes the grids in each Grove object
      _species[i].CreateGridsTracers(_patches, _Ntrc);
      // _species[i]._tracersV = new TracerVeg[_Ntrc];
      // // Create grids in each _tracers instance
      // for (unsigned int k = 0; k < _Ntrc; k++)
      //   _species[i]._tracersV[k].CreateGridsVeg(_patches) ;
    }


  }catch (std::bad_alloc &)
  { cerr << "Cleaning up the forest..." << "\n";
  if(_patches)
  delete _patches;
  if(_species)
  delete[] _species;

  throw;
}

}
