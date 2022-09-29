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

  // Construct NULL pointer in case the object is not fully constructed
  // (avoids memory leak)
  _d2Hcanopy_sum = NULL;
  _d2Hsnowpack = NULL;
  _d2Hsnowmelt = NULL;
  _d2Hponding = NULL;
  _d2Hchannel = NULL;
  _d2Hinfilt = NULL ;
  _d2Hsoil1 = NULL;
  _d2Hsoil2 = NULL;
  _d2Hsoil_12 = NULL;
  _d2Hsoil3 = NULL;
  _d2HsoilAv = NULL;
  _d2HGWall = NULL;
  _d2HGWtop = NULL;
  _d2HevapS_sum = NULL;
  _d2HevapI_sum = NULL;
  _d2HevapT_sum = NULL;
  _d2HGW1toChn = NULL;
  _d2HGW2toChn = NULL;
  _d2HGW3toChn = NULL;
  _d2HSrftoChn = NULL;
  _d2Hrecharge = NULL;
  _d2Hleakage = NULL;
  _Fd2HLattoSrf = NULL;
  _Fd2HLattoChn = NULL;
  _Fd2HLattoGW1 = NULL;
  _Fd2HLattoGW2 = NULL;
  _Fd2HLattoGW3 = NULL;
  _d2H_MW1 = NULL;
  _d2H_MW2 = NULL;
  _d2H_TB1 = NULL;
  _d2H_TB2 = NULL;

  _d18Ocanopy_sum = NULL;
  _d18Osnowpack = NULL;
  _d18Osnowmelt = NULL;
  _d18Oponding = NULL;
  _d18Ochannel = NULL;
  _d18Oinfilt = NULL ;
  _d18Osoil1 = NULL;
  _d18Osoil2 = NULL;
  _d18Osoil_12 = NULL;
  _d18Osoil3 = NULL;
  _d18OsoilAv = NULL;
  _d18OGWall = NULL;
  _d18OGWtop = NULL;
  _d18OevapS_sum = NULL;
  _d18OevapI_sum = NULL;
  _d18OevapT_sum = NULL;
  _d18OGW1toChn = NULL;
  _d18OGW2toChn = NULL;
  _d18OGW3toChn = NULL;
  _d18OSrftoChn = NULL;
  _d18Orecharge = NULL;
  _d18Oleakage = NULL;
  _Fd18OLattoSrf = NULL;
  _Fd18OLattoChn = NULL;
  _Fd18OLattoGW1 = NULL;
  _Fd18OLattoGW2 = NULL;
  _Fd18OLattoGW3 = NULL;
  _d18O_MW1 = NULL;
  _d18O_MW2 = NULL;
  _d18O_TB1 = NULL;
  _d18O_TB2 = NULL;

  _cClcanopy_sum = NULL;
  _cClsnowpack = NULL;
  _cClsnowmelt = NULL;
  _cClponding = NULL;
  _cClchannel = NULL;
  _cClinfilt = NULL ;
  _cClsoil1 = NULL;
  _cClsoil2 = NULL;
  _cClsoil_12 = NULL;
  _cClsoil3 = NULL;
  _cClsoilAv = NULL;
  _cClGWall = NULL;
  _cClGWtop = NULL;
  _cClGW1toChn = NULL;
  _cClGW2toChn = NULL;
  _cClGW3toChn = NULL;
  _cClSrftoChn = NULL;
  _cClrecharge = NULL;
  _cClleakage = NULL;
  _FcClLattoSrf = NULL;
  _FcClLattoChn = NULL;
  _FcClLattoGW1 = NULL;
  _FcClLattoGW2 = NULL;
  _FcClLattoGW3 = NULL;
  _cCl_MW1 = NULL;
  _cCl_MW2 = NULL;
  _cCl_TB1 = NULL;
  _cCl_TB2 = NULL;

  _Agecanopy_sum = NULL;
  _Agesnowpack = NULL;
  _Agesnowmelt = NULL;
  _Ageponding = NULL;
  _Agechannel = NULL;
  _Ageinfilt = NULL ;
  _Agesoil1 = NULL;
  _Agesoil2 = NULL;
  _Agesoil_12 = NULL;
  _Agesoil3 = NULL;
  _AgesoilAv = NULL;
  _AgeGWall = NULL;
  _AgeGWtop = NULL;
  _AgeevapS_sum = NULL;
  _AgeevapI_sum = NULL;
  _AgeevapT_sum = NULL;
  _AgeGW1toChn = NULL;
  _AgeGW2toChn = NULL;
  _AgeGW3toChn = NULL;
  _AgeSrftoChn = NULL;
  _Agerecharge = NULL;
  _Ageleakage = NULL;
  _FAgeLattoSrf = NULL;
  _FAgeLattoChn = NULL;
  _FAgeLattoGW1 = NULL;
  _FAgeLattoGW2 = NULL;
  _FAgeLattoGW3 = NULL;
  _Age_MW1 = NULL;
  _Age_MW2 = NULL;
  _Age_MW12 = NULL;
  _Age_TB1 = NULL;
  _Age_TB2 = NULL;
  _Age_TB12 = NULL;

  _AgeDomain = NULL ;

  if(!ctrl.sw_trck){
    ctrl.sw_2H = 0;
    ctrl.sw_18O = 0;
    ctrl.sw_Cl = 0;
    ctrl.sw_Age = 0;
  }

  try{
    if(ctrl.sw_2H){
      /*state variables initialized with the base map*/
      _d2Hcanopy_sum = new grid(*bsn.getDEM());
      _d2Hsnowpack = new grid(ctrl.path_BasinFolder+ctrl.fn_d2Hsnowpack, ctrl.MapType);
      _d2Hsnowmelt = new grid(*bsn.getDEM());
      _d2Hponding = new grid(ctrl.path_BasinFolder + ctrl.fn_d2Hsurface, ctrl.MapType);
      _d2Hchannel = new grid(ctrl.path_BasinFolder + ctrl.fn_d2Hsurface, ctrl.MapType);
      _d2Hinfilt = new grid(*bsn.getDEM());
      _d2Hsoil1 = new grid(ctrl.path_BasinFolder + ctrl.fn_d2Hsoil1, ctrl.MapType);
      _d2Hsoil2 = new grid(ctrl.path_BasinFolder + ctrl.fn_d2Hsoil2, ctrl.MapType);
      _d2Hsoil_12 = new grid(*bsn.getDEM());
      _d2Hsoil3 = new grid(ctrl.path_BasinFolder + ctrl.fn_d2Hsoil3, ctrl.MapType);
      _d2HsoilAv = new grid(*bsn.getDEM());
      _d2HGWall = new grid(*bsn.getDEM());
      _d2HGWtop = new grid(*bsn.getDEM());
      _d2HevapS_sum = new grid(*bsn.getDEM());
      _d2HevapI_sum = new grid(*bsn.getDEM());
      _d2HevapT_sum = new grid(*bsn.getDEM());
      _d2HGW1toChn = new grid(*bsn.getDEM());
      _d2HGW2toChn = new grid(*bsn.getDEM());
      _d2HGW3toChn = new grid(*bsn.getDEM());
      _d2HSrftoChn = new grid(*bsn.getDEM());
      _d2Hrecharge = new grid(*bsn.getDEM());
      _d2Hleakage = new grid(*bsn.getDEM());
      _Fd2HLattoSrf = new grid(*bsn.getDEM());
      _Fd2HLattoChn = new grid(*bsn.getDEM());
      _Fd2HLattoGW1 = new grid(*bsn.getDEM());
      _Fd2HLattoGW2 = new grid(*bsn.getDEM());
      _Fd2HLattoGW3 = new grid(*bsn.getDEM());

      if(ctrl.sw_TPD){
       _d2H_MW1 = new grid(*bsn.getDEM());
       _d2H_MW2 = new grid(*bsn.getDEM());
       _d2H_TB1 = new grid(*bsn.getDEM());
       _d2H_TB2 = new grid(*bsn.getDEM());
     }
   }

   if(ctrl.sw_18O){
      //_d18Oinput = new grid(*bsn.getDEM(), -60);
    _d18Ocanopy_sum = new grid(*bsn.getDEM());
    _d18Osnowpack = new grid(ctrl.path_BasinFolder + ctrl.fn_d18Osnowpack, ctrl.MapType);
    _d18Osnowmelt = new grid(*bsn.getDEM());
    _d18Oponding = new grid(ctrl.path_BasinFolder + ctrl.fn_d18Osurface, ctrl.MapType);
    _d18Ochannel = new grid(ctrl.path_BasinFolder + ctrl.fn_d18Osurface, ctrl.MapType);
    _d18Oinfilt = new grid(*bsn.getDEM());
    _d18Osoil1 = new grid(ctrl.path_BasinFolder + ctrl.fn_d18Osoil1, ctrl.MapType);
    _d18Osoil2 = new grid(ctrl.path_BasinFolder + ctrl.fn_d18Osoil2, ctrl.MapType);
    _d18Osoil_12 = new grid(*bsn.getDEM());
    _d18Osoil3 = new grid(ctrl.path_BasinFolder + ctrl.fn_d18Osoil3, ctrl.MapType);
    _d18OsoilAv = new grid(*bsn.getDEM());
    _d18OGWall = new grid(*bsn.getDEM());
    _d18OGWtop = new grid(*bsn.getDEM());
    _d18OevapS_sum = new grid(*bsn.getDEM());
    _d18OevapI_sum = new grid(*bsn.getDEM());
    _d18OevapT_sum = new grid(*bsn.getDEM());
    _d18OGW1toChn = new grid(*bsn.getDEM());
    _d18OGW2toChn = new grid(*bsn.getDEM());
    _d18OGW3toChn = new grid(*bsn.getDEM());
    _d18OSrftoChn = new grid(*bsn.getDEM());
    _d18Orecharge = new grid(*bsn.getDEM());
    _d18Oleakage = new grid(*bsn.getDEM());
    _Fd18OLattoSrf = new grid(*bsn.getDEM());
    _Fd18OLattoChn = new grid(*bsn.getDEM());
    _Fd18OLattoGW1 = new grid(*bsn.getDEM());
    _Fd18OLattoGW2 = new grid(*bsn.getDEM());
    _Fd18OLattoGW3 = new grid(*bsn.getDEM());

    if(ctrl.sw_TPD){
     _d18O_MW1 = new grid(*bsn.getDEM());
     _d18O_MW2 = new grid(*bsn.getDEM());
     _d18O_TB1 = new grid(*bsn.getDEM());
     _d18O_TB2 = new grid(*bsn.getDEM());
   }
 }


 if(ctrl.sw_Cl){
  _cClcanopy_sum = new grid(*bsn.getDEM());
  _cClsnowpack = new grid(ctrl.path_BasinFolder + ctrl.fn_cClsnowpack, ctrl.MapType);
  _cClsnowmelt = new grid(*bsn.getDEM());
  _cClponding = new grid(ctrl.path_BasinFolder + ctrl.fn_cClsurface, ctrl.MapType);
  _cClchannel = new grid(ctrl.path_BasinFolder + ctrl.fn_cClsurface, ctrl.MapType);
  _cClinfilt = new grid(*bsn.getDEM());
  _cClsoil1 = new grid(ctrl.path_BasinFolder + ctrl.fn_cClsoil1, ctrl.MapType);
  _cClsoil2 = new grid(ctrl.path_BasinFolder + ctrl.fn_cClsoil2, ctrl.MapType);
  _cClsoil_12 = new grid(*bsn.getDEM());
  _cClsoil3 = new grid(ctrl.path_BasinFolder + ctrl.fn_cClsoil3, ctrl.MapType);
  _cClsoilAv = new grid(*bsn.getDEM());
  _cClGWall = new grid(*bsn.getDEM());
  _cClGWtop = new grid(*bsn.getDEM());
  _cClGW1toChn = new grid(*bsn.getDEM());
  _cClGW2toChn = new grid(*bsn.getDEM());
  _cClGW3toChn = new grid(*bsn.getDEM());
  _cClSrftoChn = new grid(*bsn.getDEM());
  _cClrecharge = new grid(*bsn.getDEM());
  _cClleakage = new grid(*bsn.getDEM());
  _FcClLattoSrf = new grid(*bsn.getDEM());
  _FcClLattoChn = new grid(*bsn.getDEM());
  _FcClLattoGW1 = new grid(*bsn.getDEM());
  _FcClLattoGW2 = new grid(*bsn.getDEM());
  _FcClLattoGW3 = new grid(*bsn.getDEM());

  if(ctrl.sw_TPD){
   _cCl_MW1 = new grid(*bsn.getDEM());
   _cCl_MW2 = new grid(*bsn.getDEM());
   _cCl_TB1 = new grid(*bsn.getDEM());
   _cCl_TB2 = new grid(*bsn.getDEM());
 }
}

if(ctrl.sw_Age){
      //_Ageinput = new grid(*bsn.getDEM(), -60);
  _Agecanopy_sum = new grid(*bsn.getDEM());
  _Agesnowpack = new grid(ctrl.path_BasinFolder + ctrl.fn_Agesnowpack, ctrl.MapType);
  _Agesnowmelt = new grid(*bsn.getDEM());
  _Ageponding = new grid(ctrl.path_BasinFolder + ctrl.fn_Agesurface, ctrl.MapType);
  _Agechannel = new grid(ctrl.path_BasinFolder + ctrl.fn_Agesurface, ctrl.MapType);
  _Ageinfilt = new grid(*bsn.getDEM());
  _Agesoil1 = new grid(ctrl.path_BasinFolder + ctrl.fn_Agesoil1, ctrl.MapType);
  _Agesoil2 = new grid(ctrl.path_BasinFolder + ctrl.fn_Agesoil2, ctrl.MapType);
  _Agesoil_12 = new grid(*bsn.getDEM());
  _Agesoil3 = new grid(ctrl.path_BasinFolder + ctrl.fn_Agesoil3, ctrl.MapType);
  _AgesoilAv = new grid(*bsn.getDEM());
  _AgeGWall = new grid(*bsn.getDEM());
  _AgeGWtop = new grid(*bsn.getDEM());
  _AgeevapS_sum = new grid(*bsn.getDEM());
  _AgeevapI_sum = new grid(*bsn.getDEM());
  _AgeevapT_sum = new grid(*bsn.getDEM());
  _AgeGW1toChn = new grid(*bsn.getDEM());
  _AgeGW2toChn = new grid(*bsn.getDEM());
  _AgeGW3toChn = new grid(*bsn.getDEM());
  _AgeSrftoChn = new grid(*bsn.getDEM());
  _Agerecharge = new grid(*bsn.getDEM());
  _Ageleakage = new grid(*bsn.getDEM());
  _FAgeLattoSrf = new grid(*bsn.getDEM());
  _FAgeLattoChn = new grid(*bsn.getDEM());
  _FAgeLattoGW1 = new grid(*bsn.getDEM());
  _FAgeLattoGW2 = new grid(*bsn.getDEM());
  _FAgeLattoGW3 = new grid(*bsn.getDEM());

      // Age domain
  std::ifstream file((ctrl.path_BasinFolder + ctrl.fn_AgeDomain).c_str());
  if (file.is_open()){
	//if (access((ctrl.path_BasinFolder + ctrl.fn_AgeDomain).c_str(), F_OK) != -1) {
   printf("Age domain file found! Ages will only be incremented in this 'control volume'...\n");
   _AgeDomain = new grid(ctrl.path_BasinFolder + ctrl.fn_AgeDomain, ctrl.MapType);
 }
 else{
   printf("Age domain file not found! Using the whole simulation domain as 'control volume'...\n");
   _AgeDomain = new grid(ctrl.path_BasinFolder + ctrl.fn_dem, ctrl.MapType);
 }

 if(ctrl.sw_TPD){
   _Age_MW1 = new grid(*bsn.getDEM());
   _Age_MW2 = new grid(*bsn.getDEM());
   _Age_MW12 = new grid(*bsn.getDEM());
   _Age_TB1 = new grid(*bsn.getDEM());
   _Age_TB2 = new grid(*bsn.getDEM());
   _Age_TB12 = new grid(*bsn.getDEM());
 }
}

try{

      //Partial check of maps mainly to make sure no no data is written within the valid domain
  CheckMapsTrck(ctrl, bsn);
      /*if(errno!=0){
	cout << "Error creating tracking maps: " << endl;
	throw string("  ");
      }*/

      // If Two-pore domain, initialize the maps based on inputs maps
  if(ctrl.sw_TPD){
   CalcInitTPD(bsn, ctrl);
	/*if(errno!=0){
	  cout << "Error calculating the initial tightly-bound / mobile tracking signatures: " << endl;
	  throw string("  ");
	  }*/
 }

} catch (string e){
  cout << "Check the  " << e << " maps, error " << strerror(errno) << endl;
  throw;
}


}catch (std::bad_alloc &)
{ cerr << " Cleaning tracking objects..." << "\n";

      // Ratios
if(_d2Hcanopy_sum)
	delete _d2Hcanopy_sum;
if(_d2Hsnowpack)
	delete _d2Hsnowpack;
if(_d2Hsnowmelt)
	delete _d2Hsnowmelt;
if(_d2Hponding)
	delete _d2Hponding;
if(_d2Hchannel)
  delete _d2Hchannel;
if(_d2Hinfilt)
  delete _d2Hinfilt;
if(_d2Hsoil1)
	delete _d2Hsoil1;
if(_d2Hsoil2)
	delete _d2Hsoil2;
if(_d2Hsoil_12)
	delete _d2Hsoil_12;
if(_d2Hsoil3)
	delete _d2Hsoil3;
if(_d2HsoilAv)
	delete _d2HsoilAv;
if(_d2HGWall)
	delete _d2HGWall;
if(_d2HGWtop)
  delete _d2HGWtop;
if(_d2HevapS_sum)
	delete _d2HevapS_sum;
if(_d2HevapI_sum)
	delete _d2HevapI_sum;
if(_d2HevapT_sum)
	delete _d2HevapT_sum;
if(_d2HGW1toChn)
	delete _d2HGW1toChn;
if(_d2HGW2toChn)
	delete _d2HGW2toChn;
if(_d2HGW3toChn)
	delete _d2HGW3toChn;
if(_d2HSrftoChn)
	delete _d2HSrftoChn;
if(_d2Hrecharge)
	delete _d2Hrecharge;
if(_d2Hleakage)
	delete _d2Hleakage;
if(_Fd2HLattoGW1)
	delete _Fd2HLattoGW1;
if(_Fd2HLattoGW2)
	delete _Fd2HLattoGW2;
if(_Fd2HLattoGW3)
	delete _Fd2HLattoGW3;
if(_Fd2HLattoSrf)
	delete _Fd2HLattoSrf;
if(_Fd2HLattoChn)
	delete _Fd2HLattoChn;

if(_d2H_MW1)
	delete _d2H_MW1;
if(_d2H_MW2)
	delete _d2H_MW2;
if(_d2H_TB1)
	delete _d2H_TB1;
if(_d2H_TB2)
	delete _d2H_TB2;

if(_d18Ocanopy_sum)
	delete _d18Ocanopy_sum;
if(_d18Osnowpack)
	delete _d18Osnowpack;
if(_d18Osnowmelt)
	delete _d18Osnowmelt;
if(_d18Oponding)
  delete _d18Oponding;
if(_d18Ochannel)
	delete _d18Ochannel;
if(_d18Oinfilt)
  delete _d18Oinfilt;
if(_d18Osoil1)
	delete _d18Osoil1;
if(_d18Osoil2)
	delete _d18Osoil2;
if(_d18Osoil_12)
	delete _d18Osoil_12;
if(_d18Osoil3)
	delete _d18Osoil3;
if(_d18OsoilAv)
	delete _d18OsoilAv;
if(_d18OGWall)
	delete _d18OGWall;
if(_d18OGWtop)
  delete _d18OGWtop;
if(_d18OevapS_sum)
	delete _d18OevapS_sum;
if(_d18OevapI_sum)
	delete _d18OevapI_sum;
if(_d18OevapT_sum)
	delete _d18OevapT_sum;
  if(_d18OGW1toChn)
  	delete _d18OGW1toChn;
  if(_d18OGW2toChn)
  	delete _d18OGW2toChn;
  if(_d18OGW3toChn)
  	delete _d18OGW3toChn;
  if(_d18OSrftoChn)
  	delete _d18OSrftoChn;
  if(_d18Orecharge)
  	delete _d18Orecharge;
  if(_d18Oleakage)
  	delete _d18Oleakage;
  if(_Fd18OLattoGW1)
  	delete _Fd18OLattoGW1;
  if(_Fd18OLattoGW2)
  	delete _Fd18OLattoGW2;
  if(_Fd18OLattoGW3)
  	delete _Fd18OLattoGW3;
if(_Fd18OLattoSrf)
	delete _Fd18OLattoSrf;
if(_Fd18OLattoChn)
	delete _Fd18OLattoChn;
if(_d18O_MW1)
	delete _d18O_MW1;
if(_d18O_MW2)
	delete _d18O_MW2;
if(_d18O_TB1)
	delete _d18O_TB1;
if(_d18O_TB2)
	delete _d18O_TB2;

if(_cClcanopy_sum)
	delete _cClcanopy_sum;
if(_cClsnowpack)
	delete _cClsnowpack;
if(_cClsnowmelt)
	delete _cClsnowmelt;
if(_cClponding)
  delete _cClponding;
if(_cClchannel)
	delete _cClchannel;
if(_cClinfilt)
  delete _cClinfilt;
if(_cClsoil1)
	delete _cClsoil1;
if(_cClsoil2)
	delete _cClsoil2;
if(_cClsoil_12)
	delete _cClsoil_12;
if(_cClsoil3)
	delete _cClsoil3;
if(_cClsoilAv)
	delete _cClsoilAv;
if(_cClGWall)
	delete _cClGWall;
if(_cClGWtop)
  delete _cClGWtop;
  if(_cClGW1toChn)
  	delete _cClGW1toChn;
  if(_cClGW2toChn)
  	delete _cClGW2toChn;
  if(_cClGW3toChn)
  	delete _cClGW3toChn;
  if(_cClSrftoChn)
  	delete _cClSrftoChn;
  if(_cClrecharge)
  	delete _cClrecharge;
  if(_cClleakage)
  	delete _cClleakage;
  if(_FcClLattoGW1)
  	delete _FcClLattoGW1;
  if(_FcClLattoGW2)
  	delete _FcClLattoGW2;
  if(_FcClLattoGW3)
  	delete _FcClLattoGW3;
if(_FcClLattoSrf)
	delete _FcClLattoSrf;
if(_FcClLattoChn)
	delete _FcClLattoChn;
if(_cCl_MW1)
	delete _cCl_MW1;
if(_cCl_MW2)
	delete _cCl_MW2;
if(_cCl_TB1)
	delete _cCl_TB1;
if(_cCl_TB2)
	delete _cCl_TB2;

if(_Agecanopy_sum)
	delete _Agecanopy_sum;
if(_Agesnowpack)
	delete _Agesnowpack;
if(_Agesnowmelt)
	delete _Agesnowmelt;
if(_Ageponding)
  delete _Ageponding;
if(_Agechannel)
	delete _Agechannel;
if(_Ageinfilt)
    delete _Ageinfilt;
if(_Agesoil1)
	delete _Agesoil1;
if(_Agesoil2)
	delete _Agesoil2;
if(_Agesoil_12)
	delete _Agesoil_12;
if(_Agesoil3)
	delete _Agesoil3;
if(_AgesoilAv)
	delete _AgesoilAv;
if(_AgeGWall)
	delete _AgeGWall;
if(_AgeGWtop)
  delete _AgeGWtop;
if(_AgeevapS_sum)
	delete _AgeevapS_sum;
if(_AgeevapI_sum)
	delete _AgeevapI_sum;
if(_AgeevapT_sum)
	delete _AgeevapT_sum;
  if(_AgeGW1toChn)
  	delete _AgeGW1toChn;
  if(_AgeGW2toChn)
  	delete _AgeGW2toChn;
  if(_AgeGW3toChn)
  	delete _AgeGW3toChn;
  if(_AgeSrftoChn)
  	delete _AgeSrftoChn;
  if(_Agerecharge)
  	delete _Agerecharge;
  if(_Ageleakage)
  	delete _Ageleakage;
  if(_FAgeLattoGW1)
  	delete _FAgeLattoGW1;
  if(_FAgeLattoGW2)
  	delete _FAgeLattoGW2;
  if(_FAgeLattoGW3)
  	delete _FAgeLattoGW3;
if(_FAgeLattoSrf)
	delete _FAgeLattoSrf;
if(_FAgeLattoChn)
	delete _FAgeLattoChn;
if(_AgeDomain)
	delete _AgeDomain;
if(_Age_MW1)
	delete _Age_MW1;
if(_Age_MW2)
	delete _Age_MW2;
if(_Age_MW12)
	delete _Age_MW12;
if(_Age_TB1)
	delete _Age_TB1;
if(_Age_TB2)
	delete _Age_TB2;
if(_Age_TB12)
	delete _Age_TB12;

throw;
}
}
