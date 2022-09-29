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
* TrackingDestruct.cpp
*
*  Created on: Feb 13, 2017
*      Author: Sylvain Kuppel
*/

#include "Tracking.h"

Tracking::~Tracking(){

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
  if (_AgeDomain)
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

}
