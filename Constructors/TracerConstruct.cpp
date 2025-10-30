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
 * TracerConstruct.cpp
 *
 *  Created on: Dec 15, 2022
 *      Author: Sylvain Kuppel
 */

#include "Tracer.h"

Tracer::Tracer(){

  // Construct NULL pointer in case the object is not fully constructed
  // (avoids memory leak)
  _air = NULL ;
  _canopy_sum = NULL;
  _snowpack = NULL;
  _snowmelt = NULL;
  _ponding = NULL;
  _channel = NULL;
  _infilt = NULL ;
  _exfilt = NULL ;
  _soilL1 = NULL;
  _soilL2 = NULL;
  _soilL1L2 = NULL;
  _soilL3 = NULL;
  _soilAv = NULL;
  _GWall = NULL;
  _GWtop = NULL;
  _evapS_sum = NULL;
  _evapI_sum = NULL;
  _evapT_sum = NULL;
  _GW1toChn = NULL;
  _GW2toChn = NULL;
  _GW3toChn = NULL;
  _SrftoChn = NULL;
  _recharge = NULL;
  _leakage = NULL;
  _FLattoSrf = NULL;
  _FLattoChn = NULL;
  _FLattoGW1 = NULL;
  _FLattoGW2 = NULL;
  _FLattoGW3 = NULL;
  _soilMW1 = NULL;
  _soilMW2 = NULL;
  _soilTB1 = NULL;
  _soilTB2 = NULL;

}

// TracerVeg::TracerVeg(){
//
//   // Construct NULL pointer in case the object is not fully constructed
//   // (avoids memory leak)
//   _canopy = NULL ;
//   _evapS = NULL ;
//   _evapI = NULL ;
//   _evapT = NULL ;
//
// }
