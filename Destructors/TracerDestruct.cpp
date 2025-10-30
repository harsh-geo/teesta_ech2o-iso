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
 * TracerDestruct.cpp
 *
 *  Created on: Jan 5, 2023
 *      Author: Sylvain Kuppel
 */

#include "Tracer.h"

Tracer::~Tracer(){

	if(_air)
		delete(_air);
	if(_canopy_sum)
		delete(_canopy_sum);
  if(_snowpack)
		delete(_snowpack);
  if(_snowmelt)
		delete(_snowmelt);
  if(_ponding)
		delete(_ponding);
  if(_channel)
		delete(_channel);
  if(_infilt)
	 	delete(_infilt);
  if(_soilL1)
		delete(_soilL1);
  if(_soilL2)
		delete(_soilL2);
  if(_soilL1L2)
		delete(_soilL1L2);
  if(_soilL3)
		delete(_soilL3);
  if(_soilAv)
		delete(_soilAv);
  if(_GWall)
		delete(_GWall);
  if(_GWtop)
		delete(_GWtop);
  if(_evapS_sum)
		delete(_evapS_sum);
  if(_evapI_sum)
		delete(_evapI_sum);
  if(_evapT_sum)
		delete(_evapT_sum);
  if(_GW1toChn)
		delete(_GW1toChn);
  if(_GW2toChn)
		delete(_GW2toChn);
  if(_GW3toChn)
		delete(_GW3toChn);
  if(_SrftoChn)
		delete(_SrftoChn);
	if(_exfilt)
	 	delete(_exfilt);
  if(_recharge)
		delete(_recharge);
  if(_leakage)
		delete(_leakage);
  if(_FLattoSrf)
		delete(_FLattoSrf);
  if(_FLattoChn)
		delete(_FLattoChn);
  if(_FLattoGW1)
		delete(_FLattoGW1);
	if(_FLattoGW2)
		delete(_FLattoGW2);
	if(_FLattoGW3)
		delete(_FLattoGW3);
  if(_soilMW1)
		delete(_soilMW1);
  if(_soilMW2)
		delete(_soilMW2);
  if(_soilTB1)
		delete(_soilTB1);
  if(_soilTB2)
		delete(_soilTB2);

}
