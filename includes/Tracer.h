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
 * Tracer.h
 *
 *  Created on: Dec 8, 2022
 *      Author: Sylvain Kuppel
 *
 */

#ifndef TRACER_H_
#define TRACER_H_

#include "Grid.h"
#include "SortGrid.h"

using namespace std;

struct Tracer {

  string _name ;

  //Spatial distribution of tracked signatures (d2H, d18O, age) in the compartments

  grid *_air ; //*_precip ;
  // Canopy (avg over veg fractions)
  grid *_canopy_sum ;
  // Snow
  grid *_snowpack, *_snowmelt ;
  // Surface
  grid *_ponding, *_channel, *_infilt, *_exfilt ;
  // Soil
  grid *_soilL1, *_soilL2,  *_soilL1L2, *_soilL3, *_soilAv ;
  // Mobile and tightly-bound water
  grid *_soilMW1, *_soilMW2, *_soilTB1, *_soilTB2, *_soilMW12, *_soilTB12;
  // Groundwater (all, uppermost part)
  grid *_GWall, *_GWtop ;
  // Signature of evaporating water (not for Cl)
  grid *_evapS_sum, *_evapI_sum, *_evapT_sum ;
  // Signature of outgoing water
  grid *_FLattoSrf, *_FLattoChn, *_FLattoGW1, *_FLattoGW2, *_FLattoGW3, *_leakage;
  // Internal age contributions
  grid *_GW1toChn, *_GW2toChn, *_GW3toChn, *_SrftoChn, *_recharge;
  //vectors containing signature of water output for each cell with no drainage (ldd value of 5).
  // The vectCell structure contains the row and col
  //of that cell with no output and the area draining to that cell
  // surface & groundwater output
  vectCells _OvlndOutput, _Gw1trOutput, _Gw2trOutput, _Gw3trOutput;

  //Constructor & Destructor
  Tracer();
  ~Tracer();

  int CreateGrids(grid *base);

  // ------------------------------------------------------------------------------------------
};

#endif /* TRACER_H_ */
