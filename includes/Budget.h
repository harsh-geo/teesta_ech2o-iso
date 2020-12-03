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
 * Budget.h
 *
 *  Created on: Mar 8, 2010
 *      Author: Marco Maneta
 */

#ifndef BUDGET_H_
#define BUDGET_H_

#include "Basin.h"
#include "Atmosphere.h"
#include "InitConf.h"

struct Budget {


  double dt;
  double MBErr;

  //init storages
  double initsnowpack; //m3
  double initponding; //m3
  //double initvadose; //m3
  double initL1, initL2, initL3; //m3
  //double initgravwater; //m3
  //double initgrndwater; //m3
  double initGW;
  //storages
  REAL8 canopy; //m3
  double snowpack; //m3
  double ponding; //m3
  double vadose; //m3
  double soilL1, soilL2, soilL3; //m3
  double rootzone; //m3
  //double gravwater; //m3
  double grndwater; //m3
  
  //water inputs
  double precipitation;
  double snowfall;
  
  
  //water outputs
  double evaporation; //m3s-1
  double evaporationS; //m3s-1
  double evaporationI; //m3s-1
  double transpiration; //m3s-1
  double leakage; //m3s-1
  double ovlndflow; //m3s-1
  double gwtrflow; //m3s-1
  
  // internal fluxes
  double gwtochn; //m3
  double srftochn; //m3
  double recharge; //m3
  
  //saturation extent
  double satarea; //%
  
  double AccountFluxes(const grid *map, const Basin *b);
  double AccountFluxes(const grid *map, const Atmosphere *b);
  double AccountFluxes(const vectCells *timeseries, const Basin *b);
  double AccountStorages(const grid *map, const Basin *b);
  double AccountStorages(const grid *map1, const grid *map2, const Basin *b);
  double AccountRelArea(const grid *map, const Basin *b);
  
  void TotalPrecipitation(const grid* map, const Atmosphere *b);
  void TotalEvaporation(const grid* map, const Basin *b);
  void TotalEvaporationS(const grid* map, const Basin *b);
  void TotalEvaporationI(const grid* map, const Basin *b);
  void TotalTranspiration(const grid* map, const Basin *b);
  void TotalBedrockLeakage(const grid* map, const Basin*b);
  void TotalOvlndFlow(const vectCells *timeseries, const Basin *b);
  void TotalGrndFlow(const vectCells *timeseries, const Basin*b);
  void TotalStorage(	const grid *Canopy,
			const grid *Snow,
			const grid *Ponding,
			//const grid *Vadose,
			const grid *SoilL1,
			const grid *SoilL2,
			const grid *SoilL3,
			//const grid *GravWater,
			const grid *GrndWater,
			const grid *ProotL1, const grid *ProotL2, const grid *ProotL3,
			const Basin *b);
  void TotalSaturationArea(const grid* map, const Basin*b);
  void TotalGWtoChn(const grid* map, const Basin*b);
  void TotalSrftoChn(const grid* map, const Basin*b);
  void TotalRecharge(const grid* map, const Basin*b);

  void MassBalanceError();

  //constructor inline
  Budget(const Basin *b, const Control *ctrl)
  {
    dt = ctrl->dt;
    canopy = 0;
    snowpack = 0;
    ponding = 0;
    soilL1 = 0;
    soilL2 = 0;
    soilL3 = 0;
    rootzone = 0;
    //vadose = 0;
    //gravwater = 0;
    grndwater = 0;
    precipitation = 0;
    snowfall = 0;

    evaporation = 0;
    evaporationS = 0;
    evaporationI = 0;
    transpiration = 0;
    leakage = 0;
    ovlndflow = 0;
    gwtrflow = 0;

    recharge = 0;
    srftochn = 0;
    gwtochn = 0;
    satarea = 0;
    
    //calculate initial storages
    initsnowpack = AccountStorages(b->getSnowWaterEquiv(), b);
    initponding = AccountStorages(b->getPondingWater(), b);
    //initvadose = AccountStorages(b->getSoilWaterDepth(), b);
    initL1 = AccountStorages(b->getSoilWaterDepthL1(), b);
    initL2 = AccountStorages(b->getSoilWaterDepthL2(), b);
    initL3 = AccountStorages(b->getSoilWaterDepthL3(), b);
    initGW = AccountStorages(b->getInitGroundwater(), b);
    //initgravwater = AccountStorages(b->getGravityWater(), b);
    //initgrndwater = AccountStorages(b->getGrndWater(),b);

  }

};

#endif /* BUDGET_H_ */
