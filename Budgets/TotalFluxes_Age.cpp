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
 * TotalFluxes_Age.cpp
 *
 *  Created on: Jul 13, 2022
 *      Author: sylvain kuppel
 */

#include "Budget.h"

// The water that already entered is kept in the balance and "aging" as well

// Long-term mass fluxes, for mass balance error calculation

void Budget::TotalPrecipitation_Age()
{
  precipitation_Age += precipitation * dt / 86400;
  //precipitation_Age = 0;
}

void Budget::TotalEvaporationI_Age(const grid* map1, const grid* map2, const Basin *b)
{
  evaporationI_Age += evaporationI * dt /86400 + AccountTrckFluxes(map1, map2, b);
  //evaporationI_Age = AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalEvaporationS_Age(const grid* map1, const grid* map2, const Basin *b)
{
  evaporationS_Age += evaporationS * dt /86400 + AccountTrckFluxes(map1, map2, b);
  //evaporationS_Age = AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalTranspiration_Age(const grid* map1, const grid* map2, const Basin *b)
{
  transpiration_Age += transpiration * dt /86400 + AccountTrckFluxes(map1, map2, b);
  //transpiration_Age = AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalBedrockLeakage_Age(const grid* map1, const grid* map2, const Basin *b)
{
  leakage_Age += leakage * dt / 86400 + AccountTrckFluxes(map1, map2, b);
  //leakage_Age = AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalOvlndFlow_Age(const vectCells* timeseries1, const vectCells* timeseries2)
{
  ovlndflow_Age += ovlndflow * dt / 86400 + AccountTrckFluxes(timeseries1, timeseries2);
  //ovlndflow_Age = AccountTrckFluxes(timeseries1, timeseries2);
}

void Budget::TotalGrndFlow_Age(const vectCells* timeseries1, const vectCells* timeseries2,
    const vectCells* timeseries3, const vectCells* timeseries4,
    const vectCells* timeseries5, const vectCells* timeseries6)
{
  gwtrflow_Age += (gw1trflow+gw2trflow+gw3trflow) * dt / 86400 +
    AccountTrckFluxes(timeseries1, timeseries2) +
    AccountTrckFluxes(timeseries3, timeseries4) +
    AccountTrckFluxes(timeseries5, timeseries6) ;
}

// Instantaneous tracer reporting, for Basin*Summary.txt

void Budget::InstSnowmelt_Age(const grid* map1, const grid* map2, const Basin *b)
{
  Agesnowmelt = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstInfiltration_Age(const grid* map1, const grid* map2, const Basin *b)
{
  Ageinfilt = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporation_Age(const grid* evapS, const grid* CevapS,
         const grid* evapI, const grid* CevapI,
         const grid* evapT, const grid* CevapT,
         const Basin *b)
{
  AgeET = AccountTrckET(evapS, CevapS,evapI, CevapI, evapT, CevapT, b);
}

void Budget::InstEvaporationI_Age(const grid* map1, const grid* map2, const Basin *b)
{
  AgeevapI = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporationS_Age(const grid* map1, const grid* map2, const Basin *b)
{
  AgeevapS = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstTranspiration_Age(const grid* map1, const grid* map2, const Basin *b)
{
  AgeevapT = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstRecharge_Age(const grid *map1, const grid *map2, const Basin *b)
{
  Agerecharge = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstBedrockLeakage_Age(const grid* map1, const grid* map2, const Basin *b)
{
  Ageleakage = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstSrftoChn_Age(const grid *map1, const grid *map2, const Basin *b)
{
  Agesrftochn = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstGW1toChn_Age(const grid *map1, const grid *map2, const Basin *b)
{
  Agegw1tochn = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW2toChn_Age(const grid *map1, const grid *map2, const Basin *b)
{
  Agegw2tochn = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW3toChn_Age(const grid *map1, const grid *map2, const Basin *b)
{
  Agegw3tochn = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstOvlndFlow_Age(const vectCells* timeseries1, const vectCells* timeseries2)
{
  AgeOvlndOut = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstGrndFlow1_Age(const vectCells* timeseries1, const vectCells* timeseries2)
{
  AgeGW1Out = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow2_Age(const vectCells* timeseries1, const vectCells* timeseries2)
{
  AgeGW2Out = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow3_Age(const vectCells* timeseries1, const vectCells* timeseries2)
{
  AgeGW3Out = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstOut_Age(const grid* evapS, const grid* CevapS,
       const grid* evapI, const grid* CevapI,
       const grid* evapT, const grid* CevapT,
       const grid* leakage, const grid* Cleakage,
       const vectCells *OvlndOut, const vectCells *COvlndOut,
       const vectCells *GW1Out, const vectCells *CGW1Out,
       const vectCells *GW2Out, const vectCells *CGW2Out,
       const vectCells *GW3Out, const vectCells *CGW3Out,
       const Basin *b)
{
  // In days
  AgeOut = AccountTrckOut(evapS, CevapS,evapI, CevapI, evapT, CevapT,
        leakage, Cleakage, OvlndOut, COvlndOut,
        GW1Out, CGW1Out, GW2Out, CGW2Out, GW3Out, CGW3Out, b);
}
