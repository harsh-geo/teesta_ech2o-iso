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
 * TotalFluxes_d18O.cpp
 *
 *  Created on: Jul 13, 2022
 *      Author: sylvain kuppel
 */

#include "Budget.h"

// Long-term mass fluxes, for mass balance error calculation

void Budget::TotalPrecipitation_d18O(const grid* map1, const grid* map2, const Atmosphere *atm)
{
  precipitation_d18O += AccountTrckFluxes(map1, map2, atm);
  //precipitation_d18O = AccountTrckFluxes(map1, map2, atm);
}

void Budget::TotalEvaporationI_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  evaporationI_d18O += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalEvaporationS_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  evaporationS_d18O += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalTranspiration_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  transpiration_d18O += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalBedrockLeakage_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  leakage_d18O += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalOvlndFlow_d18O(const vectCells* timeseries1, const vectCells* timeseries2)
{
  ovlndflow_d18O += AccountTrckFluxes(timeseries1, timeseries2);
  //ovlndflow_d18O = AccountTrckFluxes(timeseries1, timeseries2);
}

void Budget::TotalGrndFlow_d18O(const vectCells* timeseries1, const vectCells* timeseries2,
    const vectCells* timeseries3, const vectCells* timeseries4,
    const vectCells* timeseries5, const vectCells* timeseries6)
{
  gwtrflow_d18O += AccountTrckFluxes(timeseries1, timeseries2) +
      AccountTrckFluxes(timeseries3, timeseries4) +
      AccountTrckFluxes(timeseries5, timeseries6) ;
}

// Instantaneous tracer reporting, for Basin*Summary.txt

void Budget::InstPrecipitation_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  d18Oprecip = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstSnowmelt_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  d18Osnowmelt = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstInfiltration_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  d18Oinfilt = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporation_d18O(const grid* evapS, const grid* CevapS,
         const grid* evapI, const grid* CevapI,
         const grid* evapT, const grid* CevapT,
         const Basin *b)
{
  d18OET = AccountTrckET(evapS, CevapS,evapI, CevapI, evapT, CevapT, b);
}

void Budget::InstEvaporationI_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  d18OevapI = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporationS_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  d18OevapS = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstTranspiration_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  d18OevapT = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstRecharge_d18O(const grid *map1, const grid *map2, const Basin *b)
{
  d18Orecharge = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstBedrockLeakage_d18O(const grid* map1, const grid* map2, const Basin *b)
{
  d18Oleakage = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstSrftoChn_d18O(const grid *map1, const grid *map2, const Basin *b)
{
  d18Osrftochn = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstGW1toChn_d18O(const grid *map1, const grid *map2, const Basin *b)
{
  d18Ogw1tochn = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW2toChn_d18O(const grid *map1, const grid *map2, const Basin *b)
{
  d18Ogw2tochn = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW3toChn_d18O(const grid *map1, const grid *map2, const Basin *b)
{
  d18Ogw3tochn = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstOvlndFlow_d18O(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d18OOvlndOut = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstGrndFlow1_d18O(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d18OGW1Out = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow2_d18O(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d18OGW2Out = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow3_d18O(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d18OGW3Out = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstOut_d18O(const grid* evapS, const grid* CevapS,
       const grid* evapI, const grid* CevapI,
       const grid* evapT, const grid* CevapT,
       const grid* leakage, const grid* Cleakage,
       const vectCells *OvlndOut, const vectCells *COvlndOut,
       const vectCells *GW1Out, const vectCells *CGW1Out,
       const vectCells *GW2Out, const vectCells *CGW2Out,
       const vectCells *GW3Out, const vectCells *CGW3Out,
       const Basin *b)
{
  d18OOut = AccountTrckOut(evapS, CevapS,evapI, CevapI, evapT, CevapT,
        leakage, Cleakage, OvlndOut, COvlndOut,
        GW1Out, CGW1Out, GW2Out, CGW2Out, GW3Out, CGW3Out, b);
}
