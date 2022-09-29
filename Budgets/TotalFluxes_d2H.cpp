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
 * TotalFluxes_d2H.cpp
 *
 *  Created on: Jul 13, 2022
 *      Author: sylvain kuppel
 */

#include "Budget.h"

// Long-term mass fluxes, for mass balance error calculation

void Budget::TotalPrecipitation_d2H(const grid* map1, const grid* map2, const Atmosphere *atm)
{
  precipitation_d2H += AccountTrckFluxes(map1, map2, atm);
  //precipitation_d2H = AccountTrckFluxes(map1, map2, atm);
}

void Budget::TotalEvaporationI_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  evaporationI_d2H += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalEvaporationS_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  evaporationS_d2H += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalTranspiration_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  transpiration_d2H += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalBedrockLeakage_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  leakage_d2H += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalOvlndFlow_d2H(const vectCells* timeseries1, const vectCells* timeseries2)
{
  ovlndflow_d2H += AccountTrckFluxes(timeseries1, timeseries2);
  //ovlndflow_d2H = AccountTrckFluxes(timeseries1, timeseries2);
}

void Budget::TotalGrndFlow_d2H(const vectCells* timeseries1, const vectCells* timeseries2,
    const vectCells* timeseries3, const vectCells* timeseries4,
    const vectCells* timeseries5, const vectCells* timeseries6)
{
  gwtrflow_d2H += AccountTrckFluxes(timeseries1, timeseries2) +
      AccountTrckFluxes(timeseries3, timeseries4) +
      AccountTrckFluxes(timeseries5, timeseries6) ;
}

// Instantaneous tracer reporting, for Basin*Summary.txt

void Budget::InstPrecipitation_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  d2Hprecip = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstSnowmelt_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  d2Hsnowmelt = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstInfiltration_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  d2Hinfilt = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporation_d2H(const grid* evapS, const grid* CevapS,
         const grid* evapI, const grid* CevapI,
         const grid* evapT, const grid* CevapT,
         const Basin *b)
{
  d2HET = AccountTrckET(evapS, CevapS,evapI, CevapI, evapT, CevapT, b);
}

void Budget::InstEvaporationI_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  d2HevapI = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporationS_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  d2HevapS = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstTranspiration_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  d2HevapT = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstRecharge_d2H(const grid *map1, const grid *map2, const Basin *b)
{
  d2Hrecharge = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstBedrockLeakage_d2H(const grid* map1, const grid* map2, const Basin *b)
{
  d2Hleakage = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstSrftoChn_d2H(const grid *map1, const grid *map2, const Basin *b)
{
  d2Hsrftochn = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstGW1toChn_d2H(const grid *map1, const grid *map2, const Basin *b)
{
  d2Hgw1tochn = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW2toChn_d2H(const grid *map1, const grid *map2, const Basin *b)
{
  d2Hgw2tochn = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW3toChn_d2H(const grid *map1, const grid *map2, const Basin *b)
{
  d2Hgw3tochn = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstOvlndFlow_d2H(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d2HOvlndOut = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstGrndFlow1_d2H(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d2HGW1Out = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow2_d2H(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d2HGW2Out = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow3_d2H(const vectCells* timeseries1, const vectCells* timeseries2)
{
  d2HGW3Out = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstOut_d2H(const grid* evapS, const grid* CevapS,
       const grid* evapI, const grid* CevapI,
       const grid* evapT, const grid* CevapT,
       const grid* leakage, const grid* Cleakage,
       const vectCells *OvlndOut, const vectCells *COvlndOut,
       const vectCells *GW1Out, const vectCells *CGW1Out,
       const vectCells *GW2Out, const vectCells *CGW2Out,
       const vectCells *GW3Out, const vectCells *CGW3Out,
       const Basin *b)
{
  d2HOut = AccountTrckOut(evapS, CevapS,evapI, CevapI, evapT, CevapT,
        leakage, Cleakage, OvlndOut, COvlndOut,
        GW1Out, CGW1Out, GW2Out, CGW2Out, GW3Out, CGW3Out, b);
}
