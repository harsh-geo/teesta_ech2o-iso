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
 * TotalFluxes_tracers.cpp
 *
 *  Created on: Jul 13, 2022
 *      Author: sylvain kuppel
 */

#include "Budget.h"

// Long-term mass fluxes, for mass balance error calculation

void Budget::TotalPrecipitation_tracers(UINT4 n, const grid* map1,
  const grid* map2, const Atmosphere *atm)
{
  precipitation_trc[n] += AccountTrckFluxes(map1, map2, atm);
  //precipitation_tracers = AccountTrckFluxes(map1, map2, atm);
}

void Budget::TotalIrrigation_tracers(UINT4 n, const grid* map1,
  const grid* map2, const Atmosphere *atm)
{
  irrigation_trc[n] += AccountTrckFluxes(map1, map2, atm);
  //precipitation_tracers = AccountTrckFluxes(map1, map2, atm);
}


void Budget::TotalEvaporationI_tracers(UINT4 n,
  const grid* map1, const grid* map2, const Basin *b)
{
  evaporationI_trc[n] += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalEvaporationS_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  evaporationS_trc[n] += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalTranspiration_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  transpiration_trc[n] += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalBedrockLeakage_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  leakage_trc[n] += AccountTrckFluxes(map1, map2, b);
}

void Budget::TotalOvlndFlow_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2)
{
  ovlndflow_trc[n] += AccountTrckFluxes(timeseries1, timeseries2);
  //ovlndflow_tracers = AccountTrckFluxes(timeseries1, timeseries2);
}

void Budget::TotalGrndFlow_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2,
    const vectCells* timeseries3, const vectCells* timeseries4,
    const vectCells* timeseries5, const vectCells* timeseries6)
{
  gw1trflow_trc[n] += AccountTrckFluxes(timeseries1, timeseries2) ;
  gw2trflow_trc[n] += AccountTrckFluxes(timeseries3, timeseries4) ;
  gw3trflow_trc[n] += AccountTrckFluxes(timeseries5, timeseries6) ;
}

// Instantaneous tracer reporting, for Basin*Summary.txt

void Budget::InstPrecipitation_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  Cprecip[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstIrrigation_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  Cirrig[n] = AccountTrckFluxes2(map1, map2, b);
}


void Budget::InstSnowmelt_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  Csnowmelt[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstInfiltration_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  Cinfilt[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporation_tracers(UINT4 n, const grid* evapS, const grid* CevapS,
         const grid* evapI, const grid* CevapI,
         const grid* evapT, const grid* CevapT,
         const Basin *b)
{
  Cevap[n] = AccountTrckET(evapS, CevapS,evapI, CevapI, evapT, CevapT, b);
}

void Budget::InstEvaporationI_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  CevapI[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstEvaporationS_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  CevapS[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstTranspiration_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  CevapT[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstExfiltration_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  Cexfilt[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstRecharge_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b)
{
  Crecharge[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstBedrockLeakage_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b)
{
  Cleakage[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstSrftoChn_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b)
{
  Csrftochn[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstGW1toChn_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b)
{
  Cgw1tochn[n] = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW2toChn_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b)
{
  Cgw2tochn[n] = AccountTrckFluxes2(map1, map2, b);
}
void Budget::InstGW3toChn_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b)
{
  Cgw3tochn[n] = AccountTrckFluxes2(map1, map2, b);
}

void Budget::InstOvlndFlow_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2)
{
  CovlndOut[n] = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstGrndFlow1_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2)
{
  Cgw1Out[n] = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow2_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2)
{
  Cgw2Out[n] = AccountTrckFluxes2(timeseries1, timeseries2);
}
void Budget::InstGrndFlow3_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2)
{
  Cgw3Out[n] = AccountTrckFluxes2(timeseries1, timeseries2);
}

void Budget::InstOut_tracers(UINT4 n, const grid* evapS, const grid* CevapS,
       const grid* evapI, const grid* CevapI,
       const grid* evapT, const grid* CevapT,
       const grid* leakage, const grid* Cleakage,
       const vectCells *OvlndOut, const vectCells *COvlndOut,
       const vectCells *GW1Out, const vectCells *CGW1Out,
       const vectCells *GW2Out, const vectCells *CGW2Out,
       const vectCells *GW3Out, const vectCells *CGW3Out,
       const Basin *b)
{
  Cout[n] = AccountTrckOut(evapS, CevapS,evapI, CevapI, evapT, CevapT,
        leakage, Cleakage, OvlndOut, COvlndOut,
        GW1Out, CGW1Out, GW2Out, CGW2Out, GW3Out, CGW3Out, b);
}
