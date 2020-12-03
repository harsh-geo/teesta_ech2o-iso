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
 *    Marco Maneta
 *******************************************************************************/
/*
 * Report2screen.cpp
 *
 *  Created on: Aug 2, 2010
 *      Author: Marco.Maneta
 */

#include "Sativa.h"

int Report2Screen(){

  UINT4 ncell = oBasin->getSortedGrid().cells.size();
  REAL8 dx = oBasin->getCellSize();
  REAL8 area = ncell * dx * dx;

  // For the splash screen, using mm for flux and stores
  // makes things more obvious than m3 (to check quickly)!
  // m3 is kept for BasinSummary.txt
  
  //printf("\nTotal Precipitation (m3):  %.2f \t", oBudget->precipitation);
  printf("\nTotal Precipitation (mm):  %.2f \t", 1000 * oBudget->precipitation / area);
  ofSummary << oBudget->precipitation << "\t";

  //printf("SWE (m3): %.2f \n", oBudget->snowpack);
  printf("SWE (mm): %.2f \n", 1000 * oBudget->snowpack / area);
  ofSummary << oBudget->snowpack << "\t";

  //printf("Canopy Storage (m3): %.2f \t", oBudget->canopy);
  printf("Interception storage (mm): %.2f \t", 1000 * oBudget->canopy /area);
  ofSummary << oBudget->canopy << "\t";

  //printf("Ponding (m3): %.2f \n", oBudget->ponding);
  printf("Ponding (mm): %.2f \n", 1000 * oBudget->ponding / area);
  ofSummary << oBudget->ponding << "\t";

  //printf("Soil water (m3): %.2f \t", oBudget->vadose);
  printf("Soil water (mm): %.2f \n", 1000 * oBudget->vadose / area);
  ofSummary << oBudget->vadose << "\t";

  // Only for budget Summary: each layer
  ofSummary << oBudget->soilL1 << "\t";
  ofSummary << oBudget->soilL2 << "\t";
  ofSummary << oBudget->soilL3 << "\t";
  
  //printf("of which Groundwater (m3): %.2f \n", oBudget->grndwater);
  printf("of which RootZone water (mm): %.2f \t", 1000 * oBudget->rootzone / area);
  ofSummary << oBudget->rootzone << "\t";
  
  //printf("of which Groundwater (m3): %.2f \n", oBudget->grndwater);
  printf(", and Groundwater (mm): %.2f \n", 1000 * oBudget->grndwater / area);
  ofSummary << oBudget->grndwater << "\t";

  //printf("Total Evapotranspiration (m3): %.2f \t", oBudget->evaporation);
  printf("Total Evapotranspiration (mm): %.2f \t", 1000 * oBudget->evaporation / area);
  ofSummary << oBudget->evaporation << "\t";

  //printf("Total Soil Evaporation (m3): %.2f \n", oBudget->evaporationS);
  printf("Total Soil Evaporation (mm): %.2f \n", 1000 * oBudget->evaporationS /area);
  ofSummary << oBudget->evaporationS << "\t";

  //printf("Total Canopy Evaporation (m3): %.2f \t", oBudget->evaporationI);
  printf("Total Canopy Evaporation (mm): %.2f \t", 1000 * oBudget->evaporationI / area);
  ofSummary << oBudget->evaporationI << "\t";

  //printf("Total Transpiration (m3): %.2f \n", oBudget->transpiration);
  printf("Total Transpiration (mm): %.2f \n", 1000 * oBudget->transpiration / area);
  ofSummary << oBudget->transpiration << "\t";

  //printf("Bedrock Leak (m3): %.2f \n", oBudget->leakage);
  printf("Bedrock Leak (mm): %.2f \n", 1000 * oBudget->leakage /area);
  ofSummary << oBudget->leakage << "\t";

  //printf("Total OvlndFlow output (m3): %.2f \t", oBudget->ovlndflow);
  printf("Total OvlndFlow output (mm): %.2f \t", 1000 * oBudget->ovlndflow / area);
  ofSummary << oBudget->ovlndflow << "\t";

  //printf("Total GWFlow output (m3): %.2f \n", oBudget->gwtrflow);
  printf("Total GWFlow output (mm): %.2f \n", 1000 * oBudget->gwtrflow / area);
  ofSummary << oBudget->gwtrflow << "\t";

  //printf("Run-off to channel (m3): %.2f \t", oBudget->srftochn);
  printf("Run-off to channel (m3): %.2f \t", 1000 * oBudget->srftochn / area);
  ofSummary << oBudget->srftochn << "\t";

  //printf("GW to channel (m3): %.2f \n", oBudget->gwtochn);
  printf("GW to channel (m3): %.2f \n", 1000 * oBudget->gwtochn / area);
  ofSummary << oBudget->gwtochn << "\t";

  //printf("GW recharge (m3): %.2f \t", oBudget->recharge);
  printf("GW recharge (mm): %.2f \t", 1000 * oBudget->recharge / area);
  ofSummary << oBudget->recharge << "\t";

  // Saturated area (% of the catchment)
  printf("Saturated area fraction: %.2f \n", oBudget->satarea);
  ofSummary << oBudget->satarea << "\t";

  printf("Mass Balance Error (%): %e \n", oBudget->MBErr);
  ofSummary << oBudget->MBErr << "\n";


  return EXIT_SUCCESS;
}
