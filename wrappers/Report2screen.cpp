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


  // ==== Splash screen --------------------------------------------------------
  // For the splash screen, using mm for flux and stores
  // makes things more obvious than m3 for visual check

  printf("\nPrecipitation (mm):  %.2f \t", 1000 * oBudget->precipitation / area);
  printf("Throughfall (mm): %.2f \n", 1000 * oBudget->throughfall / area);
  printf("Interception (mm): %.2f \t", 1000 * oBudget->canopy /area);
  printf("Snow storage (SWE, mm): %.2f \n", 1000 * oBudget->snowpack / area);
  printf("Surface water (mm): %.2f \t", 1000 * (oBudget->channel+oBudget->ponding) / area);
  printf("Surface infiltration (mm): %.2f \n", 1000 * oBudget->infiltration / area);
  printf("Subsurface water (mm): %.2f \t", 1000 * oBudget->vadose / area);
  //printf("including RootZone water (mm): %.2f \t", 1000 * oBudget->rootzone / area);
  printf("incl. saturated zone (mm): %.2f \n", 1000 * oBudget->grndwater / area);
  printf("Total ET (mm): %.2f \t", 1000 * oBudget->evaporation / area);
  printf("Soil evap (mm): %.2f \n", 1000 * oBudget->evaporationS /area);
  printf("Evap. interception (mm): %.2f \t", 1000 * oBudget->evaporationI / area);
  printf("Transpiration (mm): %.2f \n", 1000 * oBudget->transpiration / area);
  printf("In-domain recharge (mm): %.2f \t", 1000 * oBudget->recharge / area);
  printf("Bottom drainage output (mm): %.2f \n", 1000 * oBudget->leakage /area);
  printf("Runoff to stream (mm): %.2f \t", 1000 * oBudget->srftochn / area);
  printf("GW seepage to stream (mm): %.2f \n",
    1000 * (oBudget->gw1tochn+oBudget->gw2tochn+oBudget->gw3tochn) / area);
  printf("Overland output (mm): %.2f \t", 1000 * oBudget->ovlndflow / area);
  printf("Subsurface (lateral) output (mm): %.2f \n",
    1000 * (oBudget->gw1trflow+oBudget->gw2trflow+oBudget->gw3trflow) / area);
  printf("Surface saturated areal fraction: %.2f \n", oBudget->satarea);
  printf("Water mass Balance Error (%): %e \n", oBudget->MBErr);
  if(oControl->Rep_VegSummary){
    printf("GPP (gC.m-2): %.2f \t", oBudget->gpp/area) ;
    printf("NPP (gC.m-2): %.2f \n", oBudget->npp/area) ;
    printf("Biomass root/stem/leaf (gC.m-2): %.2f / %.2f / %.2f \n",
      oBudget->root_mass/area, oBudget->stem_mass/area, oBudget->leaf_mass/area) ;
  }

  //printf("\nTotal Precipitation (m3):  %.2f \t", oBudget->precipitation);
  //printf("SWE (m3): %.2f \n", oBudget->snowpack);
  //printf("Canopy Storage (m3): %.2f \t", oBudget->canopy);
  //printf("Ponding (m3): %.2f \n", oBudget->ponding);
  //printf("Soil water (m3): %.2f \t", oBudget->vadose);
  //printf("of which Groundwater (m3): %.2f \n", oBudget->grndwater);
  //printf("of which Groundwater (m3): %.2f \n", oBudget->grndwater);
  //printf("Total Evapotranspiration (m3): %.2f \t", oBudget->evaporation);
  //printf("Total Soil Evaporation (m3): %.2f \n", oBudget->evaporationS);
  //printf("Total Canopy Evaporation (m3): %.2f \t", oBudget->evaporationI);
  //printf("Total Transpiration (m3): %.2f \n", oBudget->transpiration);
  //printf("Bedrock Leak (m3): %.2f \n", oBudget->leakage);
  //printf("Total OvlndFlow output (m3): %.2f \t", oBudget->ovlndflow);
  //printf("Total GWFlow output (m3): %.2f \n", oBudget->gwtrflow);
  //printf("Run-off to channel (m3): %.2f \t", oBudget->srftochn);
  //printf("GW to channel (m3): %.2f \n", oBudget->gwtochn);
  //printf("GW recharge (m3): %.2f \t", oBudget->recharge);
  // Saturated area (% of the catchment)

  // ==== BasinSummary.txt --------------------------------------------------------
  // m3 is kept for BasinSummary.txt

  ofSummary << oBudget->precipitation << "\t";
  ofSummary << oBudget->throughfall << "\t";
  ofSummary << oBudget->canopy << "\t";
  ofSummary << oBudget->snowpack << "\t";
  ofSummary << oBudget->snowmelt << "\t";
  ofSummary << (oBudget->channel+oBudget->ponding) << "\t";
  ofSummary << oBudget->infiltration << "\t";
  ofSummary << oBudget->vadose << "\t";
  ofSummary << oBudget->soilL1 << "\t"; // not in splash screen
  ofSummary << oBudget->soilL2 << "\t"; // not in splash screen
  ofSummary << oBudget->soilL3 << "\t"; // not in splash screen
  ofSummary << oBudget->rootzone << "\t";
  ofSummary << oBudget->grndwater << "\t";
  ofSummary << oBudget->evaporation << "\t";
  ofSummary << oBudget->evaporationI << "\t";
  ofSummary << oBudget->evaporationS << "\t";
  ofSummary << oBudget->transpiration << "\t";
  ofSummary << oBudget->recharge << "\t";
  ofSummary << oBudget->leakage << "\t";
  ofSummary << oBudget->srftochn << "\t";
  ofSummary << oBudget->gw1tochn << "\t";
  ofSummary << oBudget->gw2tochn << "\t";
  ofSummary << oBudget->gw3tochn << "\t";
  ofSummary << oBudget->ovlndflow << "\t";
  ofSummary << oBudget->gw1trflow << "\t";
  ofSummary << oBudget->gw2trflow << "\t";
  ofSummary << oBudget->gw3trflow << "\t";
  ofSummary << oBudget->satarea << "\t";
  ofSummary << oBudget->MBErr << "\n";

  // ==== BasinVegSummary.txt --------------------------------------------------------

  if(oControl->Rep_VegSummary){
    // cout << oBudget->gpp/area << endl;
    // cout << oBudget->npp/area << endl;
    // cout << oBudget->root_alloc/area << endl;
    // cout << oBudget->stem_alloc/area << endl;
    // cout << oBudget->leaf_alloc/area << endl;
    // cout << oBudget->root_mass/area << endl;
    // cout << oBudget->stem_mass/area << endl;
    // cout << oBudget->leaf_mass/area << endl;
    // cout << oBudget->root_decay/area << endl;
    // cout << oBudget->leaf_fall/area << endl ;
    // cout << oBudget->MBErr_veg/area << endl ;
    ofVegSummary << oBudget->gpp << "\t";
    ofVegSummary << oBudget->npp << "\t";
    ofVegSummary << oBudget->root_alloc << "\t";
    ofVegSummary << oBudget->stem_alloc << "\t";
    ofVegSummary << oBudget->leaf_alloc << "\t";
    ofVegSummary << oBudget->root_mass << "\t";
    ofVegSummary << oBudget->stem_mass << "\t";
    ofVegSummary << oBudget->leaf_mass << "\t";
    ofVegSummary << oBudget->root_decay << "\t";
    ofVegSummary << oBudget->leaf_fall ;
    if(oControl->toggle_veg_dyn==1)
      ofVegSummary << "\t" << oBudget->MBErr_veg ;
    ofVegSummary << "\n";
  }

  // ==== Basind2HSummary.txt --------------------------------------------------------

  if(oControl->sw_trck and oControl->sw_2H){
    ofd2HSummary << oBudget->d2Hprecip << "\t";
    ofd2HSummary << oBudget->d2Hcanopy << "\t";
    ofd2HSummary << oBudget->d2Hsnowpack << "\t";
    ofd2HSummary << oBudget->d2Hsnowmelt << "\t";
    ofd2HSummary << oBudget->d2Hchannel << "\t";
    ofd2HSummary << oBudget->d2Hinfilt << "\t";
    ofd2HSummary << oBudget->d2Hvadose << "\t";
    ofd2HSummary << oBudget->d2HsoilL1 << "\t";
    ofd2HSummary << oBudget->d2HsoilL2 << "\t";
    ofd2HSummary << oBudget->d2HsoilL3 << "\t";
    ofd2HSummary << oBudget->d2Hrootzone << "\t";
    ofd2HSummary << oBudget->d2Hgrndwater << "\t";
    ofd2HSummary << oBudget->d2HET << "\t";
    ofd2HSummary << oBudget->d2HevapI << "\t";
    ofd2HSummary << oBudget->d2HevapS << "\t";
    ofd2HSummary << oBudget->d2HevapT << "\t";
    ofd2HSummary << oBudget->d2Hrecharge << "\t";
    ofd2HSummary << oBudget->d2Hleakage << "\t";
    ofd2HSummary << oBudget->d2Hsrftochn << "\t";
    ofd2HSummary << oBudget->d2Hgw1tochn << "\t";
    ofd2HSummary << oBudget->d2Hgw2tochn << "\t";
    ofd2HSummary << oBudget->d2Hgw3tochn << "\t";
    ofd2HSummary << oBudget->d2HOvlndOut << "\t";
    ofd2HSummary << oBudget->d2HGW1Out << "\t";
    ofd2HSummary << oBudget->d2HGW2Out << "\t";
    ofd2HSummary << oBudget->d2HGW3Out << "\t";
    ofd2HSummary << oBudget->MBErr_d2H << "\n" ;
  }

  // ==== Basind18OSummary.txt --------------------------------------------------------

  if(oControl->sw_trck and oControl->sw_18O){
    ofd18OSummary << oBudget->d18Oprecip << "\t";
    ofd18OSummary << oBudget->d18Ocanopy << "\t";
    ofd18OSummary << oBudget->d18Osnowpack << "\t";
    ofd18OSummary << oBudget->d18Osnowmelt << "\t";
    ofd18OSummary << oBudget->d18Ochannel << "\t";
    ofd18OSummary << oBudget->d18Oinfilt << "\t";
    ofd18OSummary << oBudget->d18Ovadose << "\t";
    ofd18OSummary << oBudget->d18OsoilL1 << "\t";
    ofd18OSummary << oBudget->d18OsoilL2 << "\t";
    ofd18OSummary << oBudget->d18OsoilL3 << "\t";
    ofd18OSummary << oBudget->d18Orootzone << "\t";
    ofd18OSummary << oBudget->d18Ogrndwater << "\t";
    ofd18OSummary << oBudget->d18OET << "\t";
    ofd18OSummary << oBudget->d18OevapI << "\t";
    ofd18OSummary << oBudget->d18OevapS << "\t";
    ofd18OSummary << oBudget->d18OevapT << "\t";
    ofd18OSummary << oBudget->d18Orecharge << "\t";
    ofd18OSummary << oBudget->d18Oleakage << "\t";
    ofd18OSummary << oBudget->d18Osrftochn << "\t";
    ofd18OSummary << oBudget->d18Ogw1tochn << "\t";
    ofd18OSummary << oBudget->d18Ogw2tochn << "\t";
    ofd18OSummary << oBudget->d18Ogw3tochn << "\t";
    ofd18OSummary << oBudget->d18OOvlndOut << "\t";
    ofd18OSummary << oBudget->d18OGW1Out << "\t";
    ofd18OSummary << oBudget->d18OGW2Out << "\t";
    ofd18OSummary << oBudget->d18OGW3Out << "\t";
    ofd18OSummary << oBudget->MBErr_d18O << "\n" ;

  }

  // ==== BasincClSummary.txt --------------------------------------------------------

  if(oControl->sw_trck and oControl->sw_Cl){
    ofcClSummary << oBudget->cClprecip << "\t";
    ofcClSummary << oBudget->cClcanopy << "\t";
    ofcClSummary << oBudget->cClsnowpack << "\t";
    ofcClSummary << oBudget->cClsnowmelt << "\t";
    ofcClSummary << oBudget->cClchannel << "\t";
    ofcClSummary << oBudget->cClinfilt << "\t";
    ofcClSummary << oBudget->cClvadose << "\t";
    ofcClSummary << oBudget->cClsoilL1 << "\t";
    ofcClSummary << oBudget->cClsoilL2 << "\t";
    ofcClSummary << oBudget->cClsoilL3 << "\t";
    ofcClSummary << oBudget->cClrootzone << "\t";
    ofcClSummary << oBudget->cClgrndwater << "\t";
    ofcClSummary << "nan" << "\t"; // ET (no Cl-)
    ofcClSummary << "nan" << "\t"; // EvapI (no Cl-)
    ofcClSummary << "nan" << "\t"; // EvapS (no Cl-)
    ofcClSummary << "nan" << "\t"; // EvapT (no Cl-)
    ofcClSummary << oBudget->cClrecharge << "\t";
    ofcClSummary << oBudget->cClleakage << "\t";
    ofcClSummary << oBudget->cClsrftochn << "\t";
    ofcClSummary << oBudget->cClgw1tochn << "\t";
    ofcClSummary << oBudget->cClgw2tochn << "\t";
    ofcClSummary << oBudget->cClgw3tochn << "\t";
    ofcClSummary << oBudget->cClOvlndOut << "\t";
    ofcClSummary << oBudget->cClGW1Out << "\t";
    ofcClSummary << oBudget->cClGW2Out << "\t";
    ofcClSummary << oBudget->cClGW3Out << "\t";
    ofcClSummary << oBudget->MBErr_cCl << "\n" ;

  }

  // ==== BasinAgeSummary.txt --------------------------------------------------------

  if(oControl->sw_trck and oControl->sw_Age){
    ofAgeSummary << 0 << "\t"; // precipitation
    ofAgeSummary << oBudget->Agecanopy << "\t";
    ofAgeSummary << oBudget->Agesnowpack << "\t";
    ofAgeSummary << oBudget->Agesnowmelt << "\t";
    ofAgeSummary << oBudget->Agechannel << "\t";
    ofAgeSummary << oBudget->Ageinfilt << "\t";
    ofAgeSummary << oBudget->Agevadose << "\t";
    ofAgeSummary << oBudget->AgesoilL1 << "\t";
    ofAgeSummary << oBudget->AgesoilL2 << "\t";
    ofAgeSummary << oBudget->AgesoilL3 << "\t";
    ofAgeSummary << oBudget->Agerootzone << "\t";
    ofAgeSummary << oBudget->Agegrndwater << "\t";
    ofAgeSummary << oBudget->AgeET << "\t";
    ofAgeSummary << oBudget->AgeevapI << "\t";
    ofAgeSummary << oBudget->AgeevapS << "\t";
    ofAgeSummary << oBudget->AgeevapT << "\t";
    ofAgeSummary << oBudget->Agerecharge << "\t";
    ofAgeSummary << oBudget->Ageleakage << "\t";
    ofAgeSummary << oBudget->Agesrftochn << "\t";
    ofAgeSummary << oBudget->Agegw1tochn << "\t";
    ofAgeSummary << oBudget->Agegw2tochn << "\t";
    ofAgeSummary << oBudget->Agegw3tochn << "\t";
    ofAgeSummary << oBudget->AgeOvlndOut << "\t";
    ofAgeSummary << oBudget->AgeGW1Out << "\t";
    ofAgeSummary << oBudget->AgeGW2Out << "\t";
    ofAgeSummary << oBudget->AgeGW3Out << "\t";
    ofAgeSummary << oBudget->MBErr_Age << "\n" ;
  }

  return EXIT_SUCCESS;
}
