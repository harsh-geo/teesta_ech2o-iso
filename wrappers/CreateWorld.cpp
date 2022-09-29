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
 * CreateWorld.cpp
 *
 *  Created on: Jul 30, 2010
 *      Author: Marco.Maneta
 */

#include "Sativa.h"

int CreateWorld(char* argv[]){

  oControl = new Control;
  cout << "Control created ok... " << "\n";
  oControl->ReadConfigFile(argv[1]);
  cout << "Config.ini read ok... " << "\n";

  oBasin = new Basin(*oControl);
  cout << "Basin created ok... " << "\n";

  oAtmosphere = new Atmosphere(*oControl);
  cout << "Atmosphere created ok... " << "\n";

  oReport = new Report(*oControl);
  cout << "Report created ok... " << "\n";

  oTracking = new Tracking(*oControl, *oBasin);
  if(oControl->sw_trck)
    cout << "Tracking created ok... " << "\n";

  oBudget = new Budget(oBasin, oControl, oTracking);
  cout << "Budget created ok... " << "\n";

  // == Basin Summary ==========================================================
  // ---
  try{
  ofSummary.open((oControl->path_ResultsFolder + "BasinSummary.txt").c_str());
  if(!ofSummary)
    throw std::ios::failure("Error opening BasinSummary.txt buffer\n");

  }catch(const std::exception &e){
    cout << e.what() << endl;
    throw;
  }
  // Headers for BasinSummary
  ofSummary << "Precip\t";
  ofSummary << "TFall\t";
  ofSummary << "Intrcp\t";
  ofSummary << "Snpack\t";
  ofSummary << "Snmelt\t";
  ofSummary << "Surface\t";
  ofSummary << "Infilt\t";
  ofSummary << "Soil\t";
  ofSummary << "SoilL1\t";
  ofSummary << "SoilL2\t";
  ofSummary << "SoilL3\t";
  ofSummary << "RootW\t";
  ofSummary << "GrndW\t";
  ofSummary << "ET\t";
  ofSummary << "EvapI\t";
  ofSummary << "EvapS\t";
  ofSummary << "EvapT\t";
  ofSummary << "Rchrge\t";
  ofSummary << "Leakage\t";
  ofSummary << "SrftoCh\t";
  ofSummary << "GW1toCh\t";
  ofSummary << "GW2toCh\t";
  ofSummary << "GW3toCh\t";
  ofSummary << "SrfOut\t";
  ofSummary << "GW1Out\t";
  ofSummary << "GW2Out\t";
  ofSummary << "GW3Out\t";
  ofSummary << "SatExt\t";
  ofSummary << "MBErr\n";

  // == Vegetation Summary ==========================================================
  // ---
  if(oControl->Rep_VegSummary){
    try{
      ofVegSummary.open((oControl->path_ResultsFolder + "BasinVegSummary.txt").c_str());
      if(!ofVegSummary)
  throw std::ios::failure("Error opening BasinVegSummary.txt buffer\n");

    }catch(const std::exception &e){
      cout << e.what() << endl;
      throw;
    }
    // Headers for BasinVegSummary
    ofVegSummary << "GPP\t";
    ofVegSummary << "NPP\t";
    ofVegSummary << "RootAlloc\t";
    ofVegSummary << "StemAlloc\t";
    ofVegSummary << "LeafAlloc\t";
    ofVegSummary << "RootMass\t";
    ofVegSummary << "StemMass\t";
    ofVegSummary << "LeafMass\t";
    ofVegSummary << "RootLoss\t";
    ofVegSummary << "LeafLoss";
    if(oControl->toggle_veg_dyn==1)
      ofVegSummary << "\tMBErr";
    ofVegSummary << "\n";
  }

  // == d2H Summary ==========================================================
  // ---
  if(oControl->sw_trck and oControl->sw_2H){
    try{
      ofd2HSummary.open((oControl->path_ResultsFolder + "Basind2HSummary.txt").c_str());
      if(!ofd2HSummary)
	throw std::ios::failure("Error opening Basind2HSummary.txt buffer\n");

    }catch(const std::exception &e){
      cout << e.what() << endl;
      throw;
    }
    // Headers for Basind2HSummary
    ofd2HSummary << "Precip\t";
    ofd2HSummary << "Intrcp\t";
    ofd2HSummary << "Snpack\t";
    ofd2HSummary << "Snmelt\t";
    ofd2HSummary << "Surface\t";
    ofd2HSummary << "Infilt\t";
    ofd2HSummary << "Soil\t";
    ofd2HSummary << "SoilL1\t";
    ofd2HSummary << "SoilL2\t";
    ofd2HSummary << "SoilL3\t";
    ofd2HSummary << "RootW\t";
    ofd2HSummary << "GrndW\t";
    ofd2HSummary << "ET\t";
    ofd2HSummary << "EvapI\t";
    ofd2HSummary << "EvapS\t";
    ofd2HSummary << "EvapT\t";
    ofd2HSummary << "Rchrge\t";
    ofd2HSummary << "Leakage\t";
    ofd2HSummary << "SrftoCh\t";
    ofd2HSummary << "GW1toCh\t";
    ofd2HSummary << "GW2toCh\t";
    ofd2HSummary << "GW3toCh\t";
    ofd2HSummary << "SrfOut\t";
    ofd2HSummary << "GW1Out\t";
    ofd2HSummary << "GW2Out\t";
    ofd2HSummary << "GW3Out\t";
    ofd2HSummary << "MBErr\n";
  }

  // == d18O Summary ==========================================================
  // ---
  if(oControl->sw_trck and oControl->sw_18O){
    try{
      ofd18OSummary.open((oControl->path_ResultsFolder + "Basind18OSummary.txt").c_str());
      if(!ofd18OSummary)
	throw std::ios::failure("Error opening Basind18OSummary.txt buffer\n");

    }catch(const std::exception &e){
      cout << e.what() << endl;
      throw;
    }
    // Headers for Basind18OSummary
    ofd18OSummary << "Precip\t";
    ofd18OSummary << "Intrcp\t";
    ofd18OSummary << "Snpack\t";
    ofd18OSummary << "Snmelt\t";
    ofd18OSummary << "Surface\t";
    ofd18OSummary << "Infilt\t";
    ofd18OSummary << "Soil\t";
    ofd18OSummary << "SoilL1\t";
    ofd18OSummary << "SoilL2\t";
    ofd18OSummary << "SoilL3\t";
    ofd18OSummary << "RootW\t";
    ofd18OSummary << "GrndW\t";
    ofd18OSummary << "ET\t";
    ofd18OSummary << "EvapI\t";
    ofd18OSummary << "EvapS\t";
    ofd18OSummary << "EvapT\t";
    ofd18OSummary << "Rchrge\t";
    ofd18OSummary << "Leakage\t";
    ofd18OSummary << "SrftoCh\t";
    ofd18OSummary << "GW1toCh\t";
    ofd18OSummary << "GW2toCh\t";
    ofd18OSummary << "GW3toCh\t";
    ofd18OSummary << "SrfOut\t";
    ofd18OSummary << "GW1Out\t";
    ofd18OSummary << "GW2Out\t";
    ofd18OSummary << "GW3Out\t";
    ofd18OSummary << "MBErr\n";
  }

  // == cCl Summary ==========================================================
  // ---
  if(oControl->sw_trck and oControl->sw_Cl){
    try{
      ofcClSummary.open((oControl->path_ResultsFolder + "BasincClSummary.txt").c_str());
      if(!ofcClSummary)
	throw std::ios::failure("Error opening BasincClSummary.txt buffer\n");

    }catch(const std::exception &e){
      cout << e.what() << endl;
      throw;
    }
    // Headers for BasincClSummary
    ofcClSummary << "Precip\t";
    ofcClSummary << "Intrcp\t";
    ofcClSummary << "Snpack\t";
    ofcClSummary << "Snmelt\t";
    ofcClSummary << "Surface\t";
    ofcClSummary << "Infilt\t";
    ofcClSummary << "Soil\t";
    ofcClSummary << "SoilL1\t";
    ofcClSummary << "SoilL2\t";
    ofcClSummary << "SoilL3\t";
    ofcClSummary << "RootW\t";
    ofcClSummary << "GrndW\t";
    ofcClSummary << "ET\t";
    ofcClSummary << "EvapI\t";
    ofcClSummary << "EvapS\t";
    ofcClSummary << "EvapT\t";
    ofcClSummary << "Rchrge\t";
    ofcClSummary << "Leakage\t";
    ofcClSummary << "SrftoCh\t";
    ofcClSummary << "GW1toCh\t";
    ofcClSummary << "GW2toCh\t";
    ofcClSummary << "GW3toCh\t";
    ofcClSummary << "SrfOut\t";
    ofcClSummary << "GW1Out\t";
    ofcClSummary << "GW2Out\t";
    ofcClSummary << "GW3Out\t";
    ofcClSummary << "MBErr\n";
  }

  // == Age Summary ==========================================================
  // ---
  if(oControl->sw_trck and oControl->sw_Age){
    try{
      ofAgeSummary.open((oControl->path_ResultsFolder + "BasinAgeSummary.txt").c_str());
      if(!ofAgeSummary)
	throw std::ios::failure("Error opening BasinAgeSummary.txt buffer\n");

    }catch(const std::exception &e){
      cout << e.what() << endl;
      throw;
    }
    // Headers for BasinAgeSummary
    ofAgeSummary << "Precip\t";
    ofAgeSummary << "Intrcp\t";
    ofAgeSummary << "Snpack\t";
    ofAgeSummary << "Snmelt\t";
    ofAgeSummary << "Surface\t";
    ofAgeSummary << "Infilt\t";
    ofAgeSummary << "Soil\t";
    ofAgeSummary << "SoilL1\t";
    ofAgeSummary << "SoilL2\t";
    ofAgeSummary << "SoilL3\t";
    ofAgeSummary << "RootW\t";
    ofAgeSummary << "GrndW\t";
    ofAgeSummary << "ET\t";
    ofAgeSummary << "EvapI\t";
    ofAgeSummary << "EvapS\t";
    ofAgeSummary << "EvapT\t";
    ofAgeSummary << "Rchrge\t";
    ofAgeSummary << "Leakage\t";
    ofAgeSummary << "SrftoCh\t";
    ofAgeSummary << "GW1toCh\t";
    ofAgeSummary << "GW2toCh\t";
    ofAgeSummary << "GW3toCh\t";
    ofAgeSummary << "SrfOut\t";
    ofAgeSummary << "GW1Out\t";
    ofAgeSummary << "GW2Out\t";
    ofAgeSummary << "GW3Out\t";
    ofAgeSummary << "MBErr\n";
  }

  return EXIT_SUCCESS;
}
