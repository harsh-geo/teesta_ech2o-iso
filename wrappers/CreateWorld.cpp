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
  if(oControl->sw_irrig)
    ofSummary << "Irrig\t";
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
  //ofSummary << "Rchrge\t";
  ofSummary << "Exfilt\t";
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
  ofSummary << "SnowFrac\t";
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
    if(oControl->toggle_veg_dyn==1 or oControl->toggle_veg_dyn==3)
      ofVegSummary << "\tMBErr";
    ofVegSummary << "\n";
  }

  // == Tracking Reports and Summaries =========================================
  // ---
  if(oControl->sw_trck){

    ofTrcSummary.clear() ;
    string nameTrc ;

    for (unsigned int k = 0; k < oTracking->getNumTracers(); k++){

      try{
        if(oTracking->getTracerList()[k] == "2H")
          nameTrc = "d2H" ;
        else if(oTracking->getTracerList()[k] == "18O")
          nameTrc = "d18O" ;
        else if(oTracking->getTracerList()[k] == "Cl")
          nameTrc = "cCl" ;
        else
          nameTrc = oTracking->getTracerList()[k] ;

        ofTrcSummary.push_back(make_shared<ofstream>((oControl->path_ResultsFolder +
          "Basin"+nameTrc+"Summary.txt").c_str()));
        if(!(*ofTrcSummary[k]))
        	throw std::ios::failure("Error opening Basin"+nameTrc+"Summary.txt buffer\n");

      }catch(const std::exception &e){
        cout << e.what() << endl;
        throw;
      }
      // Headers for Basin*Summary
      *ofTrcSummary[k] << "Precip\t";
      *ofTrcSummary[k] << "Intrcp\t";
      if(oControl->sw_irrig)
        *ofTrcSummary[k] << "Irrig\t";
      *ofTrcSummary[k] << "Snpack\t";
      *ofTrcSummary[k] << "Snmelt\t";
      *ofTrcSummary[k] << "Surface\t";
      *ofTrcSummary[k] << "Infilt\t";
      *ofTrcSummary[k] << "Soil\t";
      *ofTrcSummary[k] << "SoilL1\t";
      *ofTrcSummary[k] << "SoilL2\t";
      *ofTrcSummary[k] << "SoilL3\t";
      *ofTrcSummary[k] << "RootW\t";
      *ofTrcSummary[k] << "GrndW\t";
      *ofTrcSummary[k] << "ET\t";
      *ofTrcSummary[k] << "EvapI\t";
      *ofTrcSummary[k] << "EvapS\t";
      *ofTrcSummary[k] << "EvapT\t";
      //*ofTrcSummary[k] << "Rchrge\t";
      *ofTrcSummary[k] << "Exfilt\t";
      *ofTrcSummary[k] << "Leakage\t";
      *ofTrcSummary[k] << "SrftoCh\t";
      *ofTrcSummary[k] << "GW1toCh\t";
      *ofTrcSummary[k] << "GW2toCh\t";
      *ofTrcSummary[k] << "GW3toCh\t";
/*      *ofTrcSummary[k] << "RetSrf\t";
      *ofTrcSummary[k] << "RetL1\t";
      *ofTrcSummary[k] << "RetL2\t";*/
      *ofTrcSummary[k] << "SrfOut\t";
      *ofTrcSummary[k] << "GW1Out\t";
      *ofTrcSummary[k] << "GW2Out\t";
      *ofTrcSummary[k] << "GW3Out\t";
      *ofTrcSummary[k] << "MBErr\n";
    }
  }

  // ----------------------------------------------------

  return EXIT_SUCCESS;
}
