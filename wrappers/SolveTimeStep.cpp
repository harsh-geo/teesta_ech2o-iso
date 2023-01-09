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
 * SolveTimeStep.cpp
 *
 *  Created on: Aug 2, 2010
 *      Author: Marco.Maneta, Sylvain Kuppel
 */
#include <iostream>
#include "Sativa.h"
//#include <chrono>

//time_t step0, step1, step2, step3, step4 ;

int SolveTimeStep(){

  //stringstream stream, stream2, stream3, stream4;
  //auto t0 = chrono::system_clock::now();
  
  //oBasin->UpdateSnowPack(*oAtmosphere, *oControl);

  oBasin->SolveCanopyFluxes(*oAtmosphere, *oControl, *oTracking);
  // Intermediate calculation of WTD (for test)

  if(oControl->Rep_WaterTableDepth || oControl->RepTs_WaterTableDepth)
    oBasin->CalculateWaterTableDepth(*oControl);

  /* DEBUG
  chrono::duration<double> elapsed_time = chrono::system_clock::now() - t0;
  double execution_time = elapsed_time.count();
  stream << fixed << setprecision(3) << execution_time;
  cout << endl << "SolveCanopyFluxes: " << stream.str() << "sec" << endl;
  t0 = chrono::system_clock::now();
  */
  oBasin->SolveSurfaceFluxes(*oAtmosphere, *oControl, *oTracking);

  /* DEBUG
  elapsed_time = chrono::system_clock::now() - t0;
  execution_time = elapsed_time.count();
  stream2 << fixed << setprecision(3) << execution_time;
  cout << "SolveSurfaceFluxes: " << stream2.str() << "sec" << endl;
  t0 = chrono::system_clock::now();
  */

  // if(oControl->sw_veg_dyn)
  // commented out the "if", otherwise GPP and NPP are not calculated in "static"
  // (toggle_veg_dyn=0) and "LAI-forced" (toggle_veg_dyn=2) modes??
  oBasin->CalculateGrowForest(*oAtmosphere, *oControl);

  /* DEBUG
  elapsed_time = chrono::system_clock::now() - t0;
  execution_time = elapsed_time.count();
  stream3 << fixed << setprecision(3) << execution_time;
  cout << "Plant dynamics: " << stream3.str() << "sec" << endl;
  t0 = chrono::system_clock::now();
  */
  //oBasin->DailySurfaceRouting(*oAtmosphere, *oControl);
  //if(oControl->toggle_soil_water_profile < 2)
  oBasin->LateralRouting(*oAtmosphere, *oControl, *oTracking);

  /* DEBUG
  elapsed_time = chrono::system_clock::now() - t0;
  execution_time = elapsed_time.count();
  stream4 << fixed << setprecision(3) << execution_time;
  cout << "Lateral Routing: " << stream4.str() << "sec" << endl;
  t0 = chrono::system_clock::now();
  */

  // Groundwater volume and table depth (if necessary)
  oBasin->CalculateGrndWaterVol();
  if(oControl->Rep_WaterTableDepth || oControl->RepTs_WaterTableDepth)
    oBasin->CalculateWaterTableDepth(*oControl);



  // Saturated area
  oBasin->CalculateSatArea(*oControl);

 // Tracking
  if(oControl->sw_trck){
    // If Two-pore...
    if(oControl->sw_TPD){
      // Calculate the soil-averaged tracer values
      oTracking->CalcTPDtoLayers(*oBasin, *oControl);
      // Calculate the relative fraction of tightly-bound domain
      oBasin->CalcFracMobileWater();
    }

    vector<string> TracerNames = oTracking->getTracerList() ;

    for (unsigned int k = 0; k < oTracking->getNumTracers(); k++){


      if(TracerNames[k]=="2H"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_d2H_soilUp || oControl->RepTs_d2H_soilUp)
	         oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_d2H_soilAv || oControl->RepTs_d2H_soilAv)
	       oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="18O"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_d18O_soilUp || oControl->RepTs_d18O_soilUp)
	         oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_d18O_soilAv || oControl->RepTs_d18O_soilAv)
	       oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="Cl"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_cCl_soilUp || oControl->RepTs_cCl_soilUp)
	         oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_cCl_soilAv || oControl->RepTs_cCl_soilAv)
	       oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="Age"){
        // Increment age by one time step duration
        oTracking->IncrementAge(*oBasin, *oControl, k);
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_Age_soilUp || oControl->RepTs_Age_soilUp)
	         oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_Age_soilAv || oControl->RepTs_Age_soilAv)
	       oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="fMelt"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_fMelt_soilUp || oControl->RepTs_fMelt_soilUp)
           oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_fMelt_soilAv || oControl->RepTs_fMelt_soilAv)
         oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="fGWlat"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_fGWlat_soilUp || oControl->RepTs_fGWlat_soilUp)
      	  oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_fGWlat_soilAv || oControl->RepTs_fGWlat_soilAv)
      	  oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="fGWlat1"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_fGWlat1_soilUp || oControl->RepTs_fGWlat1_soilUp)
	         oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_fGWlat1_soilAv || oControl->RepTs_fGWlat1_soilAv)
	       oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="fGWlat2"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_fGWlat2_soilUp || oControl->RepTs_fGWlat2_soilUp)
	         oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_fGWlat2_soilAv || oControl->RepTs_fGWlat2_soilAv)
	       oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="fGWlat3"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
        if(oControl->Rep_fGWlat3_soilUp || oControl->RepTs_fGWlat3_soilUp)
	         oTracking->CalcTrcksoil_12(*oBasin, k);
        if(oControl->Rep_fGWlat3_soilAv || oControl->RepTs_fGWlat3_soilAv)
	       oTracking->CalcTrcksoil_Av(*oBasin, k);
      }

      if(TracerNames[k]=="fGWseep"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
      }

      if(TracerNames[k]=="fGWseep1"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
      }

      if(TracerNames[k]=="fGWseep2"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
      }

      if(TracerNames[k]=="fGWseep3"){
        // In any case, get the groundwater signature
        oTracking->CalcTrcksoil_GW(*oBasin, k);
      }
    }
  }

  return EXIT_SUCCESS;
}
