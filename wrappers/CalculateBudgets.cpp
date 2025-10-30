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
 * CalculateBudgets.cpp
 *
 *  Created on: Aug 2, 2010
 *      Author: Marco.Maneta
 */

#include "Sativa.h"

int CalculateBudgets(){

  oBudget->TotalPrecipitation(oAtmosphere->getPrecipitation(), oAtmosphere);
  oBudget->TotalThroughfall(oBasin->getFluxThroughfall(), oBasin);
  if(oControl->sw_irrig)
    oBudget->TotalIrrigation(oAtmosphere->getIrrigation(), oAtmosphere);
  oBudget->TotalSnowmelt(oBasin->getFluxSnowmelt(), oBasin);
  oBudget->TotalInfiltration(oBasin->getFluxInfilt(), oBasin);
  oBudget->TotalEvaporation(oBasin->getEvaporation(), oBasin);
  oBudget->TotalEvaporationS(oBasin->getEvaporationS_all(), oBasin);
  oBudget->TotalEvaporationI(oBasin->getEvaporationI_all(), oBasin);
  oBudget->TotalTranspiration(oBasin->getTranspiration_all(), oBasin);
  oBudget->TotalRecharge(oBasin->getFluxRecharge(), oBasin);
  oBudget->TotalExfiltration(oBasin->getFluxExfilt(), oBasin);
  oBudget->TotalBedrockLeakage(oBasin->getFluxLeakage(), oBasin);
  oBudget->TotalSrftoChn(oBasin->getFluxSrftoChn(), oBasin);
  oBudget->TotalGW1toChn(oBasin->getFluxGW1toChn(), oBasin);
  oBudget->TotalGW2toChn(oBasin->getFluxGW2toChn(), oBasin);
  oBudget->TotalGW3toChn(oBasin->getFluxGW3toChn(), oBasin);
  oBudget->TotalOvlndFlow(oBasin->getOvlndOutput(), oBasin);
  oBudget->TotalGrndFlow1(oBasin->getGw1trOutput(), oBasin);
  oBudget->TotalGrndFlow2(oBasin->getGw2trOutput(), oBasin);
  oBudget->TotalGrndFlow3(oBasin->getGw3trOutput(), oBasin);
  oBudget->TotalStorage(oBasin->getCanopyStorage(),
			oBasin->getSnowWaterEquiv(),
			oBasin->getPondingWater(), // ponding always=0, might change in later versions
			oBasin->getChannelWater(),
			//oBasin->getSoilWaterDepth(),
			oBasin->getSoilWaterDepthL1(),
			oBasin->getSoilWaterDepthL2(),
			oBasin->getSoilWaterDepthL3(),
			//oBasin->getGravityWater(),
			oBasin->getGrndWater(),
			oBasin->getProotzoneL1(),
			oBasin->getProotzoneL2(),
			oBasin->getProotzoneL3(),
			oBasin);
  oBudget->TotalSaturationArea(oBasin->getSatArea(), oBasin);
  oBudget->TotalSnowArea(oBasin->getSnowArea(), oBasin);

  // ################################################################################################
  // Vegetation summary ---------------------------------------------------------------------------------------
  if(oControl->Rep_VegSummary){
      oBudget->TotalGPP(oBasin->getGPP_all(), oBasin);
      oBudget->TotalNPP(oBasin->getNPP_all(), oBasin);
      oBudget->TotalRootAlloc(oBasin->getRootAlloc_all(), oBasin);
      oBudget->TotalStemAlloc(oBasin->getStemAlloc_all(), oBasin);
      oBudget->TotalLeafAlloc(oBasin->getLeafAlloc_all(), oBasin);
      oBudget->TotalRootMass(oBasin->getRootMass_all(), oBasin);
      oBudget->TotalStemMass(oBasin->getStemMass_all(), oBasin);
      oBudget->TotalLeafMass(oBasin->getLeafMass_all(), oBasin);
      oBudget->TotalRootDecay(oBasin->getRootDecay_all(), oBasin);
      oBudget->TotalLeafFall(oBasin->getLeafFall_all(), oBasin);
  }

  // ################################################################################################
  // Tracking ---------------------------------------------------------------------------------------
  if(oControl->sw_trck){

      for (unsigned int k = 0; k < oTracking->getNumTracers(); k++){

        if(oTracking->getTracerList()[k] == "2H"){
          oBudget->TotalPrecipitation_tracers(k, oAtmosphere->getPrecipitation(),
                    oAtmosphere->getd2Hprecip(), oAtmosphere);
        if(oControl->sw_irrig)
             oBudget->TotalIrrigation_tracers(k, oAtmosphere->getIrrigation(), 
                oAtmosphere->getd2Hirrig(), oAtmosphere);
        } else if(oTracking->getTracerList()[k] == "18O"){
          oBudget->TotalPrecipitation_tracers(k, oAtmosphere->getPrecipitation(),
                    oAtmosphere->getd18Oprecip(), oAtmosphere);
          if(oControl->sw_irrig)
             oBudget->TotalIrrigation_tracers(k, oAtmosphere->getIrrigation(), 
                oAtmosphere->getd18Oirrig(), oAtmosphere);
        } else if(oTracking->getTracerList()[k] == "Cl"){
          oBudget->TotalPrecipitation_tracers(k, oAtmosphere->getPrecipitation(),
                    oAtmosphere->getcClprecip(), oAtmosphere);
          if(oControl->sw_irrig)
             oBudget->TotalIrrigation_tracers(k, oAtmosphere->getIrrigation(), 
                oAtmosphere->getcClirrig(), oAtmosphere);
        }

      oBudget->TotalEvaporationS_tracers(k, oBasin->getEvaporationS_all(), oTracking->getevapSTracers_sum(k),
				    oBasin);
      oBudget->TotalEvaporationI_tracers(k, oBasin->getEvaporationI_all(), oTracking->getevapITracers_sum(k),
				    oBasin);
      oBudget->TotalTranspiration_tracers(k, oBasin->getTranspiration_all(), oTracking->getevapTTracers_sum(k),
				     oBasin);
      oBudget->TotalBedrockLeakage_tracers(k, oBasin->getFluxLeakage(), oTracking->getleakageTracers(k), oBasin);
      oBudget->TotalOvlndFlow_tracers(k, oBasin->getOvlndOutput(), oTracking->getOvlndOutputTracers(k));
      oBudget->TotalGrndFlow_tracers(k, oBasin->getGw1trOutput(), oTracking->getGw1trOutputTracers(k),
        oBasin->getGw2trOutput(), oTracking->getGw2trOutputTracers(k),
        oBasin->getGw3trOutput(), oTracking->getGw3trOutputTracers(k));
      oBudget->TotalStorage_tracers(k, oBasin->getCanopyStorage(), oTracking->getcanopyTracers_sum(k),
			       oBasin->getSnowWaterEquiv(),  oTracking->getsnowpackTracers(k),
			       oBasin->getPondingWater(), oTracking->getpondingTracers(k),
				oBasin->getChannelWater(), oTracking->getchannelTracers(k),
			       oBasin->getSoilWaterDepthL1(), oTracking->getsoilTracersL1(k),
				oBasin->getProotzoneL1(),
				oBasin->getSoilWaterDepthL2(), oTracking->getsoilTracersL2(k),
				oBasin->getProotzoneL2(),
				oBasin->getSoilWaterDepthL3(), oTracking->getsoilTracersL3(k),
				oBasin->getProotzoneL3(),
				oBasin->getGrndWater(), oTracking->getGWallTracers(k),
			       oBasin);//, oControl);


      //  for BasinSummary.txt
      if(oTracking->getTracerList()[k] == "2H"){
        oBudget->InstPrecipitation_tracers(k, oAtmosphere->getPrecipitation(),
                  oAtmosphere->getd2Hprecip(), oBasin);
        if(oControl->sw_irrig)
         oBudget->InstIrrigation_tracers(k, oAtmosphere->getIrrigation(), 
                oAtmosphere->getd2Hirrig(), oBasin);
      } else if(oTracking->getTracerList()[k] == "18O"){
        oBudget->InstPrecipitation_tracers(k, oAtmosphere->getPrecipitation(),
                  oAtmosphere->getd18Oprecip(), oBasin);
        if(oControl->sw_irrig)
         oBudget->InstIrrigation_tracers(k, oAtmosphere->getIrrigation(), 
                oAtmosphere->getd18Oirrig(), oBasin);
      } else if(oTracking->getTracerList()[k] == "Cl"){
        oBudget->InstPrecipitation_tracers(k, oAtmosphere->getPrecipitation(),
                  oAtmosphere->getcClprecip(), oBasin);
        if(oControl->sw_irrig)
         oBudget->InstIrrigation_tracers(k, oAtmosphere->getIrrigation(), 
                oAtmosphere->getcClirrig(), oBasin);
      }

      oBudget->InstSnowmelt_tracers(k, oBasin->getFluxSnowmelt(), oTracking->getsnowmeltTracers(k),
               oBasin);
      oBudget->InstInfiltration_tracers(k, oBasin->getFluxInfilt(), oTracking->getinfiltTracers(k),
               oBasin);
      oBudget->InstExfiltration_tracers(k, oBasin->getFluxExfilt(), oTracking->getexfiltTracers(k),
               oBasin);
      oBudget->InstBedrockLeakage_tracers(k, oBasin->getFluxLeakage(), oTracking->getleakageTracers(k),
               oBasin);
      oBudget->InstEvaporation_tracers(k, oBasin->getEvaporationS_all(), oTracking->getevapSTracers_sum(k),
				   oBasin->getEvaporationI_all(), oTracking->getevapITracers_sum(k),
				   oBasin->getTranspiration_all(), oTracking->getevapTTracers_sum(k),
				   oBasin);
      oBudget->InstEvaporationS_tracers(k, oBasin->getEvaporationS_all(), oTracking->getevapSTracers_sum(k),
				     oBasin);
      oBudget->InstEvaporationI_tracers(k, oBasin->getEvaporationI_all(), oTracking->getevapITracers_sum(k),
				     oBasin);
      oBudget->InstTranspiration_tracers(k, oBasin->getTranspiration_all(), oTracking->getevapTTracers_sum(k),
				      oBasin);
      oBudget->InstBedrockLeakage_tracers(k, oBasin->getFluxLeakage(), oTracking->getleakageTracers(k),
				       oBasin);

      oBudget->InstOvlndFlow_tracers(k, oBasin->getOvlndOutput(), oTracking->getOvlndOutputTracers(k));
      oBudget->InstGrndFlow1_tracers(k, oBasin->getGw1trOutput(), oTracking->getGw1trOutputTracers(k));
      oBudget->InstGrndFlow2_tracers(k, oBasin->getGw2trOutput(), oTracking->getGw2trOutputTracers(k));
      oBudget->InstGrndFlow3_tracers(k, oBasin->getGw3trOutput(), oTracking->getGw3trOutputTracers(k));

      oBudget->InstOut_tracers(k, oBasin->getEvaporationS_all(), oTracking->getevapSTracers_sum(k),
			   oBasin->getEvaporationI_all(), oTracking->getevapITracers_sum(k),
			   oBasin->getTranspiration_all(), oTracking->getevapTTracers_sum(k),
			   oBasin->getFluxLeakage(), oTracking->getleakageTracers(k),
			   oBasin->getOvlndOutput(), oTracking->getOvlndOutputTracers(k),
			   oBasin->getGw1trOutput(), oTracking->getGw1trOutputTracers(k),
         oBasin->getGw2trOutput(), oTracking->getGw2trOutputTracers(k),
         oBasin->getGw3trOutput(), oTracking->getGw3trOutputTracers(k),
	   oBasin);

      oBudget->InstSrftoChn_tracers(k, oBasin->getFluxSrftoChn(), oTracking->getSrftoChnTracers(k), oBasin);
      oBudget->InstGW1toChn_tracers(k, oBasin->getFluxGW1toChn(), oTracking->getGW1toChnTracers(k), oBasin);
      oBudget->InstGW2toChn_tracers(k, oBasin->getFluxGW2toChn(), oTracking->getGW2toChnTracers(k), oBasin);
      oBudget->InstGW3toChn_tracers(k, oBasin->getFluxGW3toChn(), oTracking->getGW3toChnTracers(k), oBasin);
      oBudget->InstRecharge_tracers(k, oBasin->getFluxRecharge(), oTracking->getrechargeTracers(k), oBasin);

    }

  } // ---------------------------------------------------------------------------------------------
  // Mass balance check
  oBudget->MassBalanceError(oControl, oTracking);

  return EXIT_SUCCESS;
}
