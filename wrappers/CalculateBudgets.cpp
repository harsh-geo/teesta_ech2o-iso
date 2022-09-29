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
  oBudget->TotalSnowmelt(oBasin->getFluxSnowmelt(), oBasin);
  oBudget->TotalInfiltration(oBasin->getFluxInfilt(), oBasin);
  oBudget->TotalEvaporation(oBasin->getEvaporation(), oBasin);
  oBudget->TotalEvaporationS(oBasin->getEvaporationS_all(), oBasin);
  oBudget->TotalEvaporationI(oBasin->getEvaporationI_all(), oBasin);
  oBudget->TotalTranspiration(oBasin->getTranspiration_all(), oBasin);
  oBudget->TotalRecharge(oBasin->getFluxRecharge(), oBasin);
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
    // === Deuterium ================================================================================
    if (oControl->sw_2H){
      oBudget->TotalPrecipitation_d2H(oAtmosphere->getPrecipitation(), oAtmosphere->getd2Hprecip(),
				     oAtmosphere);
      oBudget->TotalEvaporationS_d2H(oBasin->getEvaporationS_all(), oTracking->getd2HevapS_sum(),
				    oBasin);
      oBudget->TotalEvaporationI_d2H(oBasin->getEvaporationI_all(), oTracking->getd2HevapI_sum(),
				    oBasin);
      oBudget->TotalTranspiration_d2H(oBasin->getTranspiration_all(), oTracking->getd2HevapT_sum(),
				     oBasin);
      oBudget->TotalBedrockLeakage_d2H(oBasin->getFluxLeakage(), oTracking->getd2Hleakage(), oBasin);
      oBudget->TotalOvlndFlow_d2H(oBasin->getOvlndOutput(), oTracking->getd2HOvlndOutput());
      oBudget->TotalGrndFlow_d2H(oBasin->getGw1trOutput(), oTracking->getd2HGw1trOutput(),
        oBasin->getGw2trOutput(), oTracking->getd2HGw2trOutput(),
        oBasin->getGw3trOutput(), oTracking->getd2HGw3trOutput());
      oBudget->TotalStorage_d2H(oBasin->getCanopyStorage(), oTracking->getd2Hcanopy_sum(),
			       oBasin->getSnowWaterEquiv(),  oTracking->getd2Hsnowpack(),
			       oBasin->getPondingWater(), oTracking->getd2Hponding(),
				oBasin->getChannelWater(), oTracking->getd2Hchannel(),
			       oBasin->getSoilWaterDepthL1(), oTracking->getd2Hsoil1(),
				oBasin->getProotzoneL1(),
				oBasin->getSoilWaterDepthL2(), oTracking->getd2Hsoil2(),
				oBasin->getProotzoneL2(),
				oBasin->getSoilWaterDepthL3(), oTracking->getd2Hsoil3(),
				oBasin->getProotzoneL3(),
				oBasin->getGrndWater(), oTracking->getd2HGWall(),
			       oBasin);//, oControl);


      // d2H for Basind2HSummary.txt
      oBudget->InstPrecipitation_d2H(oAtmosphere->getPrecipitation(), oAtmosphere->getd2Hprecip(),
               oBasin);
      oBudget->InstSnowmelt_d2H(oBasin->getFluxSnowmelt(), oTracking->getd2Hsnowmelt(),
               oBasin);
      oBudget->InstInfiltration_d2H(oBasin->getFluxInfilt(), oTracking->getd2Hinfilt(),
               oBasin);
      oBudget->InstBedrockLeakage_d2H(oBasin->getFluxLeakage(), oTracking->getd2Hleakage(),
               oBasin);
      oBudget->InstEvaporation_d2H(oBasin->getEvaporationS_all(), oTracking->getd2HevapS_sum(),
				   oBasin->getEvaporationI_all(), oTracking->getd2HevapI_sum(),
				   oBasin->getTranspiration_all(), oTracking->getd2HevapT_sum(),
				   oBasin);
      oBudget->InstEvaporationS_d2H(oBasin->getEvaporationS_all(), oTracking->getd2HevapS_sum(),
				     oBasin);
      oBudget->InstEvaporationI_d2H(oBasin->getEvaporationI_all(), oTracking->getd2HevapI_sum(),
				     oBasin);
      oBudget->InstTranspiration_d2H(oBasin->getTranspiration_all(), oTracking->getd2HevapT_sum(),
				      oBasin);
      oBudget->InstBedrockLeakage_d2H(oBasin->getFluxLeakage(), oTracking->getd2Hleakage(),
				       oBasin);

      oBudget->InstOvlndFlow_d2H(oBasin->getOvlndOutput(), oTracking->getd2HOvlndOutput());
      oBudget->InstGrndFlow1_d2H(oBasin->getGw1trOutput(), oTracking->getd2HGw1trOutput());
      oBudget->InstGrndFlow2_d2H(oBasin->getGw2trOutput(), oTracking->getd2HGw2trOutput());
      oBudget->InstGrndFlow3_d2H(oBasin->getGw3trOutput(), oTracking->getd2HGw3trOutput());

      oBudget->InstOut_d2H(oBasin->getEvaporationS_all(), oTracking->getd2HevapS_sum(),
			   oBasin->getEvaporationI_all(), oTracking->getd2HevapI_sum(),
			   oBasin->getTranspiration_all(), oTracking->getd2HevapT_sum(),
			   oBasin->getFluxLeakage(), oTracking->getd2Hleakage(),
			   oBasin->getOvlndOutput(), oTracking->getd2HOvlndOutput(),
			   oBasin->getGw1trOutput(), oTracking->getd2HGw1trOutput(),
         oBasin->getGw2trOutput(), oTracking->getd2HGw2trOutput(),
         oBasin->getGw3trOutput(), oTracking->getd2HGw3trOutput(),
			   oBasin);

      oBudget->InstSrftoChn_d2H(oBasin->getFluxSrftoChn(), oTracking->getd2HSrftoChn(), oBasin);
      oBudget->InstGW1toChn_d2H(oBasin->getFluxGW1toChn(), oTracking->getd2HGW1toChn(), oBasin);
      oBudget->InstGW2toChn_d2H(oBasin->getFluxGW2toChn(), oTracking->getd2HGW2toChn(), oBasin);
      oBudget->InstGW3toChn_d2H(oBasin->getFluxGW3toChn(), oTracking->getd2HGW3toChn(), oBasin);
      oBudget->InstRecharge_d2H(oBasin->getFluxRecharge(), oTracking->getd2Hrecharge(), oBasin);

    }

    // === Oxygen 18 ====================================================================================
    if (oControl->sw_18O){
      oBudget->TotalPrecipitation_d18O(oAtmosphere->getPrecipitation(), oAtmosphere->getd18Oprecip(),
				       oAtmosphere);
      oBudget->TotalEvaporationS_d18O(oBasin->getEvaporationS_all(), oTracking->getd18OevapS_sum(),
					oBasin);
      oBudget->TotalEvaporationI_d18O(oBasin->getEvaporationI_all(), oTracking->getd18OevapI_sum(),
				      oBasin);
      oBudget->TotalTranspiration_d18O(oBasin->getTranspiration_all(), oTracking->getd18OevapT_sum(),
				       oBasin);
      oBudget->TotalBedrockLeakage_d18O(oBasin->getFluxLeakage(), oTracking->getd18Oleakage(),
					oBasin);
      oBudget->TotalOvlndFlow_d18O(oBasin->getOvlndOutput(), oTracking->getd18OOvlndOutput());
      oBudget->TotalGrndFlow_d18O(oBasin->getGw1trOutput(), oTracking->getd18OGw1trOutput(),
        oBasin->getGw2trOutput(), oTracking->getd18OGw2trOutput(),
        oBasin->getGw3trOutput(), oTracking->getd18OGw3trOutput());
      oBudget->TotalStorage_d18O(oBasin->getCanopyStorage(), oTracking->getd18Ocanopy_sum(),
				 oBasin->getSnowWaterEquiv(),  oTracking->getd18Osnowpack(),
				 oBasin->getPondingWater(), oTracking->getd18Oponding(),
				 oBasin->getChannelWater(), oTracking->getd18Ochannel(),
				 oBasin->getSoilWaterDepthL1(), oTracking->getd18Osoil1(),
				 oBasin->getProotzoneL1(),
				 oBasin->getSoilWaterDepthL2(), oTracking->getd18Osoil2(),
				 oBasin->getProotzoneL2(),
				 oBasin->getSoilWaterDepthL3(), oTracking->getd18Osoil3(),
				 oBasin->getProotzoneL3(),
				 oBasin->getGrndWater(), oTracking->getd18OGWall(),
				 oBasin);//, oControl);

      // d18O for Basind18OSummary.txt
      oBudget->InstPrecipitation_d18O(oAtmosphere->getPrecipitation(), oAtmosphere->getd18Oprecip(),
               oBasin);
      oBudget->InstSnowmelt_d18O(oBasin->getFluxSnowmelt(), oTracking->getd18Osnowmelt(),
               oBasin);
      oBudget->InstInfiltration_d18O(oBasin->getFluxInfilt(), oTracking->getd18Oinfilt(),
               oBasin);
      oBudget->InstEvaporation_d18O(oBasin->getEvaporationS_all(), oTracking->getd18OevapS_sum(),
				   oBasin->getEvaporationI_all(), oTracking->getd18OevapI_sum(),
				   oBasin->getTranspiration_all(), oTracking->getd18OevapT_sum(),
				   oBasin);
      oBudget->InstEvaporationS_d18O(oBasin->getEvaporationS_all(), oTracking->getd18OevapS_sum(),
				     oBasin);
      oBudget->InstEvaporationI_d18O(oBasin->getEvaporationI_all(), oTracking->getd18OevapI_sum(),
				     oBasin);
      oBudget->InstTranspiration_d18O(oBasin->getTranspiration_all(), oTracking->getd18OevapT_sum(),
				      oBasin);
      oBudget->InstBedrockLeakage_d18O(oBasin->getFluxLeakage(), oTracking->getd18Oleakage(),
				       oBasin);

      oBudget->InstOvlndFlow_d18O(oBasin->getOvlndOutput(), oTracking->getd18OOvlndOutput());
      oBudget->InstGrndFlow1_d18O(oBasin->getGw1trOutput(), oTracking->getd18OGw1trOutput());
      oBudget->InstGrndFlow2_d18O(oBasin->getGw2trOutput(), oTracking->getd18OGw2trOutput());
      oBudget->InstGrndFlow3_d18O(oBasin->getGw3trOutput(), oTracking->getd18OGw3trOutput());

      oBudget->InstOut_d18O(oBasin->getEvaporationS_all(), oTracking->getd18OevapS_sum(),
			   oBasin->getEvaporationI_all(), oTracking->getd18OevapI_sum(),
			   oBasin->getTranspiration_all(), oTracking->getd18OevapT_sum(),
			   oBasin->getFluxLeakage(), oTracking->getd18Oleakage(),
			   oBasin->getOvlndOutput(), oTracking->getd18OOvlndOutput(),
			   oBasin->getGw1trOutput(), oTracking->getd18OGw1trOutput(),
         oBasin->getGw2trOutput(), oTracking->getd18OGw2trOutput(),
         oBasin->getGw3trOutput(), oTracking->getd18OGw3trOutput(),
			   oBasin);

      oBudget->InstSrftoChn_d18O(oBasin->getFluxSrftoChn(), oTracking->getd18OSrftoChn(), oBasin);
      oBudget->InstGW1toChn_d18O(oBasin->getFluxGW1toChn(), oTracking->getd18OGW1toChn(), oBasin);
      oBudget->InstGW2toChn_d18O(oBasin->getFluxGW2toChn(), oTracking->getd18OGW2toChn(), oBasin);
      oBudget->InstGW3toChn_d18O(oBasin->getFluxGW3toChn(), oTracking->getd18OGW3toChn(), oBasin);
      oBudget->InstRecharge_d18O(oBasin->getFluxRecharge(), oTracking->getd18Orecharge(), oBasin);

    }

    // === Chloride ====================================================================================
    if (oControl->sw_Cl){
      oBudget->TotalPrecipitation_cCl(oAtmosphere->getPrecipitation(), oAtmosphere->getcClprecip(),
				       oAtmosphere);
      oBudget->TotalBedrockLeakage_cCl(oBasin->getFluxLeakage(), oTracking->getcClleakage(),
					oBasin);
      oBudget->TotalOvlndFlow_cCl(oBasin->getOvlndOutput(), oTracking->getcClOvlndOutput());
      oBudget->TotalGrndFlow_cCl(oBasin->getGw1trOutput(), oTracking->getcClGw1trOutput(),
        oBasin->getGw2trOutput(), oTracking->getcClGw2trOutput(),
        oBasin->getGw3trOutput(), oTracking->getcClGw3trOutput());
      oBudget->TotalStorage_cCl(oBasin->getCanopyStorage(), oTracking->getcClcanopy_sum(),
				 oBasin->getSnowWaterEquiv(),  oTracking->getcClsnowpack(),
				 oBasin->getPondingWater(), oTracking->getcClponding(),
         oBasin->getChannelWater(), oTracking->getcClchannel(),
				 oBasin->getSoilWaterDepthL1(), oTracking->getcClsoil1(),
				 oBasin->getProotzoneL1(),
				 oBasin->getSoilWaterDepthL2(), oTracking->getcClsoil2(),
				 oBasin->getProotzoneL2(),
				 oBasin->getSoilWaterDepthL3(), oTracking->getcClsoil3(),
				 oBasin->getProotzoneL3(),
				 oBasin->getGrndWater(), oTracking->getcClGWall(),
				 oBasin);//, oControl);

      // cCl for BasincClSummary.txt
      oBudget->InstPrecipitation_cCl(oAtmosphere->getPrecipitation(), oAtmosphere->getcClprecip(),
               oBasin);
      oBudget->InstSnowmelt_cCl(oBasin->getFluxSnowmelt(), oTracking->getcClsnowmelt(),
               oBasin);
      oBudget->InstInfiltration_cCl(oBasin->getFluxInfilt(), oTracking->getcClinfilt(),
               oBasin);
      oBudget->InstBedrockLeakage_cCl(oBasin->getFluxLeakage(), oTracking->getcClleakage(),
				       oBasin);

      oBudget->InstOvlndFlow_cCl(oBasin->getOvlndOutput(), oTracking->getcClOvlndOutput());
      oBudget->InstGrndFlow1_cCl(oBasin->getGw1trOutput(), oTracking->getcClGw1trOutput());
      oBudget->InstGrndFlow2_cCl(oBasin->getGw2trOutput(), oTracking->getcClGw2trOutput());
      oBudget->InstGrndFlow3_cCl(oBasin->getGw3trOutput(), oTracking->getcClGw3trOutput());

      oBudget->InstOut_cCl(oBasin->getFluxLeakage(), oTracking->getcClleakage(),
			   oBasin->getOvlndOutput(), oTracking->getcClOvlndOutput(),
			   oBasin->getGw1trOutput(), oTracking->getcClGw1trOutput(),
         oBasin->getGw2trOutput(), oTracking->getcClGw2trOutput(),
         oBasin->getGw3trOutput(), oTracking->getcClGw3trOutput(),
			   oBasin);

      oBudget->InstSrftoChn_cCl(oBasin->getFluxSrftoChn(), oTracking->getcClSrftoChn(), oBasin);
      oBudget->InstGW1toChn_cCl(oBasin->getFluxGW1toChn(), oTracking->getcClGW1toChn(), oBasin);
      oBudget->InstGW2toChn_cCl(oBasin->getFluxGW2toChn(), oTracking->getcClGW2toChn(), oBasin);
      oBudget->InstGW3toChn_cCl(oBasin->getFluxGW3toChn(), oTracking->getcClGW3toChn(), oBasin);
      oBudget->InstRecharge_cCl(oBasin->getFluxRecharge(), oTracking->getcClrecharge(), oBasin);

    }

    // === Age =====================================================================================
    if (oControl->sw_Age){
     // Age for mass balance calculation
      oBudget->TotalPrecipitation_Age();
      //oAtmosphere->getPrecipitation(), oAtmosphere);//, oControl);
      //oBudget->precipitation_Age += oBudget
      oBudget->TotalEvaporationS_Age(oBasin->getEvaporationS_all(), oTracking->getAgeevapS_sum(),
				     oBasin);
      oBudget->TotalEvaporationI_Age(oBasin->getEvaporationI_all(), oTracking->getAgeevapI_sum(),
				     oBasin);
      oBudget->TotalTranspiration_Age(oBasin->getTranspiration_all(), oTracking->getAgeevapT_sum(),
				      oBasin);
      oBudget->TotalBedrockLeakage_Age(oBasin->getFluxLeakage(), oTracking->getAgeleakage(),
				       oBasin);
      oBudget->TotalOvlndFlow_Age(oBasin->getOvlndOutput(), oTracking->getAgeOvlndOutput());
      oBudget->TotalGrndFlow_Age(oBasin->getGw1trOutput(), oTracking->getAgeGw1trOutput(),
        oBasin->getGw2trOutput(), oTracking->getAgeGw2trOutput(),
        oBasin->getGw3trOutput(), oTracking->getAgeGw3trOutput());

      //output = oTracking->getAgesnowpack()->maxi();
      //std::cout << output << endl;
      //output = oTracking->getAgesnowpack()->mini();
      //std::cout << output << endl;
      oBudget->TotalStorage_Age(oBasin->getCanopyStorage(), oTracking->getAgecanopy_sum(),
				oBasin->getSnowWaterEquiv(),  oTracking->getAgesnowpack(),
				oBasin->getPondingWater(), oTracking->getAgeponding(),
        oBasin->getChannelWater(), oTracking->getAgechannel(),
				oBasin->getSoilWaterDepthL1(), oTracking->getAgesoil1(),
				oBasin->getProotzoneL1(),
				oBasin->getSoilWaterDepthL2(), oTracking->getAgesoil2(),
				oBasin->getProotzoneL2(),
				oBasin->getSoilWaterDepthL3(), oTracking->getAgesoil3(),
				oBasin->getProotzoneL3(),
				oBasin->getGrndWater(), oTracking->getAgeGWall(),
				oBasin);//, oControl);

      // Age for BasinAgeSummary.txt
      oBudget->InstSnowmelt_Age(oBasin->getFluxSnowmelt(), oTracking->getAgesnowmelt(),
               oBasin);
      oBudget->InstInfiltration_Age(oBasin->getFluxInfilt(), oTracking->getAgeinfilt(),
               oBasin);
      oBudget->InstEvaporation_Age(oBasin->getEvaporationS_all(), oTracking->getAgeevapS_sum(),
				   oBasin->getEvaporationI_all(), oTracking->getAgeevapI_sum(),
				   oBasin->getTranspiration_all(), oTracking->getAgeevapT_sum(),
				   oBasin);
      oBudget->InstEvaporationS_Age(oBasin->getEvaporationS_all(), oTracking->getAgeevapS_sum(),
				     oBasin);
      oBudget->InstEvaporationI_Age(oBasin->getEvaporationI_all(), oTracking->getAgeevapI_sum(),
				     oBasin);
      oBudget->InstTranspiration_Age(oBasin->getTranspiration_all(), oTracking->getAgeevapT_sum(),
				      oBasin);
      oBudget->InstBedrockLeakage_Age(oBasin->getFluxLeakage(), oTracking->getAgeleakage(),
				       oBasin);

      oBudget->InstOvlndFlow_Age(oBasin->getOvlndOutput(), oTracking->getAgeOvlndOutput());
      oBudget->InstGrndFlow1_Age(oBasin->getGw1trOutput(), oTracking->getAgeGw1trOutput());
      oBudget->InstGrndFlow2_Age(oBasin->getGw2trOutput(), oTracking->getAgeGw2trOutput());
      oBudget->InstGrndFlow3_Age(oBasin->getGw3trOutput(), oTracking->getAgeGw3trOutput());

      oBudget->InstOut_Age(oBasin->getEvaporationS_all(), oTracking->getAgeevapS_sum(),
         oBasin->getEvaporationI_all(), oTracking->getAgeevapI_sum(),
         oBasin->getTranspiration_all(), oTracking->getAgeevapT_sum(),
         oBasin->getFluxLeakage(), oTracking->getAgeleakage(),
         oBasin->getOvlndOutput(), oTracking->getAgeOvlndOutput(),
         oBasin->getGw1trOutput(), oTracking->getAgeGw1trOutput(),
         oBasin->getGw2trOutput(), oTracking->getAgeGw2trOutput(),
         oBasin->getGw3trOutput(), oTracking->getAgeGw3trOutput(),
         oBasin);

      oBudget->InstSrftoChn_Age(oBasin->getFluxSrftoChn(), oTracking->getAgeSrftoChn(), oBasin);
      oBudget->InstGW1toChn_Age(oBasin->getFluxGW1toChn(), oTracking->getAgeGW1toChn(), oBasin);
      oBudget->InstGW2toChn_Age(oBasin->getFluxGW2toChn(), oTracking->getAgeGW2toChn(), oBasin);
      oBudget->InstGW3toChn_Age(oBasin->getFluxGW3toChn(), oTracking->getAgeGW3toChn(), oBasin);
      oBudget->InstRecharge_Age(oBasin->getFluxRecharge(), oTracking->getAgerecharge(), oBasin);

    }

  } // ---------------------------------------------------------------------------------------------
  // Mass balance check
  oBudget->MassBalanceError(oControl);

  return EXIT_SUCCESS;
}
