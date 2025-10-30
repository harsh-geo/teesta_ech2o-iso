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
 * Budget.h
 *
 *  Created on: Mar 8, 2010
 *      Author: Marco Maneta
 */

#ifndef BUDGET_H_
#define BUDGET_H_

#include "Basin.h"
#include "Atmosphere.h"
#include "InitConf.h"

struct Budget {


  double dt;
  double MBErr;

  //init storages
  double initsnowpack; //m3
  double initponding; //m3
  double initchannel; //m3
  //double initvadose; //m3
  double initL1, initL2, initL3; //m3
  //double initgravwater; //m3
  //double initgrndwater; //m3
  double initGW;
  //storages
  REAL8 canopy; //m3
  double snowpack; //m3
  double ponding; //m3
  double channel; //m3
  double vadose; //m3
  double soilL1, soilL2, soilL3; //m3
  double rootzone; //m3
  //double gravwater; //m3
  double grndwater; //m3

  //water inputs
  double precipitation; //m3
  double snowfall; //m3
  double irrigation; // m3

  //water outputs
  double evaporation; //m3
  double evaporationS; //m3
  double evaporationI; //m3
  double transpiration; //m3
  double leakage; //m3
  double ovlndflow; //m3
  double gw1trflow; //m3
  double gw2trflow; //m3
  double gw3trflow; //m3

  // internal fluxes
  double throughfall ; // m3
  double snowmelt ; // m3
  double infiltration; //m3
  double exfiltration; //m3
  double recharge; //m3
  double gw1tochn; //m3
  double gw2tochn; //m3
  double gw3tochn; //m3
  double srftochn; //m3

  //saturation extent
  double satarea; //%
  double snowarea; //%

  double AccountFluxes(const grid *map, const Basin *b);
  double AccountFluxes(const grid *map, const Atmosphere *b);
  double AccountFluxes(const vectCells *timeseries, const Basin *b);
  double AccountVegFluxes(const grid *map, const Basin *b);

  double AccountStorages(const grid *map, const Basin *b);
  double AccountStorages(const grid *map1, const grid *map2, const Basin *b);

  double AccountRelArea(const grid *map, const Basin *b);

  void TotalPrecipitation(const grid* map, const Atmosphere *b);
  void TotalIrrigation(const grid* map, const Atmosphere *b);
  void TotalThroughfall(const grid* map, const Basin *b);
  void TotalSnowmelt(const grid* map, const Basin *b);
  void TotalInfiltration(const grid* map, const Basin*b);
  void TotalEvaporation(const grid* map, const Basin *b);
  void TotalEvaporationS(const grid* map, const Basin *b);
  void TotalEvaporationI(const grid* map, const Basin *b);
  void TotalTranspiration(const grid* map, const Basin *b);
  void TotalRecharge(const grid* map, const Basin*b);
  void TotalExfiltration(const grid* map, const Basin*b);
  void TotalBedrockLeakage(const grid* map, const Basin*b);
  void TotalGW1toChn(const grid* map, const Basin*b);
  void TotalGW2toChn(const grid* map, const Basin*b);
  void TotalGW3toChn(const grid* map, const Basin*b);
  void TotalGWtoChn(const grid* map, const Basin*b);
  void TotalSrftoChn(const grid* map, const Basin*b);
  void TotalOvlndFlow(const vectCells *timeseries, const Basin *b);
  void TotalGrndFlow1(const vectCells *timeseries, const Basin*b);
  void TotalGrndFlow2(const vectCells *timeseries, const Basin*b);
  void TotalGrndFlow3(const vectCells *timeseries, const Basin*b);

  void TotalStorage(	const grid *Canopy,
			const grid *Snow,
			const grid *Ponding,
			const grid *Channel,
			//const grid *Vadose,
			const grid *SoilL1,
			const grid *SoilL2,
			const grid *SoilL3,
			//const grid *GravWater,
			const grid *GrndWater,
			const grid *ProotL1, const grid *ProotL2, const grid *ProotL3,
			const Basin *b);
  void TotalSaturationArea(const grid* map, const Basin*b);
  void TotalSnowArea(const grid* map, const Basin*b);
  void MassBalanceError(const Control *ctrl, const Tracking *trck);

  // (Living) vegetation stores and fluxes ------------------------------------

  double gpp, npp; // gC
  double init_root, init_stem, init_leaf ; // gC
  double root_alloc, stem_alloc, leaf_alloc; // gC
  double root_mass, stem_mass, leaf_mass; // gC
  double root_decay, leaf_fall; // gC

  void TotalGPP(const grid* map, const Basin *b);
  void TotalNPP(const grid* map, const Basin *b);
  void TotalRootAlloc(const grid* map, const Basin *b);
  void TotalStemAlloc(const grid* map, const Basin *b);
  void TotalLeafAlloc(const grid* map, const Basin *b);
  void TotalRootMass(const grid* map, const Basin *b);
  void TotalStemMass(const grid* map, const Basin *b);
  void TotalLeafMass(const grid* map, const Basin *b);
  void TotalRootDecay(const grid* map, const Basin *b);
  void TotalLeafFall(const grid* map, const Basin *b);

  double MBErr_veg;

  // Tracking -----------------------------------------------------------------
  vector<double> MBErr_trc;

  double AccountTrckFluxes(const grid *map1, const grid *map2, const Basin *b);
  double AccountTrckFluxes2(const grid *map1, const grid *map2, const Basin *b);
  double AccountTrckFluxes(const grid *map1, const grid *map2, const Atmosphere *b);
  double AccountTrckFluxes(const grid *map, const Atmosphere *b);//, const Control *ctrl);
  double AccountTrckFluxes2(const grid *map1, const grid *map2, const Atmosphere *b);
  double AccountTrckFluxes(const vectCells *timeseries1, const vectCells *timeseries2);
  double AccountTrckFluxes2(const vectCells *timeseries1, const vectCells *timeseries2);
  double AccountTrckStorages(const grid *map1, const grid *map2, const Basin *b);
  double AccountTrckStorages2(const grid *map1, const grid *map2, const Basin *b);
  double AccountTrckVadose(const grid *mapL1, const grid *mapCL1,
			   const grid *mapL2, const grid *mapCL2,
			   const grid *mapL3, const grid *mapCL3,
			   //const grid *mapGW, const grid *mapCGW,
			   const Basin *b);
  double AccountTrckRootZone(const grid *mapL1, const grid *mapCL1, const grid *mappL1,
			     const grid *mapL2, const grid *mapCL2, const grid *mappL2,
			     const grid *mapL3, const grid *mapCL3, const grid *mappL3,
			     //const grid *mapGW, const grid *mapCGW,
			     const Basin *b);
  double AccountTrckDomain(const grid *mapScanopy, const grid *mapCcanopy,
			   const grid *mapSsnow, const grid *mapCsnow,
			   const grid *mapSponding, const grid *mapCponding,
         const grid *mapSchannel, const grid *mapCchannel,
			   const grid *mapSL1, const grid *mapCL1,
			   const grid *mapSL2, const grid *mapCL2,
			   const grid *mapSL3, const grid *mapCL3,
			   //const grid *mapGW, const grid *mapCGW,
			   const Basin *b);
  double AccountTrckET(const grid* evapS, const grid* CevapS,
		       const grid* evapI, const grid* CevapI,
		       const grid* evapT, const grid* CevapT,
		       const Basin *b);
  double AccountTrckOut(const grid* evapS, const grid* CevapS,
			const grid* evapI, const grid* CevapI,
			const grid* evapT, const grid* CevapT,
			const grid* leakage, const grid* Cleakage,
			const vectCells *OvlndOut, const vectCells *COvlndOut,
      const vectCells *GW1Out, const vectCells *CGW1Out,
      const vectCells *GW2Out, const vectCells *CGW2Out,
      const vectCells *GW3Out, const vectCells *CG3Out,
			const Basin *b);
  double AccountTrckOut(const grid* leakage, const grid* Cleakage,
			const vectCells *OvlndOut, const vectCells *COvlndOut,
      const vectCells *GW1Out, const vectCells *CGW1Out,
      const vectCells *GW2Out, const vectCells *CGW2Out,
      const vectCells *GW3Out, const vectCells *CG3Out,
			const Basin *b);

  void TotalPrecipitation_tracers(UINT4 n, const grid* map1, const grid* map2, const Atmosphere *b);
  void TotalIrrigation_tracers(UINT4 n, const grid* map1, const grid* map2, const Atmosphere *b);
  void TotalEvaporationS_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b);
  void TotalEvaporationI_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b);
  void TotalTranspiration_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b);
  void TotalBedrockLeakage_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin*b);
  void TotalOvlndFlow_tracers(UINT4 n, const vectCells *timeseries1, const vectCells *timeseries2);
  void TotalGrndFlow_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2,
      const vectCells* timeseries3, const vectCells* timeseries4,
      const vectCells* timeseries5, const vectCells* timeseries6);
  void TotalStorage_tracers(UINT4 n,
     const grid *Canopy, const grid *Ccanopy,
			const grid *Snow, const grid *Csnow,
			const grid *Ponding, const grid *Cponding,
      const grid *Channel, const grid *Cchannel,
			const grid *SoilL1, const grid *CsoilL1, const grid *ProotzoneL1,
			 const grid *SoilL2, const grid *CsoilL2, const grid *ProotzoneL2,
       const grid *SoilL3, const grid *CsoilL3, const grid *ProotzoneL3,
			 const grid *GWater, const grid *Cgwater,
			const Basin *b);//, const Control *ctrl);
  void InstPrecipitation_tracers(UINT4 n, const grid* precip, const grid* Cprecip, const Basin *b);
  void InstIrrigation_tracers(UINT4 n, const grid* precip, const grid* Cprecip, const Basin *b);
  void InstSnowmelt_tracers(UINT4 n, const grid* snowmelt, const grid* Csnowmelt, const Basin *b);
  void InstInfiltration_tracers(UINT4 n, const grid* infilt, const grid* Cinfilt, const Basin *b);
  void InstExfiltration_tracers(UINT4 n, const grid* exfilt, const grid* Cexfilt, const Basin *b);
  void InstEvaporation_tracers(UINT4 n, const grid* evapS, const grid* CevapS,
			    const grid* evapI, const grid* CevapI,
			    const grid* evapT, const grid* CevapT,
			    const Basin *b);
  void InstEvaporationS_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b);
  void InstEvaporationI_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b);
  void InstTranspiration_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin *b);
  void InstRecharge_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin*b);
  void InstBedrockLeakage_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin*b);
  void InstSrftoChn_tracers(UINT4 n, const grid* map1, const grid* map2, const Basin*b);
  void InstGW1toChn_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b);
  void InstGW2toChn_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b);
  void InstGW3toChn_tracers(UINT4 n, const grid *map1, const grid *map2, const Basin *b);
  void InstOvlndFlow_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2);
  void InstGrndFlow1_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2);
  void InstGrndFlow2_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2);
  void InstGrndFlow3_tracers(UINT4 n, const vectCells* timeseries1, const vectCells* timeseries2);
  void InstOut_tracers(UINT4 n, const grid* evapS, const grid* CevapS,
         const grid* evapI, const grid* CevapI,
         const grid* evapT, const grid* CevapT,
         const grid* leakage, const grid* Cleakage,
         const vectCells *OvlndOut, const vectCells *COvlndOut,
         const vectCells *GW1Out, const vectCells *CGW1Out,
         const vectCells *GW2Out, const vectCells *CGW2Out,
         const vectCells *GW3Out, const vectCells *CGW3Out,
         const Basin *b);

  // initial storage
  vector<double> initcanopy_trc; //m3.'tracer-unit'
  vector<double> initsnowpack_trc; //m3.'tracer-unit'
  vector<double> initponding_trc; //m3.'tracer-unit'
  vector<double> initchannel_trc; //m3.'tracer-unit'
  vector<double> initL1_trc, initL2_trc, initL3_trc; //m3.'tracer-unit'
  vector<double> initGW_trc; //m3.'tracer-unit'
  //storages
  vector<double> canopy_trc, snowpack_trc, ponding_trc, channel_trc; //m3.'tracer-unit'
  vector<double> soilL1_trc, soilL2_trc, soilL3_trc, grndwater_trc; //m3.'tracer-unit'
  //water inputs
  vector<double> precipitation_trc;
  vector<double> irrigation_trc;
  //water outputs
  vector<double> evaporationS_trc, evaporationI_trc, transpiration_trc; //m3
  vector<double> leakage_trc, ovlndflow_trc;
  vector<double> gw1trflow_trc, gw2trflow_trc, gw3trflow_trc; //m3

  // Values specificially for BasinCSummary.txt
  vector<double> Cprecip, Cirrig, Csnowmelt, Cinfilt, Cexfilt ;
  vector<double> Cgw1tochn, Cgw2tochn, Cgw3tochn, Csrftochn, Crecharge;
  vector<double> Ccanopy, Csnowpack, Cponding, Cchannel;
  vector<double> CsoilL1, CsoilL2, CsoilL3, Cgrndwater;
  vector<double> Ctot, Cvadose, Crootzone;
  // "instantaneous" output ages
  vector<double> Cevap, CevapS, CevapI, CevapT;
  vector<double> Cleakage, CovlndOut, Cgw1Out, Cgw2Out, Cgw3Out, Cout;

  void TrckBalanceError(const Control *ctrl);
  // -----------------------------------------------------------------------------------------

  //constructor inline
  Budget(const Basin *b, const Control *ctrl, const Tracking *trck)
  {

    dt = ctrl->dt;
    canopy = 0;
    snowpack = 0;
    ponding = 0;
    channel = 0;
    soilL1 = 0;
    soilL2 = 0;
    soilL3 = 0;
    rootzone = 0;
    //vadose = 0;
    //gravwater = 0;
    grndwater = 0;
    precipitation = 0;
    irrigation = 0;
    snowfall = 0;
    throughfall = 0 ;
    snowmelt = 0 ;

    evaporation = 0;
    evaporationS = 0;
    evaporationI = 0;
    transpiration = 0;
    leakage = 0;
    ovlndflow = 0;
    gw1trflow = 0;
    gw2trflow = 0;
    gw3trflow = 0;

    infiltration = 0;
    exfiltration = 0;
    recharge = 0;
    srftochn = 0;
    gw1tochn = 0;
    gw2tochn = 0;
    gw3tochn = 0;
    satarea = 0;
    snowarea = 0;

    //calculate initial storages
    initsnowpack = AccountStorages(b->getSnowWaterEquiv(), b);
    initponding = 0 ; //AccountStorages(b->getPondingWater(), b);
    initchannel = AccountStorages(b->getChannelWater(), b);
    //initvadose = AccountStorages(b->getSoilWaterDepth(), b);
    initL1 = AccountStorages(b->getSoilWaterDepthL1(), b);
    initL2 = AccountStorages(b->getSoilWaterDepthL2(), b);
    initL3 = AccountStorages(b->getSoilWaterDepthL3(), b);
    initGW = AccountStorages(b->getInitGroundwater(), b);
    //initgravwater = AccountStorages(b->getGravityWater(), b);
    //initgrndwater = AccountStorages(b->getGrndWater(),b);

    // Vegetation state ----------------------------------------------
    if(ctrl->Rep_VegSummary){

      gpp = 0;
      npp = 0;
      root_mass = 0;
      stem_mass = 0;
      leaf_mass = 0;
      root_alloc = 0;
      stem_alloc = 0;
      leaf_alloc = 0;
      root_decay = 0;
      leaf_fall = 0;

      //calculate initial stocks
      init_root = AccountStorages(b->getRootMass_all(), b);
      init_stem = AccountStorages(b->getStemMass_all(), b);
      init_leaf = AccountStorages(b->getLeafMass_all(), b);

    }

    // Tracking ---------------------------------------------------------------------
    if(ctrl->sw_trck){

      // Instantaneous values
      canopy_trc.clear();
      snowpack_trc.clear();
      ponding_trc.clear();
      channel_trc.clear();
      soilL1_trc.clear();
      soilL2_trc.clear();
      soilL3_trc.clear();
      grndwater_trc.clear();
      precipitation_trc.clear();
      irrigation_trc.clear();
      evaporationS_trc.clear();
      evaporationI_trc.clear();
      transpiration_trc.clear();
      leakage_trc.clear();
      ovlndflow_trc.clear();
      gw1trflow_trc.clear();
      gw2trflow_trc.clear();
      gw3trflow_trc.clear();
      // Values for BasinCSummary.txt
      Cprecip.clear();
      Cirrig.clear();
      Ccanopy.clear() ;
      Csnowpack.clear();
      Csnowmelt.clear();
      Cinfilt.clear();
      Cexfilt.clear();
      Cponding.clear();
      Cchannel.clear();
      CsoilL1.clear();
      CsoilL2.clear();
      CsoilL3.clear();
      Cgrndwater.clear();
      Ctot.clear();
      Cvadose.clear();
      Crootzone.clear();
      Cevap.clear();
      CevapS.clear();
      CevapI.clear();
      CevapT.clear();
      Cleakage.clear();
      CovlndOut.clear();
      Cgw1Out.clear();
      Cgw2Out.clear();
      Cgw3Out.clear();
      Cgw1tochn.clear();
      Cgw2tochn.clear();
      Cgw3tochn.clear();
      Csrftochn.clear();
      Crecharge.clear();
      Cout.clear();

      initcanopy_trc.clear();
      initsnowpack_trc.clear();
      initponding_trc.clear();
      initchannel_trc.clear();
      initL1_trc.clear();
      initL2_trc.clear();
      initL3_trc.clear();
      initGW_trc.clear();

      for (unsigned int k = 0; k < trck->getNumTracers(); k++){
        canopy_trc.push_back(0);
        snowpack_trc.push_back(0);
        ponding_trc.push_back(0);
        channel_trc.push_back(0);
        soilL1_trc.push_back(0);
        soilL2_trc.push_back(0);
        soilL3_trc.push_back(0);
        grndwater_trc.push_back(0);
        precipitation_trc.push_back(0);
        irrigation_trc.push_back(0);
        evaporationS_trc.push_back(0);
        evaporationI_trc.push_back(0);
        transpiration_trc.push_back(0);
        leakage_trc.push_back(0);
        ovlndflow_trc.push_back(0);
        gw1trflow_trc.push_back(0);
        gw2trflow_trc.push_back(0);
        gw3trflow_trc.push_back(0);
        // Values for BasinCSummary.txt
        Cprecip.push_back(0);
        Cirrig.push_back(0);
        Ccanopy.push_back(0) ;
        Csnowpack.push_back(0);
        Csnowmelt.push_back(0);
        Cinfilt.push_back(0);
        Cexfilt.push_back(0);
        Cponding.push_back(0);
        Cchannel.push_back(0);
        CsoilL1.push_back(0);
        CsoilL2.push_back(0);
        CsoilL3.push_back(0);
        Cgrndwater.push_back(0);
        Ctot.push_back(0);
        Cvadose.push_back(0);
        Crootzone.push_back(0);
        Cevap.push_back(0);
        CevapS.push_back(0);
        CevapI.push_back(0);
        CevapT.push_back(0);
        Cleakage.push_back(0);
        CovlndOut.push_back(0);
        Cgw1Out.push_back(0);
        Cgw2Out.push_back(0);
        Cgw3Out.push_back(0);
        Cgw1tochn.push_back(0);
        Cgw2tochn.push_back(0);
        Cgw3tochn.push_back(0);
        Csrftochn.push_back(0);
        Crecharge.push_back(0);
        Cout.push_back(0);
        // initial storages
        initcanopy_trc.push_back(0);
        initsnowpack_trc.push_back(AccountTrckStorages(b->getSnowWaterEquiv(), trck->getsnowpackTracers(k), b));
        initponding_trc.push_back(AccountTrckStorages(b->getPondingWater(), trck->getpondingTracers(k), b));
        initchannel_trc.push_back(AccountTrckStorages(b->getChannelWater(), trck->getchannelTracers(k), b));
        initL1_trc.push_back(AccountTrckStorages(b->getSoilWaterDepthL1(), trck->getsoilTracersL1(k), b));
        initL2_trc.push_back(AccountTrckStorages(b->getSoilWaterDepthL2(), trck->getsoilTracersL2(k), b));
        initL3_trc.push_back(AccountTrckStorages(b->getSoilWaterDepthL3(), trck->getsoilTracersL3(k), b));
        initGW_trc.push_back(AccountTrckStorages(b->getInitGroundwater(), trck->getGWallTracers(k), b));
      }
    }
    // ---------------------------------------------------------------------------------------

  }

};

#endif /* BUDGET_H_ */
