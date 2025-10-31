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
 * Report2maps.cpp
 *
 *  Created on: Aug 19, 2010
 *      Author: Marco.Maneta
 */

#include "Sativa.h"
#include <iostream>
#include <string>
#include <vector>

// === Reporting maps (pcraster way) ----------------------------------------------------

int Report2Maps(){

  // Temporary output tracer name
  string nameTrc ;

  if(oControl->Rep_Long_Rad_Down)
    WriteMapSeries(oAtmosphere->getIncomingLongWave(), "Ldown", oControl->current_ts_count);
  if(oControl->Rep_Short_Rad_Down)
    WriteMapSeries(oAtmosphere->getIncomingShortWave(), "Sdown", oControl->current_ts_count);
  if(oControl->Rep_Precip)
    WriteMapSeries(oAtmosphere->getPrecipitation(), "Pp", oControl->current_ts_count);
  if(oControl->Rep_Irrig and oControl->sw_irrig)
    WriteMapSeries(oAtmosphere->getIrrigation(), "Irg", oControl->current_ts_count);
  if(oControl->Rep_Rel_Humidity)
    WriteMapSeries(oAtmosphere->getRelativeHumidty(), "RH", oControl->current_ts_count);
  if(oControl->Rep_Wind_Speed)
    WriteMapSeries(oAtmosphere->getWindSpeed(), "WndSp", oControl->current_ts_count);
  if(oControl->Rep_AvgAir_Temperature)
    WriteMapSeries(oAtmosphere->getTemperature(), "Tp", oControl->current_ts_count);
  if(oControl->Rep_MinAir_Temperature)
    WriteMapSeries(oAtmosphere->getMinTemperature(), "TpMin", oControl->current_ts_count);
  if(oControl->Rep_MaxAir_Temperature)
    WriteMapSeries(oAtmosphere->getMaxTemperature(), "TpMax", oControl->current_ts_count);

  // "Initial" values: stuff that doesn't change over time: only report the first occurence
  // of reportMap_times
  if(oControl->current_t_step < oControl->reportMap_times){

    // Whether each pixel-layer is in the root zone
    // 0 and 1, can be in between when averaging over veg fractions
    if(oControl->Rep_RootZone_in_L1)
      WriteMap(oBasin->getProotzoneL1(), "RootZone_kL1");
    if(oControl->Rep_RootZone_in_L2)
      WriteMap(oBasin->getProotzoneL2(), "RootZone_kL2");
    if(oControl->Rep_RootZone_in_L3)
      WriteMap(oBasin->getProotzoneL3(), "RootZone_kL3");

    // If exponential porosity profile, give field capacity for each.
    // Else, it's the same across the profile
    if(oControl->toggle_Poros>0){
      if(oControl->Rep_Field_Capacity_L1)
	WriteMap(oBasin->getFieldCapacityL1(), "FCap1");
      if(oControl->Rep_Field_Capacity_L2)
	WriteMap(oBasin->getFieldCapacityL2(), "FCap2");
      if(oControl->Rep_Field_Capacity_L3)
	WriteMap(oBasin->getFieldCapacityL3(), "FCap3");
    } else
      if(oControl->Rep_Field_Capacity_L1 or oControl->Rep_Field_Capacity_L2 or
	  oControl->Rep_Field_Capacity_L3)
	WriteMap(oBasin->getFieldCapacityL1(), "FCap");
  }

  if(oControl->Rep_Canopy_Water_Stor_sum)
    WriteMapSeries(oBasin->getCanopyStorage(), "Cs", oControl->current_ts_count);
  if(oControl->Rep_SWE)
    WriteMapSeries(oBasin->getSnowWaterEquiv(), "SWE", oControl->current_ts_count);
  //if(oControl->Rep_Infilt_Cap)
  //  WriteMapSeries(oBasin->getInfiltCap(), "If", oControl->current_ts_count);
  if(oControl->Rep_Streamflow)
    WriteMapSeries(oBasin->getStreamflow(), "Q", oControl->current_ts_count);
  if(oControl->Rep_Saturation_Area)
    WriteMapSeries(oBasin->getSatArea(), "SatA", oControl->current_ts_count);
  if(oControl->Rep_Ponding_Storage)
    WriteMapSeries(oBasin->getPondingWater(), "PndS", oControl->current_ts_count);
  if(oControl->Rep_Channel_Storage)
    WriteMapSeries(oBasin->getChannelWater(), "ChnS", oControl->current_ts_count);
  if(oControl->Rep_Soil_Water_Content_Average)
    WriteMapSeries(oBasin->getSoilMoist_av(), "SWCav", oControl->current_ts_count);
  if(oControl->Rep_Soil_Water_Content_12)
    WriteMapSeries(oBasin->getSoilMoist_12(), "SWCup", oControl->current_ts_count);
  if(oControl->Rep_Soil_Water_Content_L1)
    WriteMapSeries(oBasin->getSoilMoist1(), "SWC1_", oControl->current_ts_count);
  if(oControl->Rep_Pore_Rel_Humidity_L1)
    WriteMapSeries(oBasin->getPoreRelHum1(), "RHL1", oControl->current_ts_count);
  if(oControl->Rep_Soil_Water_Content_L2)
    WriteMapSeries(oBasin->getSoilMoist2(), "SWC2_", oControl->current_ts_count);
  if(oControl->Rep_Soil_Water_Content_L3)
    WriteMapSeries(oBasin->getSoilMoist3(), "SWC3_", oControl->current_ts_count);
  if(oControl->Rep_WaterTableDepth)
    WriteMapSeries(oBasin->getWaterTableDepth(), "WTD_", oControl->current_ts_count);
  if(oControl->Rep_WaterTableDepth_p)
    WriteMapSeries(oBasin->getWaterTableDepth_p(), "WTDp_", oControl->current_ts_count);
  if(oControl->Rep_WaterTableDepth_L1)
    WriteMapSeries(oBasin->getWaterTableDepth_L1(), "WTDL1_", oControl->current_ts_count);
  if(oControl->Rep_WaterTableDepth_L2)
    WriteMapSeries(oBasin->getWaterTableDepth_L2(), "WTDL2_", oControl->current_ts_count);
  if(oControl->Rep_WaterTableDepth_L3)
    WriteMapSeries(oBasin->getWaterTableDepth_L3(), "WTDL3_", oControl->current_ts_count);
  if(oControl->Rep_Soil_Sat_Deficit)
    WriteMapSeries(oBasin->getSaturationDeficit(), "SatDef", oControl->current_ts_count);
  if(oControl->Rep_Groundwater)
    WriteMapSeries(oBasin->getGrndWater(), "GW", oControl->current_ts_count);
  if(oControl->Rep_Net_Rad_srf)
    WriteMapSeries(oBasin->getNetRad_srf(), "NRs", oControl->current_ts_count);
  if(oControl->Rep_Net_Rad_veg)
    WriteMapSeries(oBasin->getNetRad_veg(), "NRv", oControl->current_ts_count);
  if(oControl->Rep_Net_Rad_tot)
    WriteMapSeries(oBasin->getNetRad_tot(), "NRt", oControl->current_ts_count);
  if(oControl->Rep_Latent_Heat_srf)
    WriteMapSeries(oBasin->getLatheat_srf(), "LatHs", oControl->current_ts_count);
  if(oControl->Rep_Latent_Heat_veg)
    WriteMapSeries(oBasin->getLatheat_veg(), "LatHv", oControl->current_ts_count);
  if(oControl->Rep_Latent_Heat_tot)
    WriteMapSeries(oBasin->getLatheat_tot(), "LatHt", oControl->current_ts_count);
  if(oControl->Rep_Sens_Heat_srf)
    WriteMapSeries(oBasin->getSensHeat_srf(), "SenHs", oControl->current_ts_count);
  if(oControl->Rep_Sens_Heat_veg)
    WriteMapSeries(oBasin->getSensHeat_veg(), "SenHv", oControl->current_ts_count);
  if(oControl->Rep_Sens_Heat_tot)
    WriteMapSeries(oBasin->getSensHeat_tot(), "SenHt", oControl->current_ts_count);
  if(oControl->Rep_Grnd_Heat)
    WriteMapSeries(oBasin->getGrndHeat(), "GrndH", oControl->current_ts_count);
  if(oControl->Rep_Snow_Heat)
    WriteMapSeries(oBasin->getSnwHeat(), "SnowH", oControl->current_ts_count);
  if(oControl->Rep_Soil_Temperature)
    WriteMapSeries(oBasin->getSoilTemp(), "Ts", oControl->current_ts_count);
  if(oControl->Rep_Skin_Temperature)
    WriteMapSeries(oBasin->getSkinTemp(), "Tskin", oControl->current_ts_count);

  if(oControl->Rep_Total_ET)
    WriteMapSeries(oBasin->getEvaporation(), "Evap", oControl->current_ts_count);
  if(oControl->Rep_Transpiration_sum)
    WriteMapSeries(oBasin->getTranspiration_all(), "EvapT", oControl->current_ts_count);
  if(oControl->Rep_Transpi_sum_L1)
    WriteMapSeries(oBasin->getFluxTranspiL1(), "EvTL1", oControl->current_ts_count);
  if(oControl->Rep_Transpi_sum_L2)
    WriteMapSeries(oBasin->getFluxTranspiL2(), "EvTL2", oControl->current_ts_count);
  if(oControl->Rep_Transpi_sum_L3)
    WriteMapSeries(oBasin->getFluxTranspiL3(), "EvTL3", oControl->current_ts_count);
  if(oControl->Rep_Einterception_sum)
    WriteMapSeries(oBasin->getEvaporationI_all(), "EvapI", oControl->current_ts_count);
  if(oControl->Rep_Esoil_sum)
    WriteMapSeries(oBasin->getEvaporationS_all(), "EvapS", oControl->current_ts_count);

  if(oControl->Rep_GPP_sum)
      WriteMapSeries(oBasin->getGPP_all(), "GPP", oControl->current_ts_count);
  if(oControl->Rep_NPP_sum)
      WriteMapSeries(oBasin->getNPP_all(), "NPP", oControl->current_ts_count);
  if(oControl->Rep_RootAlloc_sum)
      WriteMapSeries(oBasin->getRootAlloc_all(), "Aroot", oControl->current_ts_count);
  if(oControl->Rep_StemAlloc_sum)
      WriteMapSeries(oBasin->getStemAlloc_all(), "Astem", oControl->current_ts_count);
  if(oControl->Rep_LeafAlloc_sum)
      WriteMapSeries(oBasin->getLeafAlloc_all(), "Aleaf", oControl->current_ts_count);
  if(oControl->Rep_RootMass_sum)
      WriteMapSeries(oBasin->getRootMass_all(), "root", oControl->current_ts_count);
  if(oControl->Rep_StemMass_sum)
      WriteMapSeries(oBasin->getStemMass_all(), "stem", oControl->current_ts_count);
  if(oControl->Rep_LeafMass_sum)
      WriteMapSeries(oBasin->getLeafMass_all(), "leaf", oControl->current_ts_count);
  if(oControl->Rep_RootDecay_sum)
      WriteMapSeries(oBasin->getRootDecay_all(), "Droot", oControl->current_ts_count);
  if(oControl->Rep_LeafFall_sum)
      WriteMapSeries(oBasin->getLeafFall_all(), "Dleaf", oControl->current_ts_count);

  // Internal vertical fluxes
  if (oControl->Rep_Throughfall)
    WriteMapSeries(oBasin->getFluxThroughfall(), "ThFall", oControl->current_ts_count);
  if(oControl->Rep_Melt)
    WriteMapSeries(oBasin->getFluxSnowmelt(), "Melt", oControl->current_ts_count);
  if(oControl->Rep_GW1toChn)
    WriteMapSeries(oBasin->getFluxGW1toChn(), "GW1Chn", oControl->current_ts_count);
  if(oControl->Rep_GW2toChn)
    WriteMapSeries(oBasin->getFluxGW2toChn(), "GW2Chn", oControl->current_ts_count);
  if(oControl->Rep_GW3toChn)
    WriteMapSeries(oBasin->getFluxGW3toChn(), "GW3Chn", oControl->current_ts_count);
  if(oControl->Rep_SrftoChn)
    WriteMapSeries(oBasin->getFluxSrftoChn(), "SrfChn", oControl->current_ts_count);
  if(oControl->Rep_Infilt)
    WriteMapSeries(oBasin->getFluxInfilt(), "Inf", oControl->current_ts_count);
  if(oControl->Rep_Exfilt)
    WriteMapSeries(oBasin->getFluxExfilt(), "RSrf", oControl->current_ts_count);
  if(oControl->Rep_PercolL2)
    WriteMapSeries(oBasin->getFluxPercolL2(), "PrcL2", oControl->current_ts_count);
  if(oControl->Rep_ReturnL1)
    WriteMapSeries(oBasin->getFluxL2toL1(), "RL1", oControl->current_ts_count);
  if(oControl->Rep_PercolL3)
    WriteMapSeries(oBasin->getFluxPercolL3(), "PrcL3", oControl->current_ts_count);
  if(oControl->Rep_Recharge)
    WriteMapSeries(oBasin->getFluxRecharge(), "Rchg", oControl->current_ts_count);
  if(oControl->Rep_Leakage)
    WriteMapSeries(oBasin->getFluxLeakage(), "Leak", oControl->current_ts_count);
  if(oControl->Rep_ReturnL2)
    WriteMapSeries(oBasin->getFluxL3toL2(), "RL2", oControl->current_ts_count);
  // Internal lateral fluxes
  if(oControl->Rep_LattoSrf)
    WriteMapSeries(oBasin->getFluxLattoSrf(), "LSrfi", oControl->current_ts_count);
  if(oControl->Rep_LattoChn)
    WriteMapSeries(oBasin->getFluxLattoChn(), "LChni", oControl->current_ts_count);
  if(oControl->Rep_LattoGW1)
    WriteMapSeries(oBasin->getFluxLattoGW1(), "LGW1i", oControl->current_ts_count);
  if(oControl->Rep_LattoGW2)
    WriteMapSeries(oBasin->getFluxLattoGW2(), "LGW2i", oControl->current_ts_count);
  if(oControl->Rep_LattoGW3)
    WriteMapSeries(oBasin->getFluxLattoGW3(), "LGW3i", oControl->current_ts_count);
  if(oControl->Rep_ChntoLat)
    WriteMapSeries(oBasin->getFluxChntoLat(), "LChno", oControl->current_ts_count);
  if(oControl->Rep_SrftoLat)
    WriteMapSeries(oBasin->getFluxSrftoLat(), "LSrfo", oControl->current_ts_count);
  if(oControl->Rep_GW1toLat)
    WriteMapSeries(oBasin->getFluxGW1toLat(), "LGW1o", oControl->current_ts_count);
  if(oControl->Rep_GW2toLat)
    WriteMapSeries(oBasin->getFluxGW2toLat(), "LGW2o", oControl->current_ts_count);
  if(oControl->Rep_GW3toLat)
    WriteMapSeries(oBasin->getFluxGW3toLat(), "LGW3o", oControl->current_ts_count);
  // Cumulative values
  if(oControl->Rep_GW1toChnacc)
    WriteMapSeries(oBasin->getAccGW1toChn(), "GW1ChnA", oControl->current_ts_count);
    if(oControl->Rep_GW2toChnacc)
      WriteMapSeries(oBasin->getAccGW2toChn(), "GW2ChnA", oControl->current_ts_count);
      if(oControl->Rep_GW3toChnacc)
        WriteMapSeries(oBasin->getAccGW3toChn(), "GW3ChnA", oControl->current_ts_count);
  if(oControl->Rep_SrftoChnacc)
    WriteMapSeries(oBasin->getAccSrftoChn(), "SrfChnA", oControl->current_ts_count);
  if(oControl->Rep_Infiltacc)
    WriteMapSeries(oBasin->getAccInfilt(), "InfA", oControl->current_ts_count);
  if(oControl->Rep_Exfiltacc)
    WriteMapSeries(oBasin->getAccExfilt(), "RSrfA", oControl->current_ts_count);
  if(oControl->Rep_PercolL2acc)
    WriteMapSeries(oBasin->getAccPercolL2(), "PrcL2A", oControl->current_ts_count);
  if(oControl->Rep_ReturnL1acc)
    WriteMapSeries(oBasin->getAccL2toL1(), "RL1A", oControl->current_ts_count);
  if(oControl->Rep_PercolL3acc)
    WriteMapSeries(oBasin->getAccPercolL3(), "PrcL3A", oControl->current_ts_count);
  if(oControl->Rep_Rechargeacc)
    WriteMapSeries(oBasin->getAccRecharge(), "RchgA", oControl->current_ts_count);
  if(oControl->Rep_Leakageacc)
    WriteMapSeries(oBasin->getAccLeakage(), "LeakA", oControl->current_ts_count);
  if(oControl->Rep_ReturnL2acc)
    WriteMapSeries(oBasin->getAccL3toL2(), "RL2A", oControl->current_ts_count);
  if(oControl->Rep_EvaporationIacc)
    WriteMapSeries(oBasin->getAccEvaporationI(), "EiA", oControl->current_ts_count);
  if(oControl->Rep_EvaporationSacc)
    WriteMapSeries(oBasin->getAccEvaporationS(), "EsA", oControl->current_ts_count);
  if(oControl->Rep_EvaporationTacc)
    WriteMapSeries(oBasin->getAccEvaporationT(), "TrpA", oControl->current_ts_count);
  if(oControl->Rep_TranspiL1acc)
    WriteMapSeries(oBasin->getAccTranspiL1(), "TrpL1A", oControl->current_ts_count);
  if(oControl->Rep_TranspiL2acc)
    WriteMapSeries(oBasin->getAccTranspiL2(), "TrpL2A", oControl->current_ts_count);
if(oControl->Rep_TranspiL3acc)
    WriteMapSeries(oBasin->getAccTranspiL3(), "TrpL3A", oControl->current_ts_count);
  if(oControl->Rep_LattoSrfacc)
    WriteMapSeries(oBasin->getAccLattoSrf(), "LSrfiA", oControl->current_ts_count);
  if(oControl->Rep_LattoChnacc)
    WriteMapSeries(oBasin->getAccLattoChn(), "LChniA", oControl->current_ts_count);
  if(oControl->Rep_LattoGW1acc)
    WriteMapSeries(oBasin->getAccLattoGW1(), "LGW1iA", oControl->current_ts_count);
  if(oControl->Rep_LattoGW2acc)
    WriteMapSeries(oBasin->getAccLattoGW2(), "LGW2iA", oControl->current_ts_count);
  if(oControl->Rep_LattoGW3acc)
    WriteMapSeries(oBasin->getAccLattoGW3(), "LGW3iA", oControl->current_ts_count);
  if(oControl->Rep_SrftoLatacc)
    WriteMapSeries(oBasin->getAccSrftoLat(), "LSrfoA", oControl->current_ts_count);
  if(oControl->Rep_GW1toLatacc)
    WriteMapSeries(oBasin->getAccGW1toLat(), "LGW1oA", oControl->current_ts_count);
  if(oControl->Rep_GW2toLatacc)
    WriteMapSeries(oBasin->getAccGW2toLat(), "LGW2oA", oControl->current_ts_count);
  if(oControl->Rep_GW3toLatacc)
    WriteMapSeries(oBasin->getAccGW3toLat(), "LGW3oA", oControl->current_ts_count);
  if(oControl->Rep_ChntoLatacc)
    WriteMapSeries(oBasin->getAccChntoLat(), "LChnoA", oControl->current_ts_count);

  if(oControl->sw_trck and oControl->sw_TPD){
    if(oControl->Rep_Moist_MW1)
      WriteMapSeries(oBasin->getMoistureMW1(), "SWCMW1", oControl->current_ts_count);
    if(oControl->Rep_Moist_MW2)
      WriteMapSeries(oBasin->getMoistureMW2(), "SWCMW2", oControl->current_ts_count);
    if(oControl->Rep_Frac_MW1)
      WriteMapSeries(oBasin->getFracMW1(), "fMW1", oControl->current_ts_count);
    if(oControl->Rep_Frac_MW2)
      WriteMapSeries(oBasin->getFracMW2(), "fMW2", oControl->current_ts_count);
    if(oControl->Rep_Frac_MW12)
      WriteMapSeries(oBasin->getFracMW12(), "fMW12", oControl->current_ts_count);
  }


  // Tracking maps
  if(oControl->sw_trck){

    for (unsigned int k = 0; k < oTracking->getNumTracers(); k++){

      nameTrc = oTracking->getTracerList()[k] ;

      // In some cases, used actual metric name for these tracers
      if(nameTrc == "2H")
        nameTrc = "d2H" ;
      if(nameTrc == "18O")
        nameTrc = "d18O" ;
      if(nameTrc == "Cl")
        nameTrc = "cCl" ;
      if(nameTrc == "fMelt")
	      nameTrc = "fM" ;
      if(nameTrc == "fGWlat")
	      nameTrc = "fG";
      if(nameTrc == "fGWlat1")
        nameTrc = "fG1";
      if(nameTrc == "fGWlat2")
        nameTrc = "fG2";
      if(nameTrc == "fGWlat3")
        nameTrc = "fG3";
      if(nameTrc == "fGWseep")
        nameTrc = "fGs";
      if(nameTrc == "fGWseep1")
        nameTrc = "fGs1";
      if(nameTrc == "fGWseep2")
        nameTrc = "fGs2";
      if(nameTrc == "fGWseep3")
        nameTrc = "fGs3";


      if(oControl->Rep_Trc_precip[k]){
        if(nameTrc == "d2H")
          WriteMapSeries(oAtmosphere->getd2Hprecip(), nameTrc+"pcp", oControl->current_ts_count);
        if(nameTrc == "d18O")
          WriteMapSeries(oAtmosphere->getd18Oprecip(), nameTrc+"pcp", oControl->current_ts_count);
        if(nameTrc == "cCl")
          WriteMapSeries(oAtmosphere->getcClprecip(), nameTrc+"pcp", oControl->current_ts_count);
      }
      if(oControl->sw_irrig){
	if(oControl->Rep_Trc_irrig[k]){
	  if(nameTrc == "d2H")
	    WriteMapSeries(oAtmosphere->getd2Hirrig(), nameTrc+"irg", oControl->current_ts_count);
	  if(nameTrc == "d18O")
	    WriteMapSeries(oAtmosphere->getd18Oirrig(), nameTrc+"irg", oControl->current_ts_count);
	  if(nameTrc == "cCl")
	    WriteMapSeries(oAtmosphere->getcClirrig(), nameTrc+"irg", oControl->current_ts_count);
	}
      }
      if(oControl->Rep_Trc_air[k])
        WriteMapSeries(oTracking->getairTracers(k), nameTrc+"air", oControl->current_ts_count);
      if(oControl->Rep_Trc_canopy_sum[k])
        WriteMapSeries(oTracking->getcanopyTracers_sum(k), nameTrc+"cnp", oControl->current_ts_count);
      if(oControl->Rep_Trc_snowpack[k])
        WriteMapSeries(oTracking->getsnowpackTracers(k), nameTrc+"snw", oControl->current_ts_count);
      if(oControl->Rep_Trc_snowmelt[k])
        WriteMapSeries(oTracking->getsnowmeltTracers(k), nameTrc+"snwm", oControl->current_ts_count);
      if(oControl->Rep_Trc_ponding[k])
        WriteMapSeries(oTracking->getpondingTracers(k), nameTrc+"pnd", oControl->current_ts_count);
      if(oControl->Rep_Trc_channel[k])
        WriteMapSeries(oTracking->getchannelTracers(k), nameTrc+"chn", oControl->current_ts_count);
      if(oControl->Rep_Trc_infilt[k])
        WriteMapSeries(oTracking->getinfiltTracers(k), nameTrc+"inf", oControl->current_ts_count);
      if(oControl->Rep_Trc_soil1[k])
        WriteMapSeries(oTracking->getsoilTracersL1(k), nameTrc+"sL1", oControl->current_ts_count);
      if(oControl->Rep_Trc_soil2[k])
        WriteMapSeries(oTracking->getsoilTracersL2(k), nameTrc+"sL2", oControl->current_ts_count);
      if(oControl->Rep_Trc_soilUp[k])
        WriteMapSeries(oTracking->getsoilTracersL1L2(k), nameTrc+"sUp", oControl->current_ts_count);
      if(oControl->Rep_Trc_soil3[k])
        WriteMapSeries(oTracking->getsoilTracersL3(k), nameTrc+"sL3", oControl->current_ts_count);
      if(oControl->Rep_Trc_soilAv[k])
        WriteMapSeries(oTracking->getsoilTracersAv(k), nameTrc+"sAv", oControl->current_ts_count);
      if(oControl->Rep_Trc_GWall[k])
        WriteMapSeries(oTracking->getGWallTracers(k), nameTrc+"gw", oControl->current_ts_count);
      if(oControl->Rep_Trc_GWtop[k])
        WriteMapSeries(oTracking->getGWtopTracers(k), nameTrc+"gwt", oControl->current_ts_count);
      if(oControl->Rep_Trc_evapS_sum[k])
        WriteMapSeries(oTracking->getevapSTracers_sum(k), nameTrc+"eS", oControl->current_ts_count);
      if(oControl->Rep_Trc_evapI_sum[k])
        WriteMapSeries(oTracking->getevapITracers_sum(k), nameTrc+"eI", oControl->current_ts_count);
      if(oControl->Rep_Trc_evapT_sum[k])
        WriteMapSeries(oTracking->getevapTTracers_sum(k), nameTrc+"eT", oControl->current_ts_count);
      if(oControl->sw_TPD){
        if(oControl->Rep_Trc_MW1[k])
  	      WriteMapSeries(oTracking->getsoilTracersMW1(k), nameTrc+"MW1", oControl->current_ts_count);
        if(oControl->Rep_Trc_MW2[k])
  	      WriteMapSeries(oTracking->getsoilTracersMW2(k), nameTrc+"MW2", oControl->current_ts_count);
        if(oControl->Rep_Trc_TB1[k])
  	      WriteMapSeries(oTracking->getsoilTracersTB1(k), nameTrc+"TB1", oControl->current_ts_count);
        if(oControl->Rep_Trc_TB2[k])
  	      WriteMapSeries(oTracking->getsoilTracersTB2(k), nameTrc+"TB2", oControl->current_ts_count);
      }
    } // end loop on tracers
  } // if trck

  for (int i = 0; i < oControl->NumSpecs; i++) {
    stringstream name;

    if(oControl->Rep_Veget_frac) {
      name << "p" << i << "_";
      //WriteMapSeries(oBasin->getVegetFrac(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getVegetFrac(i), name.str());
      name.str("");
    }

    if(oControl->Rep_Stem_Density) {
      name << "ntr" << i << "_";
      //WriteMapSeries(oBasin->getStemDensity(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getStemDensity(i), name.str());
      name.str("");
    }

    if(oControl->Rep_RootFrac1Species) {
      name << "L1Ro" << i << "_";
      //WriteMapSeries(oBasin->getRootFrac1(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getRootFrac1(i), name.str());
      name.str("");
    }
    if(oControl->Rep_RootFrac2Species) {
      name << "L2Ro" << i << "_";
      //WriteMapSeries(oBasin->getRootFrac2(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getRootFrac2(i), name.str());
      name.str("");
    }

    if(oControl->Rep_Leaf_Area_Index) {
      name << "lai" << i << "_";
      WriteMapSeries(oBasin->getLAI(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Stand_Age) {
      name << "age" << i << "_";
      WriteMapSeries(oBasin->getStandAge(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Canopy_Conductance) {
      name << "gc" << i << "_";
      WriteMapSeries(oBasin->getCanopyCond(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_GPP) {
      name << "gpp" << i << "_";
      WriteMapSeries(oBasin->getGPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_NPP) {
      name << "npp" << i << "_";
      WriteMapSeries(oBasin->getNPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Basal_Area) {
      name << "bas" << i << "_";
      WriteMapSeries(oBasin->getBasalArea(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Tree_Height) {
      name << "hgt" << i << "_";
      //WriteMapSeries(oBasin->getTreeHeight(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getTreeHeight(i), name.str());
      name.str("");
    }

    if(oControl->Rep_Root_Mass) {
      name << "root" << i << "_";
      //WriteMapSeries(oBasin->getRootMass(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getRootMass(i), name.str());
      name.str("");
    }

    if(oControl->Rep_Canopy_Temp) {
      name << "Tc" << i << "_";
      WriteMapSeries(oBasin->getCanopyTemp(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Canopy_NetR) {
      name << "NRc" << i << "_";
      WriteMapSeries(oBasin->getCanopyNetRad(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Canopy_LE_E) {
      name << "LEEi" << i << "_";
      WriteMapSeries(oBasin->getCanopyLatHeatE(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->Rep_Canopy_LE_T) {
      name << "LETr" << i << "_";
      WriteMapSeries(oBasin->getCanopyLatHeatT(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Canopy_Sens_Heat) {
      name << "Hc" << i << "_";
      WriteMapSeries(oBasin->getCanopySensHeat(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_Canopy_Water_Stor) {
      name << "Cs" << i << "_";
      WriteMapSeries(oBasin->getCanopyWaterStor(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->Rep_ETspecies) {
      name << "ETc" << i << "_";
      WriteMapSeries(oBasin->getETspecies(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->Rep_Transpiration) {
      name << "Tr" << i << "_";
      WriteMapSeries(oBasin->getTranspiration(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->Rep_Einterception) {
      name << "Ei" << i << "_";
      WriteMapSeries(oBasin->getEinterception(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->Rep_Esoil) {
      name << "Es" << i << "_";
      WriteMapSeries(oBasin->getEsoil(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    // Tracking
    if(oControl->sw_trck){

      for (unsigned int k = 0; k < oTracking->getNumTracers(); k++){

        nameTrc = oTracking->getTracerList()[k] ;

        // In some cases, used actual metric name for these tracers
        if(nameTrc == "2H")
          nameTrc = "d2H" ;
        if(nameTrc == "18O")
          nameTrc = "d18O" ;
        if(nameTrc == "Cl")
          nameTrc = "cCl" ;

        if(oControl->Rep_Trc_canopy[k]) {
  	      name << nameTrc+"Cs" << i << "_";
  	      WriteMapSeries(oBasin->getcanopyTracers(i, k), name.str() , oControl->current_ts_count);
  	      name.str("");
        }
        if(oControl->Rep_Trc_evapS[k]) {
          name << nameTrc+"eS" << i << "_";
  	      WriteMapSeries(oBasin->getevapSTracers(i, k), name.str() , oControl->current_ts_count);
  	      name.str("");
        }
        if(oControl->Rep_Trc_evapI[k]) {
          name << nameTrc+"eI" << i << "_";
  	      WriteMapSeries(oBasin->getevapITracers(i, k), name.str() , oControl->current_ts_count);
  	      name.str("");
        }
        if(oControl->Rep_Trc_evapT[k]) {
          name << nameTrc+"eT" << i << "_";
  	      WriteMapSeries(oBasin->getevapTTracers(i, k), name.str() , oControl->current_ts_count);
  	      name.str("");
        }
      } // end loop tracers
    } // if trck

  } // end loop species

  return EXIT_SUCCESS;
}

// === Reporting time series (pcraster way) ----------------------------------------------------

int Report2Ts(){

  string nameTrc ;

  if(oControl->RepTs_Long_Rad_Down){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Ldown.tab");
    oReport->ReportTimeSeries(oAtmosphere->getIncomingLongWave(),
		  oControl->path_ResultsFolder+"Ldown.tab", oControl->current_ts_count);
  }
  if(oControl->RepTs_Short_Rad_Down){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Sdown.tab");
    oReport->ReportTimeSeries(oAtmosphere->getIncomingShortWave(),
			      oControl->path_ResultsFolder + "Sdown.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Precip){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Precip.tab");
    oReport->ReportTimeSeries(oAtmosphere->getPrecipitation(),
			      oControl->path_ResultsFolder + "Precip.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Irrig and oControl->sw_irrig){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Irrig.tab");
    oReport->ReportTimeSeries(oAtmosphere->getIrrigation(),
            oControl->path_ResultsFolder + "Irrig.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_Rel_Humidity){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "RelHumid.tab");
    oReport->ReportTimeSeries(oAtmosphere->getRelativeHumidty(),
			      oControl->path_ResultsFolder + "RelHumid.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Wind_Speed){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WindSpeed.tab");
    oReport->ReportTimeSeries(oAtmosphere->getWindSpeed(),
			      oControl->path_ResultsFolder + "WindSpeed.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_AvgAir_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "AvgTemp.tab");
    oReport->ReportTimeSeries(oAtmosphere->getTemperature(),
			      oControl->path_ResultsFolder + "AvgTemp.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_MinAir_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "MinTemp.tab");
    oReport->ReportTimeSeries(oAtmosphere->getMinTemperature(),
			      oControl->path_ResultsFolder + "MinTemp.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_MaxAir_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "MaxTemp.tab");
    oReport->ReportTimeSeries(oAtmosphere->getMaxTemperature(),
			      oControl->path_ResultsFolder + "MaxTemp.tab",
			      oControl->current_ts_count);
  }

  // If exponential porosity profile, give field capacity for each.
  // Else, it's the same across the profile
  if(oControl->toggle_Poros>0){
    if(oControl->RepTs_Field_Capacity_L1){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCapL1.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL1(),
				oControl->path_ResultsFolder + "FieldCapL1.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Field_Capacity_L2){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCapL2.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL2(),
				oControl->path_ResultsFolder + "FieldCapL2.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Field_Capacity_L3){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCapL3.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL3(),
				oControl->path_ResultsFolder + "FieldCapL3.tab",
				oControl->current_ts_count);
    }
  } else
    if(oControl->RepTs_Field_Capacity_L1 or oControl->RepTs_Field_Capacity_L2 or
	oControl->RepTs_Field_Capacity_L3){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCap.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL3(),
				oControl->path_ResultsFolder + "FieldCap.tab",
				oControl->current_ts_count);
    }

  if(oControl->RepTs_OutletDischarge){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "OutletDisch.tab");
    oReport->ReportVectCells(oBasin->getOvlndOutput(),
           oControl->path_ResultsFolder + "OutletDisch.tab",
           oControl->current_ts_count);
  }

  if(oControl->RepTs_Canopy_Water_Stor_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "CanopyWaterStor.tab");
    oReport->ReportTimeSeries(oBasin->getCanopyStorage(),
			      oControl->path_ResultsFolder + "CanopyWaterStor.tab",
			      oControl->current_ts_count);
  }


  if(oControl->RepTs_SWE){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SWE.tab");
    oReport->ReportTimeSeries(oBasin->getSnowWaterEquiv(),
			      oControl->path_ResultsFolder + "SWE.tab",
			      oControl->current_ts_count);
  }
  /*if(oControl->RepTs_Infilt_Cap){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "InfiltCap.tab");
    oReport->ReportTimeSeries(oBasin->getInfiltCap(),
			      oControl->path_ResultsFolder + "InfiltCap.tab",
			      oControl->current_ts_count);
			      }*/
  if(oControl->RepTs_Streamflow){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Streamflow.tab");
    oReport->ReportTimeSeries(oBasin->getStreamflow(),
			      oControl->path_ResultsFolder + "Streamflow.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Ponding_Storage){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Ponding.tab");
    oReport->ReportTimeSeries(oBasin->getPondingWater(),
			      oControl->path_ResultsFolder + "Ponding.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_Channel_Storage){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ChannelStorage.tab");
    oReport->ReportTimeSeries(oBasin->getChannelWater(),
			      oControl->path_ResultsFolder + "ChannelStorage.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Soil_Water_Content_Average){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureAv.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist_av(),
			      oControl->path_ResultsFolder + "SoilMoistureAv.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Soil_Water_Content_12){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureUp.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist_12(),
			      oControl->path_ResultsFolder + "SoilMoistureUp.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Soil_Water_Content_L1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureL1.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist1(),
			      oControl->path_ResultsFolder + "SoilMoistureL1.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Pore_Rel_Humidity_L1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "PoreRelHumid_L1.tab");
    oReport->ReportTimeSeries(oBasin->getPoreRelHum1(),
            oControl->path_ResultsFolder + "PoreRelHumid_L1.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_Soil_Water_Content_L2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureL2.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist2(),
			      oControl->path_ResultsFolder + "SoilMoistureL2.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Soil_Water_Content_L3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureL3.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist3(),
			      oControl->path_ResultsFolder + "SoilMoistureL3.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_WaterTableDepth){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth.tab");
    oReport->ReportTimeSeries(oBasin->getWaterTableDepth(),
			      oControl->path_ResultsFolder + "WaterTableDepth.tab",
			      oControl->current_ts_count);
    // if(oControl->GetTimeStep() <= oControl->report_times)
    //   oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth_int.tab");
    // oReport->ReportTimeSeries(oBasin->getWaterTableDepth_int(),
    // 			      oControl->path_ResultsFolder + "WaterTableDepth_int.tab",
    // 			      oControl->current_ts_count);
  }
  if(oControl->RepTs_WaterTableDepth_p){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth_p.tab");
    oReport->ReportTimeSeries(oBasin->getWaterTableDepth_p(),
			      oControl->path_ResultsFolder + "WaterTableDepth_p.tab",
			      oControl->current_ts_count);
    // if(oControl->GetTimeStep() <= oControl->report_times)
    //   oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth_p_int.tab");
    // oReport->ReportTimeSeries(oBasin->getWaterTableDepth2_int(),
    // 			      oControl->path_ResultsFolder + "WaterTableDepth_p_int.tab",
    // 			      oControl->current_ts_count);
  }
  if(oControl->RepTs_WaterTableDepth_L1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth_L1.tab");
    oReport->ReportTimeSeries(oBasin->getWaterTableDepth_L1(),
			      oControl->path_ResultsFolder + "WaterTableDepth_L1.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_WaterTableDepth_L2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth_L2.tab");
    oReport->ReportTimeSeries(oBasin->getWaterTableDepth_L2(),
			      oControl->path_ResultsFolder + "WaterTableDepth_L2.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_WaterTableDepth_L3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth_L3.tab");
    oReport->ReportTimeSeries(oBasin->getWaterTableDepth_L3(),
			      oControl->path_ResultsFolder + "WaterTableDepth_L3.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Soil_Sat_Deficit){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilSatDef.tab");
    oReport->ReportTimeSeries(oBasin->getSaturationDeficit(),
			      oControl->path_ResultsFolder + "SoilSatDef.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Groundwater) {
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GroundWater.tab");
    oReport->ReportTimeSeries(oBasin->getGrndWater(),
			      oControl->path_ResultsFolder + "GroundWater.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Net_Rad_srf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "NetRad_srf.tab");
    oReport->ReportTimeSeries(oBasin->getNetRad_srf(),
			      oControl->path_ResultsFolder + "NetRad_srf.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Net_Rad_veg){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "NetRad_veg.tab");
    oReport->ReportTimeSeries(oBasin->getNetRad_veg(),
			      oControl->path_ResultsFolder + "NetRad_veg.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Net_Rad_tot){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "NetRad_tot.tab");
    oReport->ReportTimeSeries(oBasin->getNetRad_tot(),
			      oControl->path_ResultsFolder + "NetRad_tot.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_Latent_Heat_srf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LatHeat_srf.tab");
    oReport->ReportTimeSeries(oBasin->getLatheat_srf(),
			      oControl->path_ResultsFolder + "LatHeat_srf.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Latent_Heat_veg){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LatHeat_veg.tab");
    oReport->ReportTimeSeries(oBasin->getLatheat_veg(),
			      oControl->path_ResultsFolder + "LatHeat_veg.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Latent_Heat_tot){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LatHeat_tot.tab");
    oReport->ReportTimeSeries(oBasin->getLatheat_tot(),
			      oControl->path_ResultsFolder + "LatHeat_tot.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_Sens_Heat_srf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SensHeat_srf.tab");
    oReport->ReportTimeSeries(oBasin->getSensHeat_srf(),
			      oControl->path_ResultsFolder + "SensHeat_srf.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Sens_Heat_veg){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SensHeat_veg.tab");
    oReport->ReportTimeSeries(oBasin->getSensHeat_veg(),
			      oControl->path_ResultsFolder + "SensHeat_veg.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Sens_Heat_tot){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SensHeat_tot.tab");
    oReport->ReportTimeSeries(oBasin->getSensHeat_tot(),
			      oControl->path_ResultsFolder + "SensHeat_tot.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_Grnd_Heat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GrndHeat.tab");
    oReport->ReportTimeSeries(oBasin->getGrndHeat(),
			      oControl->path_ResultsFolder + "GrndHeat.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Snow_Heat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SnowHeat.tab");
    oReport->ReportTimeSeries(oBasin->getSnwHeat(),
			      oControl->path_ResultsFolder + "SnowHeat.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Soil_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilTemp.tab");
    oReport->ReportTimeSeries(oBasin->getSoilTemp(),
			      oControl->path_ResultsFolder + "SoilTemp.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_Skin_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SkinTemp.tab");
    oReport->ReportTimeSeries(oBasin->getSkinTemp(),
			      oControl->path_ResultsFolder + "SkinTemp.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_Total_ET){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Evap.tab");
    oReport->ReportTimeSeries(oBasin->getEvaporation(),
			      oControl->path_ResultsFolder + "Evap.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Transpiration_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT.tab");
    oReport->ReportTimeSeries(oBasin->getTranspiration_all(),
			      oControl->path_ResultsFolder + "EvapT.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Transpi_sum_L1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT_L1.tab");
    oReport->ReportTimeSeries(oBasin->getFluxTranspiL1(),
			      oControl->path_ResultsFolder + "EvapT_L1.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Transpi_sum_L2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT_L2.tab");
    oReport->ReportTimeSeries(oBasin->getFluxTranspiL2(),
			      oControl->path_ResultsFolder + "EvapT_L2.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Transpi_sum_L3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT_L3.tab");
    oReport->ReportTimeSeries(oBasin->getFluxTranspiL3(),
			      oControl->path_ResultsFolder + "EvapT_L3.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Einterception_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapI.tab");
    oReport->ReportTimeSeries(oBasin->getEvaporationI_all(),
			      oControl->path_ResultsFolder + "EvapI.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Esoil_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapS.tab");
    oReport->ReportTimeSeries(oBasin->getEvaporationS_all(),
			      oControl->path_ResultsFolder + "EvapS.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_GPP_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GPP.tab");
    oReport->ReportTimeSeries(oBasin->getGPP_all(),
			      oControl->path_ResultsFolder + "GPP.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_NPP_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "NPP.tab");
    oReport->ReportTimeSeries(oBasin->getNPP_all(),
			      oControl->path_ResultsFolder + "NPP.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_RootAlloc_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "RootAlloc.tab");
    oReport->ReportTimeSeries(oBasin->getRootAlloc_all(),
            oControl->path_ResultsFolder + "RootAlloc.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_StemAlloc_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "StemAlloc.tab");
    oReport->ReportTimeSeries(oBasin->getStemAlloc_all(),
            oControl->path_ResultsFolder + "StemAlloc.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_LeafAlloc_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LeafAlloc.tab");
    oReport->ReportTimeSeries(oBasin->getLeafAlloc_all(),
            oControl->path_ResultsFolder + "LeafAlloc.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_RootMass_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "RootBiomass.tab");
    oReport->ReportTimeSeries(oBasin->getRootMass_all(),
            oControl->path_ResultsFolder + "RootBiomass.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_StemMass_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "StemBiomass.tab");
    oReport->ReportTimeSeries(oBasin->getStemMass_all(),
            oControl->path_ResultsFolder + "StemBiomass.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_LeafMass_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LeafBiomass.tab");
    oReport->ReportTimeSeries(oBasin->getLeafMass_all(),
            oControl->path_ResultsFolder + "LeafBiomass.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_RootDecay_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "RootDecay.tab");
    oReport->ReportTimeSeries(oBasin->getRootDecay_all(),
            oControl->path_ResultsFolder + "RootDecay.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_LeafFall_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LeafFall.tab");
    oReport->ReportTimeSeries(oBasin->getLeafFall_all(),
            oControl->path_ResultsFolder + "LeafFall.tab",
            oControl->current_ts_count);
  }

  // Some vertical - lateral fluxes
  if (oControl->RepTs_Throughfall){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Throughfall.tab");
    oReport->ReportTimeSeries(oBasin->getFluxThroughfall(),
			      oControl->path_ResultsFolder + "Throughfall.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Melt){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Snowmelt.tab");
    oReport->ReportTimeSeries(oBasin->getFluxSnowmelt(),
			      oControl->path_ResultsFolder + "Snowmelt.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_GW1toChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW1toChn.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGW1toChn(),
			      oControl->path_ResultsFolder + "GW1toChn.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_GW2toChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW2toChn.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGW2toChn(),
            oControl->path_ResultsFolder + "GW2toChn.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_GW3toChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW3toChn.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGW3toChn(),
            oControl->path_ResultsFolder + "GW3toChn.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_SrftoChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SrftoChn.tab");
    oReport->ReportTimeSeries(oBasin->getFluxSrftoChn(),
			      oControl->path_ResultsFolder + "SrftoChn.tab",
			      oControl->current_ts_count);
  }

  if(oControl->RepTs_Infilt){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Infilt.tab");
    oReport->ReportTimeSeries(oBasin->getFluxInfilt(),
			      oControl->path_ResultsFolder + "Infilt.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_PercolL2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "PercolL2.tab");
    oReport->ReportTimeSeries(oBasin->getFluxPercolL2(),
			      oControl->path_ResultsFolder + "PercolL2.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_PercolL3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "PercolL3.tab");
    oReport->ReportTimeSeries(oBasin->getFluxPercolL3(),
			      oControl->path_ResultsFolder + "PercolL3.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Recharge){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Recharge.tab");
    oReport->ReportTimeSeries(oBasin->getFluxRecharge(),
			      oControl->path_ResultsFolder + "Recharge.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Leakage){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Leakage.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLeakage(),
			      oControl->path_ResultsFolder + "Leakage.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_Exfilt){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ReturnSrf.tab");
    oReport->ReportTimeSeries(oBasin->getFluxExfilt(),
			      oControl->path_ResultsFolder + "ReturnSrf.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_ReturnL1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ReturnL1.tab");
    oReport->ReportTimeSeries(oBasin->getFluxL2toL1(),
			      oControl->path_ResultsFolder + "ReturnL1.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_ReturnL2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ReturnL2.tab");
    oReport->ReportTimeSeries(oBasin->getFluxL3toL2(),
			      oControl->path_ResultsFolder + "ReturnL2.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_LattoChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ChnLatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoChn(),
			      oControl->path_ResultsFolder + "ChnLatI.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_LattoSrf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SrfLatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoSrf(),
			      oControl->path_ResultsFolder + "SrfLatI.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_LattoGW1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW1LatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoGW1(),
			      oControl->path_ResultsFolder + "GW1LatI.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_LattoGW2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW2LatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoGW2(),
			      oControl->path_ResultsFolder + "GW2LatI.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_LattoGW3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW3LatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoGW3(),
			      oControl->path_ResultsFolder + "GW3LatI.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_ChntoLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ChnLatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxChntoLat(),
            oControl->path_ResultsFolder + "ChnLatO.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_SrftoLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SrfLatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxSrftoLat(),
			      oControl->path_ResultsFolder + "SrfLatO.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_GW1toLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW1LatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGW1toLat(),
			      oControl->path_ResultsFolder + "GW1LatO.tab",
			      oControl->current_ts_count);
  }
  if(oControl->RepTs_GW2toLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW2LatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGW2toLat(),
            oControl->path_ResultsFolder + "GW2LatO.tab",
            oControl->current_ts_count);
  }
  if(oControl->RepTs_GW3toLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GW3LatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGW3toLat(),
            oControl->path_ResultsFolder + "GW3LatO.tab",
            oControl->current_ts_count);
  }

  // Tracking time series ------------------------------------

  if(oControl->sw_trck){

    // two-pore domain
    if(oControl->sw_TPD && oControl->RepTs_Moist_MW1){
      if(oControl->GetTimeStep() <= oControl->report_times)
  	   oReport->RenameFile(oControl->path_ResultsFolder + "SWC_MW1.tab");
        oReport->ReportTimeSeries(oBasin->getMoistureMW1(),
  				oControl->path_ResultsFolder + "SWC_MW1.tab",
  				oControl->current_ts_count);
    }
    if(oControl->sw_TPD && oControl->RepTs_Moist_MW2){
      if(oControl->GetTimeStep() <= oControl->report_times)
  	   oReport->RenameFile(oControl->path_ResultsFolder + "SWC_MW2.tab");
        oReport->ReportTimeSeries(oBasin->getMoistureMW2(),
  				oControl->path_ResultsFolder + "SWC_MW2.tab",
  				oControl->current_ts_count);
    }
    if(oControl->sw_TPD && oControl->RepTs_Frac_MW1){
      if(oControl->GetTimeStep() <= oControl->report_times)
  	   oReport->RenameFile(oControl->path_ResultsFolder + "fracMW_L1.tab");
        oReport->ReportTimeSeries(oBasin->getFracMW1(),
  				oControl->path_ResultsFolder + "fracMW_L1.tab",
  				oControl->current_ts_count);
    }
    if(oControl->sw_TPD && oControl->RepTs_Frac_MW2){
      if(oControl->GetTimeStep() <= oControl->report_times)
  	   oReport->RenameFile(oControl->path_ResultsFolder + "fracMW_L2.tab");
        oReport->ReportTimeSeries(oBasin->getFracMW2(),
  				oControl->path_ResultsFolder + "fracMW_L2.tab",
  				oControl->current_ts_count);
    }
    if(oControl->sw_TPD && oControl->RepTs_Frac_MW12){
      if(oControl->GetTimeStep() <= oControl->report_times)
  	   oReport->RenameFile(oControl->path_ResultsFolder + "fracMW_Up.tab");
      oReport->ReportTimeSeries(oBasin->getFracMW12(),
  				oControl->path_ResultsFolder + "fracMW_Up.tab",
  				oControl->current_ts_count);
    }

    // Tracers contents

    int rep_n = 0 ;

    for (unsigned int k = 0; k < oTracking->getNumTracers(); k++){

      nameTrc = oTracking->getTracerList()[k] ;

      // If fraction activated with the turbulent factor from Mathie and Bariac, possible to report it
      if(rep_n == 0 and (nameTrc == "2H" or nameTrc == "18O") and oControl->sw_frac) {
        rep_n = 1 ;
        if(oControl->GetTimeStep() <= oControl->report_times)
          oReport->RenameFile(oControl->path_ResultsFolder + "IsoFractionation_TurbulentFactor.tab");
        oReport->ReportTimeSeries(oTracking->getTurbulentFactor(),
          oControl->path_ResultsFolder + "IsoFractionation_TurbulentFactor.tab",
          oControl->current_ts_count);
        
      }

      // In some cases, used actual metric name for these tracers
      if(nameTrc == "2H")
        nameTrc = "d2H" ;
      if(nameTrc == "18O")
        nameTrc = "d18O" ;
      if(nameTrc == "Cl")
        nameTrc = "cCl" ;

      // precip: case by case, for physical tracers
      if(oControl->RepTs_Trc_precip[k]){
        if(oControl->GetTimeStep() <= oControl->report_times)
          oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_precip.tab");
        if(nameTrc == "d2H")
          oReport->ReportTimeSeries(oAtmosphere->getd2Hprecip(),
            oControl->path_ResultsFolder+"d2H_precip.tab", oControl->current_ts_count);
        if(nameTrc == "d18O")
          oReport->ReportTimeSeries(oAtmosphere->getd18Oprecip(),
            oControl->path_ResultsFolder+"d18O_precip.tab", oControl->current_ts_count);
        if(nameTrc == "cCl")
          oReport->ReportTimeSeries(oAtmosphere->getcClprecip(),
            oControl->path_ResultsFolder+"cCl_precip.tab", oControl->current_ts_count);
      }

      // irrig: case by case, for physical tracers
      if(oControl->sw_irrig){
	if(oControl->RepTs_Trc_irrig[k]){
	  if(oControl->GetTimeStep() <= oControl->report_times)
	    oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_irrig.tab");
	  if(nameTrc == "d2H")
	    oReport->ReportTimeSeries(oAtmosphere->getd2Hirrig(),
				      oControl->path_ResultsFolder+"d2H_irrig.tab", oControl->current_ts_count);
	  if(nameTrc == "d18O")
	    oReport->ReportTimeSeries(oAtmosphere->getd18Oirrig(),
				      oControl->path_ResultsFolder+"d18O_irrig.tab", oControl->current_ts_count);
	  if(nameTrc == "cCl")
	    oReport->ReportTimeSeries(oAtmosphere->getcClirrig(),
				      oControl->path_ResultsFolder+"cCl_irrig.tab", oControl->current_ts_count);
	}
      }

      // ambient air moisture (only happens for d2H and d18O, in practice)
      if(oControl->RepTs_Trc_air[k]){
        if(oControl->GetTimeStep() <= oControl->report_times)
          oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_air.tab");
        oReport->ReportTimeSeries(oTracking->getairTracers(k),
            oControl->path_ResultsFolder+nameTrc+"_air.tab", oControl->current_ts_count);
      }

  //-----------------------------------------------------------------------------

    if(oControl->RepTs_Trc_canopy_sum[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_canopy.tab");
      oReport->ReportTimeSeries(oTracking->getcanopyTracers_sum(k),
				oControl->path_ResultsFolder + nameTrc+"_canopy.tab",
				oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_snowpack[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_snowpack.tab");
      oReport->ReportTimeSeries(oTracking->getsnowpackTracers(k),
				oControl->path_ResultsFolder + nameTrc+"_snowpack.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Trc_snowmelt[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
  oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_snowmelt.tab");
      oReport->ReportTimeSeries(oTracking->getsnowmeltTracers(k),
        oControl->path_ResultsFolder + nameTrc+"_snowmelt.tab",
        oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_ponding[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_ponding.tab");
      oReport->ReportTimeSeries(oTracking->getpondingTracers(k),
				oControl->path_ResultsFolder + nameTrc+"_ponding.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Trc_channel[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
  oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_channel.tab");
      oReport->ReportTimeSeries(oTracking->getchannelTracers(k),
        oControl->path_ResultsFolder + nameTrc+"_channel.tab",
        oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_infilt[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
  oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_infilt.tab");
      oReport->ReportTimeSeries(oTracking->getinfiltTracers(k),
        oControl->path_ResultsFolder + nameTrc+"_infilt.tab",
        oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_soil1[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_soilL1.tab");
      oReport->ReportTimeSeries(oTracking->getsoilTracersL1(k),
				oControl->path_ResultsFolder + nameTrc+"_soilL1.tab",
				oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_soil2[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_soilL2.tab");
      oReport->ReportTimeSeries(oTracking->getsoilTracersL2(k),
				oControl->path_ResultsFolder + nameTrc+"_soilL2.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Trc_soilUp[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_soilUp.tab");
      oReport->ReportTimeSeries(oTracking->getsoilTracersL1L2(k),
				oControl->path_ResultsFolder + nameTrc+"_soilUp.tab",
				oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_soil3[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_soilL3.tab");
      oReport->ReportTimeSeries(oTracking->getsoilTracersL3(k),
				oControl->path_ResultsFolder + nameTrc+"_soilL3.tab",
				oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_soilAv[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_soilAv.tab");
      oReport->ReportTimeSeries(oTracking->getsoilTracersAv(k),
				oControl->path_ResultsFolder + nameTrc+"_soilAv.tab",
				oControl->current_ts_count);
    }

    if(oControl->RepTs_Trc_GWall[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_groundwater.tab");
      oReport->ReportTimeSeries(oTracking->getGWallTracers(k),
				oControl->path_ResultsFolder + nameTrc+"_groundwater.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Trc_GWtop[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
  oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_watertable.tab");
      oReport->ReportTimeSeries(oTracking->getGWtopTracers(k),
        oControl->path_ResultsFolder + nameTrc+"_watertable.tab",
        oControl->current_ts_count);
    }
    if(oControl->RepTs_Trc_evapS_sum[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_evapS.tab");
      oReport->ReportTimeSeries(oTracking->getevapSTracers_sum(k),
				oControl->path_ResultsFolder + nameTrc+"_evapS.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Trc_evapI_sum[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_evapI.tab");
      oReport->ReportTimeSeries(oTracking->getevapITracers_sum(k),
				oControl->path_ResultsFolder + nameTrc+"_evapI.tab",
				oControl->current_ts_count);
    }
    if(oControl->RepTs_Trc_evapT_sum[k]){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_evapT.tab");
      oReport->ReportTimeSeries(oTracking->getevapTTracers_sum(k),
				oControl->path_ResultsFolder + nameTrc+"_evapT.tab",
				oControl->current_ts_count);
    }

    if(oControl->sw_TPD && oControl->RepTs_Trc_MW1[k]){
	    if(oControl->GetTimeStep() <= oControl->report_times)
	    oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_MW1.tab");
	oReport->ReportTimeSeries(oTracking->getsoilTracersMW1(k),
				  oControl->path_ResultsFolder + nameTrc+"_MW1.tab",
				  oControl->current_ts_count);
      }
      if(oControl->sw_TPD && oControl->RepTs_Trc_MW2[k]){
	if(oControl->GetTimeStep() <= oControl->report_times)
	  oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_MW2.tab");
	oReport->ReportTimeSeries(oTracking->getsoilTracersMW2(k),
				  oControl->path_ResultsFolder + nameTrc+"_MW2.tab",
				  oControl->current_ts_count);
      }
      if(oControl->sw_TPD && oControl->RepTs_Trc_TB1[k]){
	if(oControl->GetTimeStep() <= oControl->report_times)
	  oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_TB1.tab");
	oReport->ReportTimeSeries(oTracking->getsoilTracersTB1(k),
				  oControl->path_ResultsFolder + nameTrc+"_TB1.tab",
				  oControl->current_ts_count);
      }
      if(oControl->sw_TPD && oControl->RepTs_Trc_TB2[k]){
	if(oControl->GetTimeStep() <= oControl->report_times)
	  oReport->RenameFile(oControl->path_ResultsFolder + nameTrc+"_TB2.tab");
	oReport->ReportTimeSeries(oTracking->getsoilTracersMW2(k),
				  oControl->path_ResultsFolder + nameTrc+"_TB2.tab",
				  oControl->current_ts_count);
      }
    }

  }

  for (int i = 0; i < oControl->NumSpecs; i++) {
    stringstream name;

    if(oControl->RepTs_Veget_frac) {
      name << oControl->path_ResultsFolder << "p_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getVegetFrac(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Stem_Density) {
      name << oControl->path_ResultsFolder << "num_of_tress_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getStemDensity(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_RootFrac1Species) {
      name << oControl->path_ResultsFolder << "RootFrac.L1_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getRootFrac1(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->RepTs_RootFrac2Species) {
      name << oControl->path_ResultsFolder << "RootFrac.L2_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getRootFrac2(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Leaf_Area_Index) {
      name << oControl->path_ResultsFolder << "lai_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getLAI(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Canopy_Conductance) {
      name << oControl->path_ResultsFolder << "CanopyConduct_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyCond(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_GPP) {
      name << oControl->path_ResultsFolder << "GPP_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getGPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_NPP) {
      name << oControl->path_ResultsFolder << "NPP_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getNPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Basal_Area) {
      name << oControl->path_ResultsFolder << "BasalArea_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getBasalArea(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Tree_Height) {
      name << oControl->path_ResultsFolder << "TreeHeight_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getTreeHeight(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Root_Mass) {
      name << oControl->path_ResultsFolder << "RootMass_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getRootMass(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Canopy_Temp) {
      name << oControl->path_ResultsFolder << "CanopyTemp_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyTemp(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Canopy_NetR) {
      name << oControl->path_ResultsFolder << "NetRadC_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyNetRad(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Canopy_LE_E) {
      name << oControl->path_ResultsFolder << "CanopyLatHeatEi_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyLatHeatE(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->RepTs_Canopy_LE_T) {
      name << oControl->path_ResultsFolder << "CanopyLatHeatTr_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyLatHeatT(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Canopy_Sens_Heat) {
      name << oControl->path_ResultsFolder << "CanopySensHeat_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopySensHeat(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_Canopy_Water_Stor) {
      name << oControl->path_ResultsFolder << "CanopyWaterStor_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyWaterStor(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if(oControl->RepTs_ETspecies) {
      name << oControl->path_ResultsFolder << "ETc_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getETspecies(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->RepTs_Transpiration) {
      name << oControl->path_ResultsFolder << "EvapT_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getTranspiration(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->RepTs_Einterception) {
      name << oControl->path_ResultsFolder << "EvapI_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getEinterception(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if(oControl->RepTs_Esoil) {
      name << oControl->path_ResultsFolder << "EvapS_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getEsoil(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    // Tracers contents
    if(oControl->sw_trck){

      for (unsigned int k = 0; k < oTracking->getNumTracers(); k++){

        nameTrc = oTracking->getTracerList()[k] ;

        // In some cases, used actual metric name for these tracers
        if(nameTrc == "2H")
          nameTrc = "d2H" ;
        if(nameTrc == "18O")
          nameTrc = "d18O" ;
        if(nameTrc == "Cl")
          nameTrc = "cCl" ;

        if(oControl->RepTs_Trc_canopy[k]) {
  	       name << oControl->path_ResultsFolder << nameTrc+"canopy_" << i << ".tab";
  	       if(oControl->GetTimeStep() <= oControl->report_times)
  	         oReport->RenameFile(name.str());
  	       oReport->ReportTimeSeries(oBasin->getcanopyTracers(i, k),
              name.str() , oControl->current_ts_count);
  	       name.str("");
        }

        if(oControl->RepTs_Trc_evapS[k]) {
  	      name << oControl->path_ResultsFolder << nameTrc+"evapS_" << i << ".tab";
  	      if(oControl->GetTimeStep() <= oControl->report_times)
  	       oReport->RenameFile(name.str());
  	      oReport->ReportTimeSeries(oBasin->getevapSTracers(i, k),
            name.str() , oControl->current_ts_count);
  	      name.str("");
        }

        if(oControl->RepTs_Trc_evapI[k]) {
  	      name << oControl->path_ResultsFolder << nameTrc+"evapI_" << i << ".tab";
  	      if(oControl->GetTimeStep() <= oControl->report_times)
  	       oReport->RenameFile(name.str());
  	      oReport->ReportTimeSeries(oBasin->getevapITracers(i, k),
            name.str() , oControl->current_ts_count);
  	      name.str("");
        }

        if(oControl->RepTs_Trc_evapT[k]) {
  	      name << oControl->path_ResultsFolder << nameTrc+"evapT_" << i << ".tab";
  	      if(oControl->GetTimeStep() <= oControl->report_times)
  	       oReport->RenameFile(name.str());
  	      oReport->ReportTimeSeries(oBasin->getevapTTracers(i, k),
            name.str() , oControl->current_ts_count);
  	      name.str("");
        }
      } // end loop tracers
    } // end if trck

  } // end loop species

  return EXIT_SUCCESS;
}
