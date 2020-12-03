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

int Report2Maps(){

  if(oControl->Rep_Long_Rad_Down)
    WriteMapSeries(oAtmosphere->getIncomingLongWave(), "Ldown", oControl->current_ts_count);
  if(oControl->Rep_Short_Rad_Down)
    WriteMapSeries(oAtmosphere->getIncomingShortWave(), "Sdown", oControl->current_ts_count);
  if(oControl->Rep_Precip)
    WriteMapSeries(oAtmosphere->getPrecipitation(), "Pp", oControl->current_ts_count);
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
    if (oControl->Rep_RootZone_in_L1) 
      WriteMap(oBasin->getProotzoneL1(), "RootZone_kL1");
    if (oControl->Rep_RootZone_in_L2)
      WriteMap(oBasin->getProotzoneL2(), "RootZone_kL2");
    if (oControl->Rep_RootZone_in_L3)
      WriteMap(oBasin->getProotzoneL3(), "RootZone_kL3");
    
    // If exponential porosity profile, give field capacity for each.
    // Else, it's the same across the profile
    if(oControl->toggle_Poros>0){
      if (oControl->Rep_Field_Capacity_L1) 
	WriteMap(oBasin->getFieldCapacityL1(), "FCap1");
      if (oControl->Rep_Field_Capacity_L2)
	WriteMap(oBasin->getFieldCapacityL2(), "FCap2");
      if (oControl->Rep_Field_Capacity_L3)
	WriteMap(oBasin->getFieldCapacityL3(), "FCap3");
    } else
      if (oControl->Rep_Field_Capacity_L1 or oControl->Rep_Field_Capacity_L2 or
	  oControl->Rep_Field_Capacity_L3)
	WriteMap(oBasin->getFieldCapacityL1(), "FCap");
  }
  
  if (oControl->Rep_Canopy_Water_Stor_sum)
    WriteMapSeries(oBasin->getCanopyStorage(), "Cs", oControl->current_ts_count);
  if (oControl->Rep_SWE)
    WriteMapSeries(oBasin->getSnowWaterEquiv(), "SWE", oControl->current_ts_count);
  if (oControl->Rep_Infilt_Cap)
    WriteMapSeries(oBasin->getInfiltCap(), "If", oControl->current_ts_count);
  if (oControl->Rep_Streamflow)
    WriteMapSeries(oBasin->getStreamflow(), "Q", oControl->current_ts_count);
  if (oControl->Rep_Saturation_Area)
    WriteMapSeries(oBasin->getSatArea(), "SatArea_", oControl->current_ts_count);
  if (oControl->Rep_Ponding)
    WriteMapSeries(oBasin->getPondingWater(), "Ponding_", oControl->current_ts_count);
  if (oControl->Rep_Soil_Water_Content_Average)
    WriteMapSeries(oBasin->getSoilMoist_av(), "SWCav", oControl->current_ts_count);
  if (oControl->Rep_Soil_Water_Content_12)
    WriteMapSeries(oBasin->getSoilMoist_12(), "SWCup", oControl->current_ts_count);
  if (oControl->Rep_Soil_Water_Content_L1)
    WriteMapSeries(oBasin->getSoilMoist1(), "SWC1_", oControl->current_ts_count);
  if (oControl->Rep_Soil_Water_Content_L2)
    WriteMapSeries(oBasin->getSoilMoist2(), "SWC2_", oControl->current_ts_count);
  if (oControl->Rep_Soil_Water_Content_L3)
    WriteMapSeries(oBasin->getSoilMoist3(), "SWC3_", oControl->current_ts_count);
  if (oControl->Rep_WaterTableDepth)
    WriteMapSeries(oBasin->getWaterTableDepth(*oControl), "WTD_", oControl->current_ts_count);
  if (oControl->Rep_Soil_Sat_Deficit)
    WriteMapSeries(oBasin->getSaturationDeficit(), "SatDef", oControl->current_ts_count);
  if (oControl->Rep_GWater)
    WriteMapSeries(oBasin->getGrndWater(), "GW", oControl->current_ts_count);
  if (oControl->Rep_Net_Rad_srf)
    WriteMapSeries(oBasin->getNetRad_srf(), "NRs", oControl->current_ts_count);
  if (oControl->Rep_Net_Rad_veg)
    WriteMapSeries(oBasin->getNetRad_veg(), "NRv", oControl->current_ts_count);
  if (oControl->Rep_Net_Rad_tot)
    WriteMapSeries(oBasin->getNetRad_tot(), "NRt", oControl->current_ts_count);
  if (oControl->Rep_Latent_Heat_srf)
    WriteMapSeries(oBasin->getLatheat_srf(), "LatHs", oControl->current_ts_count);
  if (oControl->Rep_Latent_Heat_veg)
    WriteMapSeries(oBasin->getLatheat_veg(), "LatHv", oControl->current_ts_count);
  if (oControl->Rep_Latent_Heat_tot)
    WriteMapSeries(oBasin->getLatheat_tot(), "LatHt", oControl->current_ts_count);
  if (oControl->Rep_Sens_Heat_srf)
    WriteMapSeries(oBasin->getSensHeat_srf(), "SenHs", oControl->current_ts_count);
  if (oControl->Rep_Sens_Heat_veg)
    WriteMapSeries(oBasin->getSensHeat_veg(), "SenHv", oControl->current_ts_count);
  if (oControl->Rep_Sens_Heat_tot)
    WriteMapSeries(oBasin->getSensHeat_tot(), "SenHt", oControl->current_ts_count);
  if (oControl->Rep_Grnd_Heat)
    WriteMapSeries(oBasin->getGrndHeat(), "GrndH", oControl->current_ts_count);
  if (oControl->Rep_Snow_Heat)
    WriteMapSeries(oBasin->getSnwHeat(), "SnowH", oControl->current_ts_count);
  if (oControl->Rep_Soil_Temperature)
    WriteMapSeries(oBasin->getSoilTemp(), "Ts", oControl->current_ts_count);
  if (oControl->Rep_Skin_Temperature)
    WriteMapSeries(oBasin->getSkinTemp(), "Tskin", oControl->current_ts_count);

  if (oControl->Rep_Total_ET)
    WriteMapSeries(oBasin->getEvaporation(), "Evap", oControl->current_ts_count);
  if (oControl->Rep_Transpiration_sum)
    WriteMapSeries(oBasin->getTranspiration_all(), "EvapT", oControl->current_ts_count);
  if (oControl->Rep_Transpi_sum_L1)
    WriteMapSeries(oBasin->getFluxTranspiL1(), "EvTL1", oControl->current_ts_count);
  if (oControl->Rep_Transpi_sum_L2)
    WriteMapSeries(oBasin->getFluxTranspiL2(), "EvTL2", oControl->current_ts_count);
  if (oControl->Rep_Transpi_sum_L3)
    WriteMapSeries(oBasin->getFluxTranspiL3(), "EvTL3", oControl->current_ts_count);
  if (oControl->Rep_Einterception_sum)
    WriteMapSeries(oBasin->getEvaporationI_all(), "EvapI", oControl->current_ts_count);
  if (oControl->Rep_Esoil_sum)
    WriteMapSeries(oBasin->getEvaporationS_all(), "EvapS", oControl->current_ts_count);
 
  // Internal vertical fluxes
  if (oControl->Rep_GWtoChn)
    WriteMapSeries(oBasin->getFluxGWtoChn(), "GWChn", oControl->current_ts_count);
  if (oControl->Rep_SrftoChn)
    WriteMapSeries(oBasin->getFluxSrftoChn(), "SrfChn", oControl->current_ts_count);
  if (oControl->Rep_Infilt)
    WriteMapSeries(oBasin->getFluxInfilt(), "Inf", oControl->current_ts_count);
  if (oControl->Rep_Exfilt)
    WriteMapSeries(oBasin->getFluxExfilt(), "RSrf", oControl->current_ts_count);
  if (oControl->Rep_PercolL2)
    WriteMapSeries(oBasin->getFluxPercolL2(), "PrcL2", oControl->current_ts_count);
  if (oControl->Rep_ReturnL1)
    WriteMapSeries(oBasin->getFluxL2toL1(), "RL1", oControl->current_ts_count);
  if (oControl->Rep_PercolL3)
    WriteMapSeries(oBasin->getFluxPercolL3(), "PrcL3", oControl->current_ts_count);
  if (oControl->Rep_Recharge)
    WriteMapSeries(oBasin->getFluxRecharge(), "Rchg", oControl->current_ts_count);
  if (oControl->Rep_Leakage)
    WriteMapSeries(oBasin->getFluxLeakage(), "Leak", oControl->current_ts_count);
  if (oControl->Rep_ReturnL2)
    WriteMapSeries(oBasin->getFluxL3toL2(), "RL2", oControl->current_ts_count);
  // Internal lateral fluxes
  if (oControl->Rep_LattoSrf)
    WriteMapSeries(oBasin->getFluxLattoSrf(), "LSrfi", oControl->current_ts_count);
  if (oControl->Rep_LattoChn)
    WriteMapSeries(oBasin->getFluxLattoChn(), "LChni", oControl->current_ts_count);
  if (oControl->Rep_LattoGW)
    WriteMapSeries(oBasin->getFluxLattoGW(), "LGWi", oControl->current_ts_count);
  if (oControl->Rep_ChntoLat)
    WriteMapSeries(oBasin->getFluxChntoLat(), "LChno", oControl->current_ts_count);
  if (oControl->Rep_SrftoLat)
    WriteMapSeries(oBasin->getFluxSrftoLat(), "LSrfo", oControl->current_ts_count);
  if (oControl->Rep_GWtoLat)
    WriteMapSeries(oBasin->getFluxGWtoLat(), "LGWo", oControl->current_ts_count);
  // Cumulative values
  if (oControl->Rep_GWtoChnacc)
    WriteMapSeries(oBasin->getAccGWtoChn(), "GWChnA", oControl->current_ts_count);
  if (oControl->Rep_SrftoChnacc)
    WriteMapSeries(oBasin->getAccSrftoChn(), "SrfChnA", oControl->current_ts_count);
  if (oControl->Rep_Infiltacc)
    WriteMapSeries(oBasin->getAccInfilt(), "InfA", oControl->current_ts_count);
  if (oControl->Rep_Exfiltacc)
    WriteMapSeries(oBasin->getAccExfilt(), "RSrfA", oControl->current_ts_count);
  if (oControl->Rep_PercolL2acc)
    WriteMapSeries(oBasin->getAccPercolL2(), "PrcL2A", oControl->current_ts_count);
  if (oControl->Rep_ReturnL1acc)
    WriteMapSeries(oBasin->getAccL2toL1(), "RL1A", oControl->current_ts_count);
  if (oControl->Rep_PercolL3acc)
    WriteMapSeries(oBasin->getAccPercolL3(), "PrcL3A", oControl->current_ts_count);
  if (oControl->Rep_Rechargeacc)
    WriteMapSeries(oBasin->getAccRecharge(), "RchgA", oControl->current_ts_count);
  if (oControl->Rep_Leakageacc)
    WriteMapSeries(oBasin->getAccLeakage(), "LeakA", oControl->current_ts_count);
  if (oControl->Rep_ReturnL2acc)
    WriteMapSeries(oBasin->getAccL3toL2(), "RL2A", oControl->current_ts_count);
  if (oControl->Rep_EvaporationSacc)
    WriteMapSeries(oBasin->getAccEvaporationS(), "EsA", oControl->current_ts_count);
  if (oControl->Rep_TranspiL1acc)
    WriteMapSeries(oBasin->getAccTranspiL1(), "TrpL1A", oControl->current_ts_count);
  if (oControl->Rep_TranspiL2acc)
    WriteMapSeries(oBasin->getAccTranspiL2(), "TrpL2A", oControl->current_ts_count);
if (oControl->Rep_TranspiL3acc)
    WriteMapSeries(oBasin->getAccTranspiL3(), "TrpL3A", oControl->current_ts_count);
  if (oControl->Rep_LattoSrfacc)
    WriteMapSeries(oBasin->getAccLattoSrf(), "LSrfiA", oControl->current_ts_count);
  if (oControl->Rep_LattoChnacc)
    WriteMapSeries(oBasin->getAccLattoChn(), "LChniA", oControl->current_ts_count);
  if (oControl->Rep_LattoGWacc)
    WriteMapSeries(oBasin->getAccLattoGW(), "LGWiA", oControl->current_ts_count);
  if (oControl->Rep_SrftoLatacc)
    WriteMapSeries(oBasin->getAccSrftoLat(), "LSrfoA", oControl->current_ts_count);
  if (oControl->Rep_GWtoLatacc)
    WriteMapSeries(oBasin->getAccGWtoLat(), "LGWoA", oControl->current_ts_count);
  if (oControl->Rep_ChntoLatacc)
    WriteMapSeries(oBasin->getAccChntoLat(), "LChnoA", oControl->current_ts_count);

  for (int i = 0; i < oControl->NumSpecs; i++) {
    stringstream name;

    if (oControl->Rep_Veget_frac) {
      name << "p" << i << "_";
      //WriteMapSeries(oBasin->getVegetFrac(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getVegetFrac(i), name.str());
      name.str("");
    }

    if (oControl->Rep_Stem_Density) {
      name << "ntr" << i << "_";
      //WriteMapSeries(oBasin->getStemDensity(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getStemDensity(i), name.str());
      name.str("");
    }

    if (oControl->Rep_RootFrac1Species) {
      name << "L1Ro" << i << "_";
      //WriteMapSeries(oBasin->getRootFrac1(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getRootFrac1(i), name.str());
      name.str("");
    }
    if (oControl->Rep_RootFrac2Species) {
      name << "L2Ro" << i << "_";
      //WriteMapSeries(oBasin->getRootFrac2(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getRootFrac2(i), name.str());
      name.str("");
    }

    if (oControl->Rep_Leaf_Area_Index) {
      name << "lai" << i << "_";
      WriteMapSeries(oBasin->getLAI(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Stand_Age) {
      name << "age" << i << "_";
      WriteMapSeries(oBasin->getStandAge(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Canopy_Conductance) {
      name << "gc" << i << "_";
      WriteMapSeries(oBasin->getCanopyCond(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_GPP) {
      name << "gpp" << i << "_";
      WriteMapSeries(oBasin->getGPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_NPP) {
      name << "npp" << i << "_";
      WriteMapSeries(oBasin->getNPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Basal_Area) {
      name << "bas" << i << "_";
      WriteMapSeries(oBasin->getBasalArea(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Tree_Height) {
      name << "hgt" << i << "_";
      //WriteMapSeries(oBasin->getTreeHeight(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getTreeHeight(i), name.str());
      name.str("");
    }

    if (oControl->Rep_Root_Mass) {
      name << "root" << i << "_";
      //WriteMapSeries(oBasin->getRootMass(i), name.str() , oControl->current_ts_count);
      WriteMap(oBasin->getRootMass(i), name.str());
      name.str("");
    }

    if (oControl->Rep_Canopy_Temp) {
      name << "Tc" << i << "_";
      WriteMapSeries(oBasin->getCanopyTemp(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Canopy_NetR) {
      name << "NRc" << i << "_";
      WriteMapSeries(oBasin->getCanopyNetRad(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Canopy_LE_E) {
      name << "LEEi" << i << "_";
      WriteMapSeries(oBasin->getCanopyLatHeatE(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->Rep_Canopy_LE_T) {
      name << "LETr" << i << "_";
      WriteMapSeries(oBasin->getCanopyLatHeatT(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Canopy_Sens_Heat) {
      name << "Hc" << i << "_";
      WriteMapSeries(oBasin->getCanopySensHeat(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_Canopy_Water_Stor) {
      name << "Cs" << i << "_";
      WriteMapSeries(oBasin->getCanopyWaterStor(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->Rep_ETspecies) {
      name << "ETc" << i << "_";
      WriteMapSeries(oBasin->getETspecies(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->Rep_Transpiration) {
      name << "Tr" << i << "_";
      WriteMapSeries(oBasin->getTranspiration(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->Rep_Einterception) {
      name << "Ei" << i << "_";
      WriteMapSeries(oBasin->getEinterception(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->Rep_Esoil) {
      name << "Es" << i << "_";
      WriteMapSeries(oBasin->getEsoil(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

  }

  return EXIT_SUCCESS;
}
////////////////////////////////////////Time series output section/////////////////////////////////////////

int Report2Ts(){
  
  if(oControl->RepTs_OutletDischarge){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "OutletDisch.tab");
    oReport->ReportVectCells(oBasin->getDailyOvlndOutput(),
			     oControl->path_ResultsFolder + "OutletDisch.tab",
			     oControl->current_ts_count);
  }

  if (oControl->RepTs_Long_Rad_Down){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Ldown.tab");
    oReport->ReportTimeSeries(oAtmosphere->getIncomingLongWave(),
			      oControl->path_ResultsFolder + "Ldown.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Short_Rad_Down){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Sdown.tab");
    oReport->ReportTimeSeries(oAtmosphere->getIncomingShortWave(),
			      oControl->path_ResultsFolder + "Sdown.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Precip){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Precip.tab");
    oReport->ReportTimeSeries(oAtmosphere->getPrecipitation(),
			      oControl->path_ResultsFolder + "Precip.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Rel_Humidity){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "RelHumid.tab");
    oReport->ReportTimeSeries(oAtmosphere->getRelativeHumidty(),
			      oControl->path_ResultsFolder + "RelHumid.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Wind_Speed){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WindSpeed.tab");
    oReport->ReportTimeSeries(oAtmosphere->getWindSpeed(),
			      oControl->path_ResultsFolder + "WindSpeed.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_AvgAir_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "AvgTemp.tab");
    oReport->ReportTimeSeries(oAtmosphere->getTemperature(),
			      oControl->path_ResultsFolder + "AvgTemp.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_MinAir_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "MinTemp.tab");
    oReport->ReportTimeSeries(oAtmosphere->getMinTemperature(),
			      oControl->path_ResultsFolder + "MinTemp.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_MaxAir_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "MaxTemp.tab");
    oReport->ReportTimeSeries(oAtmosphere->getMaxTemperature(),
			      oControl->path_ResultsFolder + "MaxTemp.tab",
			      oControl->current_ts_count);
  }

  // If exponential porosity profile, give field capacity for each.
  // Else, it's the same across the profile
  if(oControl->toggle_Poros>0){
    if (oControl->RepTs_Field_Capacity_L1){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCapL1.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL1(),
				oControl->path_ResultsFolder + "FieldCapL1.tab",
				oControl->current_ts_count);
    }
    if (oControl->RepTs_Field_Capacity_L2){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCapL2.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL2(),
				oControl->path_ResultsFolder + "FieldCapL2.tab",
				oControl->current_ts_count);
    }
    if (oControl->RepTs_Field_Capacity_L3){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCapL3.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL3(),
				oControl->path_ResultsFolder + "FieldCapL3.tab",
				oControl->current_ts_count);
    }
  } else
    if (oControl->RepTs_Field_Capacity_L1 or oControl->RepTs_Field_Capacity_L2 or
	oControl->RepTs_Field_Capacity_L3){
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(oControl->path_ResultsFolder + "FieldCap.tab");
      oReport->ReportTimeSeries(oBasin->getFieldCapacityL3(),
				oControl->path_ResultsFolder + "FieldCap.tab",
				oControl->current_ts_count);
    }

  
  if (oControl->RepTs_Canopy_Water_Stor_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "CanopyWaterSotr.tab");
    oReport->ReportTimeSeries(oBasin->getCanopyStorage(),
			      oControl->path_ResultsFolder + "CanopyWaterStor.tab",
			      oControl->current_ts_count);
  }


  if (oControl->RepTs_SWE){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SWE.tab");
    oReport->ReportTimeSeries(oBasin->getSnowWaterEquiv(),
			      oControl->path_ResultsFolder + "SWE.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Infilt_Cap){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "InfiltCap.tab");
    oReport->ReportTimeSeries(oBasin->getInfiltCap(),
			      oControl->path_ResultsFolder + "InfiltCap.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Streamflow){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Streamflow.tab");
    oReport->ReportTimeSeries(oBasin->getStreamflow(),
			      oControl->path_ResultsFolder + "Streamflow.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Ponding){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Ponding.tab");
    oReport->ReportTimeSeries(oBasin->getPondingWater(),
			      oControl->path_ResultsFolder + "Ponding.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Soil_Water_Content_Average){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureAv.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist_av(),
			      oControl->path_ResultsFolder + "SoilMoistureAv.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Soil_Water_Content_12){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureUp.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist_12(),
			      oControl->path_ResultsFolder + "SoilMoistureUp.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Soil_Water_Content_L1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureL1.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist1(),
			      oControl->path_ResultsFolder + "SoilMoistureL1.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Soil_Water_Content_L2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureL2.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist2(),
			      oControl->path_ResultsFolder + "SoilMoistureL2.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Soil_Water_Content_L3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilMoistureL3.tab");
    oReport->ReportTimeSeries(oBasin->getSoilMoist3(),
			      oControl->path_ResultsFolder + "SoilMoistureL3.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_WaterTableDepth){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "WaterTableDepth.tab");
    oReport->ReportTimeSeries(oBasin->getWaterTableDepth(*oControl),
			      oControl->path_ResultsFolder + "WaterTableDepth.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Soil_Sat_Deficit){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilSatDef.tab");
    oReport->ReportTimeSeries(oBasin->getSaturationDeficit(),
			      oControl->path_ResultsFolder + "SoilSatDef.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_GroundWater) {
    if (oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GroundWater.tab");
    oReport->ReportTimeSeries(oBasin->getGrndWater(),
			      oControl->path_ResultsFolder + "GroundWater.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Net_Rad_srf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "NetRad_srf.tab");
    oReport->ReportTimeSeries(oBasin->getNetRad_srf(),
			      oControl->path_ResultsFolder + "NetRad_srf.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Net_Rad_veg){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "NetRad_veg.tab");
    oReport->ReportTimeSeries(oBasin->getNetRad_veg(),
			      oControl->path_ResultsFolder + "NetRad_veg.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Net_Rad_tot){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "NetRad_tot.tab");
    oReport->ReportTimeSeries(oBasin->getNetRad_tot(),
			      oControl->path_ResultsFolder + "NetRad_tot.tab",
			      oControl->current_ts_count);
  }

  if (oControl->RepTs_Latent_Heat_srf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LatHeat_srf.tab");
    oReport->ReportTimeSeries(oBasin->getLatheat_srf(),
			      oControl->path_ResultsFolder + "LatHeat_srf.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Latent_Heat_veg){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LatHeat_veg.tab");
    oReport->ReportTimeSeries(oBasin->getLatheat_veg(),
			      oControl->path_ResultsFolder + "LatHeat_veg.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Latent_Heat_tot){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "LatHeat_tot.tab");
    oReport->ReportTimeSeries(oBasin->getLatheat_tot(),
			      oControl->path_ResultsFolder + "LatHeat_tot.tab",
			      oControl->current_ts_count);
  }

  if (oControl->RepTs_Sens_Heat_srf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SensHeat_srf.tab");
    oReport->ReportTimeSeries(oBasin->getSensHeat_srf(),
			      oControl->path_ResultsFolder + "SensHeat_srf.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Sens_Heat_veg){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SensHeat_veg.tab");
    oReport->ReportTimeSeries(oBasin->getSensHeat_veg(),
			      oControl->path_ResultsFolder + "SensHeat_veg.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Sens_Heat_tot){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SensHeat_tot.tab");
    oReport->ReportTimeSeries(oBasin->getSensHeat_tot(),
			      oControl->path_ResultsFolder + "SensHeat_tot.tab",
			      oControl->current_ts_count);
  }
  
  if (oControl->RepTs_Grnd_Heat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GrndHeat.tab");
    oReport->ReportTimeSeries(oBasin->getGrndHeat(),
			      oControl->path_ResultsFolder + "GrndHeat.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Snow_Heat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SnowHeat.tab");
    oReport->ReportTimeSeries(oBasin->getSnwHeat(),
			      oControl->path_ResultsFolder + "SnowHeat.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Soil_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SoilTemp.tab");
    oReport->ReportTimeSeries(oBasin->getSoilTemp(),
			      oControl->path_ResultsFolder + "SoilTemp.tab",
			      oControl->current_ts_count);
  }
	
  if (oControl->RepTs_Skin_Temperature){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SkinTemp.tab");
    oReport->ReportTimeSeries(oBasin->getSkinTemp(),
			      oControl->path_ResultsFolder + "SkinTemp.tab",
			      oControl->current_ts_count);
  }

  if (oControl->RepTs_Total_ET){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Evap.tab");
    oReport->ReportTimeSeries(oBasin->getEvaporation(),
			      oControl->path_ResultsFolder + "Evap.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Transpiration_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT.tab");
    oReport->ReportTimeSeries(oBasin->getTranspiration_all(),
			      oControl->path_ResultsFolder + "EvapT.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Transpi_sum_L1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT_L1.tab");
    oReport->ReportTimeSeries(oBasin->getFluxTranspiL1(),
			      oControl->path_ResultsFolder + "EvapT_L1.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Transpi_sum_L2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT_L2.tab");
    oReport->ReportTimeSeries(oBasin->getFluxTranspiL2(),
			      oControl->path_ResultsFolder + "EvapT_L2.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Transpi_sum_L3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapT_L3.tab");
    oReport->ReportTimeSeries(oBasin->getFluxTranspiL3(),
			      oControl->path_ResultsFolder + "EvapT_L3.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Einterception_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapI.tab");
    oReport->ReportTimeSeries(oBasin->getEvaporationI_all(),
			      oControl->path_ResultsFolder + "EvapI.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Esoil_sum){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "EvapS.tab");
    oReport->ReportTimeSeries(oBasin->getEvaporationS_all(),
			      oControl->path_ResultsFolder + "EvapS.tab",
			      oControl->current_ts_count);
  }

  // Some vertical - lateral fluxes
  if (oControl->RepTs_GWtoChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GWtoChn.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGWtoChn(),
			      oControl->path_ResultsFolder + "GWtoChn.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_SrftoChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SrftoChn.tab");
    oReport->ReportTimeSeries(oBasin->getFluxSrftoChn(),
			      oControl->path_ResultsFolder + "SrftoChn.tab",
			      oControl->current_ts_count);
  }	
  if (oControl->RepTs_Infilt){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Infilt.tab");
    oReport->ReportTimeSeries(oBasin->getFluxInfilt(),
			      oControl->path_ResultsFolder + "Infilt.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_PercolL2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "PercolL2.tab");
    oReport->ReportTimeSeries(oBasin->getFluxPercolL2(),
			      oControl->path_ResultsFolder + "PercolL2.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_PercolL3){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "PercolL3.tab");
    oReport->ReportTimeSeries(oBasin->getFluxPercolL3(),
			      oControl->path_ResultsFolder + "PercolL3.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Recharge){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Recharge.tab");
    oReport->ReportTimeSeries(oBasin->getFluxRecharge(),
			      oControl->path_ResultsFolder + "Recharge.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Leakage){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "Leakage.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLeakage(),
			      oControl->path_ResultsFolder + "Leakage.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_Exfilt){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ReturnSrf.tab");
    oReport->ReportTimeSeries(oBasin->getFluxExfilt(),
			      oControl->path_ResultsFolder + "ReturnSrf.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_ReturnL1){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ReturnL1.tab");
    oReport->ReportTimeSeries(oBasin->getFluxL2toL1(),
			      oControl->path_ResultsFolder + "ReturnL1.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_ReturnL2){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ReturnL2.tab");
    oReport->ReportTimeSeries(oBasin->getFluxL3toL2(),
			      oControl->path_ResultsFolder + "ReturnL2.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_LattoChn){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ChnLatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoChn(),
			      oControl->path_ResultsFolder + "ChnLatI.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_LattoSrf){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SrfLatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoSrf(),
			      oControl->path_ResultsFolder + "SrfLatI.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_LattoGW){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GWLatI.tab");
    oReport->ReportTimeSeries(oBasin->getFluxLattoGW(),
			      oControl->path_ResultsFolder + "GWLatI.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_ChntoLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "ChnLatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxChntoLat(),
            oControl->path_ResultsFolder + "ChnLatO.tab",
            oControl->current_ts_count);
  }
  if (oControl->RepTs_SrftoLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "SrfLatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxSrftoLat(),
			      oControl->path_ResultsFolder + "SrfLatO.tab",
			      oControl->current_ts_count);
  }
  if (oControl->RepTs_GWtoLat){
    if(oControl->GetTimeStep() <= oControl->report_times)
      oReport->RenameFile(oControl->path_ResultsFolder + "GWLatO.tab");
    oReport->ReportTimeSeries(oBasin->getFluxGWtoLat(),
			      oControl->path_ResultsFolder + "GWLatO.tab",
			      oControl->current_ts_count);
  }


  for (int i = 0; i < oControl->NumSpecs; i++) {
    stringstream name;

    if (oControl->RepTs_Veget_frac) {
      name << oControl->path_ResultsFolder << "p_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getVegetFrac(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Stem_Density) {
      name << oControl->path_ResultsFolder << "num_of_tress_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getStemDensity(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_RootFrac1Species) {
      name << oControl->path_ResultsFolder << "RootFrac.L1_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getRootFrac1(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->RepTs_RootFrac2Species) {
      name << oControl->path_ResultsFolder << "RootFrac.L2_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getRootFrac2(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Leaf_Area_Index) {
      name << oControl->path_ResultsFolder << "lai_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getLAI(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Canopy_Conductance) {
      name << oControl->path_ResultsFolder << "CanopyConduct_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyCond(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_GPP) {
      name << oControl->path_ResultsFolder << "GPP_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getGPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_NPP) {
      name << oControl->path_ResultsFolder << "NPP_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getNPP(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Basal_Area) {
      name << oControl->path_ResultsFolder << "BasalArea_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getBasalArea(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Tree_Height) {
      name << oControl->path_ResultsFolder << "ThreeHeight_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getTreeHeight(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Root_Mass) {
      name << oControl->path_ResultsFolder << "RootMass_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getRootMass(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Canopy_Temp) {
      name << oControl->path_ResultsFolder << "CanopyTemp_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyTemp(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Canopy_NetR) {
      name << oControl->path_ResultsFolder << "NetRadC_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyNetRad(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Canopy_LE_E) {
      name << oControl->path_ResultsFolder << "CanopyLatHeatEi_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyLatHeatE(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->RepTs_Canopy_LE_T) {
      name << oControl->path_ResultsFolder << "CanopyLatHeatTr_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyLatHeatT(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Canopy_Sens_Heat) {
      name << oControl->path_ResultsFolder << "CanopySensHeat_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopySensHeat(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_Canopy_Water_Stor) {
      name << oControl->path_ResultsFolder << "CanopyWaterStor_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getCanopyWaterStor(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

    if (oControl->RepTs_ETspecies) {
      name << oControl->path_ResultsFolder << "ETc_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getETspecies(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->RepTs_Transpiration) {
      name << oControl->path_ResultsFolder << "EvapT_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getTranspiration(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->RepTs_Einterception) {
      name << oControl->path_ResultsFolder << "EvapI_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getEinterception(i), name.str() , oControl->current_ts_count);
      name.str("");
    }
    if (oControl->RepTs_Esoil) {
      name << oControl->path_ResultsFolder << "EvapS_" << i << ".tab";
      if(oControl->GetTimeStep() <= oControl->report_times)
	oReport->RenameFile(name.str());
      oReport->ReportTimeSeries(oBasin->getEsoil(i), name.str() , oControl->current_ts_count);
      name.str("");
    }

  }
  return EXIT_SUCCESS;
}
