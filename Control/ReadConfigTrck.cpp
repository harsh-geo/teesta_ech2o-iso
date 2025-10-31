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
 * ReadConfigTrck.cpp
 *
 *  Created on: Feb 28, 2017
 *      Author: Sylvain Kuppel
 *
 *      Reads the configuration file for tracking (default name 'configTrck.ini')
 *      and places the file names and control data in the Control object
 */
#include <stdexcept>   // for exception, runtime_error, out_of_range
#include <iostream>
#include <sys/stat.h>
#include <stdlib.h>
#include "ConfigFile.h"
#include "InitConf.h"
using namespace std;

int Control::ReadConfigTrck(string confilename,
  string MapOutputType, string TsOutputType)
{

  int Ntrc = 0;
  
  vector<string> AllTrc = {"2H","18O","Cl","Age","fMelt",
                  "fGWlat","fGWlat1","fGWlat2","fGWlat3",
                  "fGWseep","fGWseep1","fGWseep2","fGWseep3"};
  bool read = false ;
  string nameTrc ;

  try{

    ConfigFile ConfigTrck(confilename);

    sw_2H = ConfigTrck.read<bool>("water_2H"); // deuterium signature
    sw_18O = ConfigTrck.read<bool>("water_18O"); // oxygen 18 signature
    sw_Cl = ConfigTrck.read<bool>("water_Cl"); // chloride concentration
    sw_Age = ConfigTrck.read<bool>("water_Age");  // age since precipitation
    sw_fMelt = ConfigTrck.read<bool>("water_fMelt"); // fraction of snowmelt water
    sw_fGWlat = ConfigTrck.read<bool>("water_fGWlat"); // fraction of water that once laterally flowed (gw in L1, L2 or L3)
    sw_fGWlat1 = ConfigTrck.read<bool>("water_fGWlat1"); // fraction of water that once laterally flowed in L1 (gw)
    sw_fGWlat2 = ConfigTrck.read<bool>("water_fGWlat2"); // fraction of water that once laterally flowed in L2 (gw)
    sw_fGWlat3 = ConfigTrck.read<bool>("water_fGWlat3"); // fraction of water that once laterally flowed in L3 (gw)
    sw_fGWseep = ConfigTrck.read<bool>("water_fGWseep"); // fraction of water that once seeped from L1, L2 or L3
    sw_fGWseep1 = ConfigTrck.read<bool>("water_fGWseep1"); // fraction of water that once seeped from L1
    sw_fGWseep2 = ConfigTrck.read<bool>("water_fGWseep2"); // fraction of water that once seeped from L2
    sw_fGWseep3 = ConfigTrck.read<bool>("water_fGWseep3");// fraction of water that once seeped from L3

    // Number of tracers considered
    Ntrc = sw_2H + sw_18O + sw_Cl + sw_Age + sw_fMelt +
      sw_fGWlat + sw_fGWlat1 + sw_fGWlat2 + sw_fGWlat3 +
      sw_fGWseep + sw_fGWseep1 + sw_fGWseep2 + sw_fGWseep3 ;

    // For 2H and 18O: fractionation
    sw_frac = ConfigTrck.read<bool>("water_frac");
    // Two-pore domain option (experimental)
    sw_TPD = ConfigTrck.read<bool>("water_two-pore_domain");

    toggle_hs = toggle_n = toggle_ek = toggle_dair = 0; // in case
    if(sw_frac){
      toggle_hs = ConfigTrck.read<bool>("Fractionation_surface_relhum");
      toggle_n = ConfigTrck.read<bool>("Fractionation_turbulent_factor");
      toggle_ek = ConfigTrck.read<bool>("Fractionation_kinetic_diffusion");
      toggle_dair = ConfigTrck.read<bool>("Signature_air_moisture");
    }

    toggle_mix = ConfigTrck.read<int>("Mixing_mode");

    if(sw_TPD){

      ConfigTrck.readInto(fn_psi_MW, "MobileWater_Transition_Head");
      //psiMW = ConfigTrck.read<float>("MobileWater_Transition_Head");

      Rep_Moist_MW1 = ConfigTrck.read<bool>("Rep_Moisture_MobileWater_L1");
      Rep_Moist_MW2 = ConfigTrck.read<bool>("Rep_Moisture_MobileWater_L2");
      Rep_Frac_MW1 = ConfigTrck.read<bool>("Rep_Frac_MobileWater_L1");
      Rep_Frac_MW2 = ConfigTrck.read<bool>("Rep_Frac_MobileWater_L2");
      Rep_Frac_MW12 = ConfigTrck.read<bool>("Rep_Frac_MobileWater_Up");
      //
      RepTs_Moist_MW1 = ConfigTrck.read<bool>("Ts_Moisture_MobileWater_L1");
      RepTs_Moist_MW2 = ConfigTrck.read<bool>("Ts_Moisture_MobileWater_L2");
      RepTs_Frac_MW1 = ConfigTrck.read<bool>("Ts_Frac_MobileWater_L1");
      RepTs_Frac_MW2 = ConfigTrck.read<bool>("Ts_Frac_MobileWater_L2");
      RepTs_Frac_MW12 = ConfigTrck.read<bool>("Ts_Frac_MobileWater_Up");
      //
    }

    for (unsigned int k = 0; k < AllTrc.size(); k++){

      read = false ;

      // 2H ?
      if(AllTrc[k] == "2H" && sw_2H){
        // Precipitation input
        ConfigTrck.readInto(fn_d2H_precip, "d2H_precip");
        // Irrigation input (if activated)
	if(sw_irrig)
	  ConfigTrck.readInto(fn_d2H_irrig, "d2H_irrig");
	// Ambient air moisture input 
        if(sw_frac == 1)
          ConfigTrck.readInto(fn_d2H_air, "d2H_air");
        // Initial values
        //ConfigTrck.readInto(fn_d2Hcanopy, "init_d2H_canopy");
        ConfigTrck.readInto(fn_d2H_snowpack, "init_d2H_snowpack");
        ConfigTrck.readInto(fn_d2H_surface, "init_d2H_surface");
        ConfigTrck.readInto(fn_d2H_soilL1, "init_d2H_soil1");
        ConfigTrck.readInto(fn_d2H_soilL2, "init_d2H_soil2");
        ConfigTrck.readInto(fn_d2H_soilL3, "init_d2H_soil3");
        //ConfigTrck.readInto(fn_d2Hgroundwater, "init_d2H_groundwater");
        //ConfigTrck.readInto(fn_d2Hchannel, "init_d2H_channel");
        read = true ;
        nameTrc = "d2H" ;
      }

      // 18O ?
      if(AllTrc[k] == "18O" && sw_18O){
        // Precipitation input
        ConfigTrck.readInto(fn_d18O_precip, "d18O_precip");
	// Irrigation input (if activated)
	if(sw_irrig)
	  ConfigTrck.readInto(fn_d18O_irrig, "d18O_irrig");
        // Ambient air moisture input 
        if(sw_frac == 1)
          ConfigTrck.readInto(fn_d18O_air, "d18O_air");
        // Initial values
        //ConfigTrck.readInto(fn_d18Ocanopy, "init_d18O_canopy");
        ConfigTrck.readInto(fn_d18O_snowpack, "init_d18O_snowpack");
        ConfigTrck.readInto(fn_d18O_surface, "init_d18O_surface");
        ConfigTrck.readInto(fn_d18O_soilL1, "init_d18O_soil1");
        ConfigTrck.readInto(fn_d18O_soilL2, "init_d18O_soil2");
        ConfigTrck.readInto(fn_d18O_soilL3, "init_d18O_soil3");
        //ConfigTrck.readInto(fn_d18Ogroundwater, "init_d18O_groundwater");
        //ConfigTrck.readInto(fn_d18Ochannel, "init_d18O_channel");
        read = true ;
        nameTrc = "d18O" ;
      }

      // Cl ?
      if(AllTrc[k] == "Cl" && sw_Cl){
        // Precipitation input
        ConfigTrck.readInto(fn_cCl_precip, "cCl_precip");
	// Irrigation input (if activated)
	if(sw_irrig)
	  ConfigTrck.readInto(fn_cCl_irrig, "cCl_irrig");
        // Initial values
        //ConfigTrck.readInto(fn_cClcanopy, "init_cCl_canopy");
        ConfigTrck.readInto(fn_cCl_snowpack, "init_cCl_snowpack");
        ConfigTrck.readInto(fn_cCl_surface, "init_cCl_surface");
        ConfigTrck.readInto(fn_cCl_soilL1, "init_cCl_soil1");
        ConfigTrck.readInto(fn_cCl_soilL2, "init_cCl_soil2");
        ConfigTrck.readInto(fn_cCl_soilL3, "init_cCl_soil3");
        //ConfigTrck.readInto(fn_cClgroundwater, "init_cCl_groundwater");
        //ConfigTrck.readInto(fn_cClchannel, "init_cCl_channel");
        read = true ;
        nameTrc = "cCl" ;
      }

      // Age ?
      if(AllTrc[k] == "Age" && sw_Age){
        // Aging domain, where ALL inputs arrive with age 0 (including lateral inputs)
        ConfigTrck.readInto(fn_AgeDomain, "Age_Domain");
        // Initial values
        //ConfigTrck.readInto(fn_Age_canopy, "init_Age_canopy");
        ConfigTrck.readInto(fn_Age_snowpack, "init_Age_snowpack");
        ConfigTrck.readInto(fn_Age_surface, "init_Age_surface");
        ConfigTrck.readInto(fn_Age_soilL1, "init_Age_soil1");
        ConfigTrck.readInto(fn_Age_soilL2, "init_Age_soil2");
        ConfigTrck.readInto(fn_Age_soilL3, "init_Age_soil3");
        //ConfigTrck.readInto(fn_Age_groundwater, "init_Age_groundwater");
        //ConfigTrck.readInto(fn_Age_channel, "init_Age_channel");
        read = true ;
        nameTrc = "Age" ;
      }


      // fMelt ?
      if(AllTrc[k] == "fMelt" && sw_fMelt){
        // Initial values
        //ConfigTrck.readInto(fn_fMelt_canopy, "init_fMelt_canopy");
        ConfigTrck.readInto(fn_fMelt_snowpack, "init_fMelt_snowpack");
        ConfigTrck.readInto(fn_fMelt_surface, "init_fMelt_surface");
        ConfigTrck.readInto(fn_fMelt_soilL1, "init_fMelt_soil1");
        ConfigTrck.readInto(fn_fMelt_soilL2, "init_fMelt_soil2");
        ConfigTrck.readInto(fn_fMelt_soilL3, "init_fMelt_soil3");
        //ConfigTrck.readInto(fn_fMelt_groundwater, "init_fMelt_groundwater");
        //ConfigTrck.readInto(fn_fMelt_channel, "init_fMelt_channel");
        read = true ;
        nameTrc = "fMelt" ;
      }

      // fGWlat ?
      if(AllTrc[k] == "fGWlat" && sw_fGWlat){
        // Initial values
        //ConfigTrck.readInto(fn_fGWlat_canopy, "init_fGWlat_canopy");
        ConfigTrck.readInto(fn_fGWlat_snowpack, "init_fGWlat_snowpack");
        ConfigTrck.readInto(fn_fGWlat_surface, "init_fGWlat_surface");
        ConfigTrck.readInto(fn_fGWlat_soilL1, "init_fGWlat_soil1");
        ConfigTrck.readInto(fn_fGWlat_soilL2, "init_fGWlat_soil2");
        ConfigTrck.readInto(fn_fGWlat_soilL3, "init_fGWlat_soil3");
        //ConfigTrck.readInto(fn_fGWlat_groundwater, "init_fGWlat_groundwater");
        //ConfigTrck.readInto(fn_fGWlat_channel, "init_fGWlat_channel");
        read = true ;
        nameTrc = "fGWlat" ;
      }
      
      // fGWlat1 ?
      if(AllTrc[k] == "fGWlat1" && sw_fGWlat1){
        // Initial values
        //ConfigTrck.readInto(fn_fGWlat1_canopy, "init_fGWlat1_canopy");
        ConfigTrck.readInto(fn_fGWlat1_snowpack, "init_fGWlat1_snowpack");
        ConfigTrck.readInto(fn_fGWlat1_surface, "init_fGWlat1_surface");
        ConfigTrck.readInto(fn_fGWlat1_soilL1, "init_fGWlat1_soil1");
        ConfigTrck.readInto(fn_fGWlat1_soilL2, "init_fGWlat1_soil2");
        ConfigTrck.readInto(fn_fGWlat1_soilL3, "init_fGWlat1_soil3");
        //ConfigTrck.readInto(fn_fGWlat1_groundwater, "init_fGWlat1_groundwater");
        //ConfigTrck.readInto(fn_fGWlat1_channel, "init_fGWlat1_channel");
        read = true ;
        nameTrc = "fGWlat1" ;
      }
      
      // fGWlat2 ?
      if(AllTrc[k] == "fGWlat2" && sw_fGWlat2){
        // Initial values
        //ConfigTrck.readInto(fn_fGWlat2_canopy, "init_fGWlat2_canopy");
        ConfigTrck.readInto(fn_fGWlat2_snowpack, "init_fGWlat2_snowpack");
        ConfigTrck.readInto(fn_fGWlat2_surface, "init_fGWlat2_surface");
        ConfigTrck.readInto(fn_fGWlat2_soilL1, "init_fGWlat2_soil1");
        ConfigTrck.readInto(fn_fGWlat2_soilL2, "init_fGWlat2_soil2");
        ConfigTrck.readInto(fn_fGWlat2_soilL3, "init_fGWlat2_soil3");
        //ConfigTrck.readInto(fn_fGWlat2_groundwater, "init_fGWlat2_groundwater");
        //ConfigTrck.readInto(fn_fGWlat2_channel, "init_fGWlat2_channel");
        read = true ;
        nameTrc = "fGWlat2" ;
      }
      
      // fGWlat3 ?
      if(AllTrc[k] == "fGWlat3" && sw_fGWlat3){
        // Initial values
        //ConfigTrck.readInto(fn_fGWlat3_canopy, "init_fGWlat3_canopy");
        ConfigTrck.readInto(fn_fGWlat3_snowpack, "init_fGWlat3_snowpack");
        ConfigTrck.readInto(fn_fGWlat3_surface, "init_fGWlat3_surface");
        ConfigTrck.readInto(fn_fGWlat3_soilL1, "init_fGWlat3_soil1");
        ConfigTrck.readInto(fn_fGWlat3_soilL2, "init_fGWlat3_soil2");
        ConfigTrck.readInto(fn_fGWlat3_soilL3, "init_fGWlat3_soil3");
        //ConfigTrck.readInto(fn_fGWlat3_groundwater, "init_fGWlat3_groundwater");
        //ConfigTrck.readInto(fn_fGWlat3_channel, "init_fGWlat3_channel");
        read = true ;
        nameTrc = "fGWlat3" ;
      }
      
      // fGWseep ?
      if(AllTrc[k] == "fGWseep" && sw_fGWseep){
        // Initial values
        //ConfigTrck.readInto(fn_fGWseep_canopy, "init_fGWseep_canopy");
        ConfigTrck.readInto(fn_fGWseep_snowpack, "init_fGWseep_snowpack");
        ConfigTrck.readInto(fn_fGWseep_surface, "init_fGWseep_surface");
        ConfigTrck.readInto(fn_fGWseep_soilL1, "init_fGWseep_soil1");
        ConfigTrck.readInto(fn_fGWseep_soilL2, "init_fGWseep_soil2");
        ConfigTrck.readInto(fn_fGWseep_soilL3, "init_fGWseep_soil3");
        //ConfigTrck.readInto(fn_fGWseep_groundwater, "init_fGWseep_groundwater");
        //ConfigTrck.readInto(fn_fGWseep_channel, "init_fGWseep_channel");
        read = true ;
        nameTrc = "fGWseep" ;
      }
      
      // fGWseep1 ?
      if(AllTrc[k] == "fGWseep1" && sw_fGWseep1){
        // Initial values
        //ConfigTrck.readInto(fn_fGWseep1_canopy, "init_fGWseep1_canopy");
        ConfigTrck.readInto(fn_fGWseep1_snowpack, "init_fGWseep1_snowpack");
        ConfigTrck.readInto(fn_fGWseep1_surface, "init_fGWseep1_surface");
        ConfigTrck.readInto(fn_fGWseep1_soilL1, "init_fGWseep1_soil1");
        ConfigTrck.readInto(fn_fGWseep1_soilL2, "init_fGWseep1_soil2");
        ConfigTrck.readInto(fn_fGWseep1_soilL3, "init_fGWseep1_soil3");
        //ConfigTrck.readInto(fn_fGWseep1_groundwater, "init_fGWseep1_groundwater");
        //ConfigTrck.readInto(fn_fGWseep1_channel, "init_fGWseep1_channel");
        read = true ;
        nameTrc = "fGWseep1" ;
      }
      
      // fGWseep2 ?
      if(AllTrc[k] == "fGWseep2" && sw_fGWseep2){
        // Initial values
        //ConfigTrck.readInto(fn_fGWseep2_canopy, "init_fGWseep2_canopy");
        ConfigTrck.readInto(fn_fGWseep2_snowpack, "init_fGWseep2_snowpack");
        ConfigTrck.readInto(fn_fGWseep2_surface, "init_fGWseep2_surface");
        ConfigTrck.readInto(fn_fGWseep2_soilL1, "init_fGWseep2_soil1");
        ConfigTrck.readInto(fn_fGWseep2_soilL2, "init_fGWseep2_soil2");
        ConfigTrck.readInto(fn_fGWseep2_soilL3, "init_fGWseep2_soil3");
        //ConfigTrck.readInto(fn_fGWseep2_groundwater, "init_fGWseep2_groundwater");
        //ConfigTrck.readInto(fn_fGWseep2_channel, "init_fGWseep2_channel");
        read = true ;
        nameTrc = "fGWseep2" ;
      }
      
      // fGWseep3 ?
      if(AllTrc[k] == "fGWseep3" && sw_fGWseep3){
        // Initial values
        //ConfigTrck.readInto(fn_fGWseep3_canopy, "init_fGWseep3_canopy");
        ConfigTrck.readInto(fn_fGWseep3_snowpack, "init_fGWseep3_snowpack");
        ConfigTrck.readInto(fn_fGWseep3_surface, "init_fGWseep3_surface");
        ConfigTrck.readInto(fn_fGWseep3_soilL1, "init_fGWseep3_soil1");
        ConfigTrck.readInto(fn_fGWseep3_soilL2, "init_fGWseep3_soil2");
        ConfigTrck.readInto(fn_fGWseep3_soilL3, "init_fGWseep3_soil3");
        //ConfigTrck.readInto(fn_fGWseep3_groundwater, "init_fGWseep3_groundwater");
        //ConfigTrck.readInto(fn_fGWseep3_channel, "init_fGWseep3_channel");
        read = true ;
        nameTrc = "fGWseep3" ;
      }
      
      if(read){

        // ------------------ Report maps

        // Precip: only relevant for isotopes and Cl
        if(nameTrc == "d2H" || nameTrc == "d18O" || nameTrc == "cCl"){
          Rep_Trc_precip.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_precip"));
	  if(sw_irrig)
	    Rep_Trc_irrig.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_irrig"));
	} else {
          Rep_Trc_precip.push_back(false);
	  if(sw_irrig)
	    Rep_Trc_irrig.push_back(false);
	}

        // Ambient air: only relevant for isotopes and Cl
        if(nameTrc == "d2H" || nameTrc == "d18O")
          Rep_Trc_air.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_air"));
        else
          Rep_Trc_air.push_back(false);

        // canopy /snow : only relevant for isotopes, Cl and age
        if(nameTrc == "d2H" || nameTrc == "d18O" || nameTrc == "cCl" || nameTrc == "Age"){
          Rep_Trc_canopy.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_canopy"));
          Rep_Trc_canopy_sum.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_canopy_sum"));
          Rep_Trc_snowpack.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_snowpack"));
          Rep_Trc_snowmelt.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_snowmelt"));
          // evap I not relevant for Cl
          if(nameTrc != "cCl"){
            Rep_Trc_evapI.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_evapI"));
            Rep_Trc_evapI_sum.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_evapI_sum"));
          } else {
            Rep_Trc_evapI.push_back(false);
            Rep_Trc_evapI_sum.push_back(false);
          }
        } else {
          Rep_Trc_canopy.push_back(false);
          Rep_Trc_canopy_sum.push_back(false);
          Rep_Trc_snowpack.push_back(false);
          Rep_Trc_snowmelt.push_back(false);
          Rep_Trc_evapI.push_back(false);
          Rep_Trc_evapI_sum.push_back(false);
        }

        // Channel : all tracers
        Rep_Trc_channel.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_channel"));
        Rep_Trc_GW1toChn.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_GWseepageL1toChn"));
        Rep_Trc_GW2toChn.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_GWseepageL2toChn"));
        Rep_Trc_GW3toChn.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_GWseepageL3toChn"));

        // Most of it: irrelevant for seeping tags
        if(nameTrc != "fGWseep" && nameTrc != "fGWseep1" &&
          nameTrc != "fGWseep2" && nameTrc != "fGWseep3"){

          Rep_Trc_ponding.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_ponding"));
          Rep_Trc_infilt.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_infilt"));
          Rep_Trc_soil1.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soil1"));
          Rep_Trc_soil2.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soil2"));
          Rep_Trc_soilUp.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soilUp"));
          Rep_Trc_soil3.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soil3"));
          Rep_Trc_soilAv.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soilAv"));
          Rep_Trc_GWall.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_groundwater"));
          Rep_Trc_GWtop.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_watertable"));

          Rep_Trc_SrftoChn.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_SrftoChn"));
          Rep_Trc_MW1.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soil1_MobileWater"));
          Rep_Trc_MW2.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soil2_MobileWater"));
          Rep_Trc_TB1.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soil1_TightlyBound"));
          Rep_Trc_TB2.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_soil2_TightlyBound"));

          // evap S and transpiration: irrelevant for cl
          if(nameTrc != "cCl" ){
            Rep_Trc_evapS.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_evapS"));
            Rep_Trc_evapS_sum.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_evapS_sum"));
            Rep_Trc_evapT.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_evapT"));
            Rep_Trc_evapT_sum.push_back(ConfigTrck.read<bool>("Rep_"+nameTrc+"_evapT_sum"));
          } else {
            Rep_Trc_evapS.push_back(false);
            Rep_Trc_evapS_sum.push_back(false);
            Rep_Trc_evapT.push_back(false);
            Rep_Trc_evapT_sum.push_back(false);
          }

        } else {

          // For seep-tagging tracers
          Rep_Trc_ponding.push_back(false);
          Rep_Trc_infilt.push_back(false);
          Rep_Trc_soil1.push_back(false);
          Rep_Trc_soil2.push_back(false);
          Rep_Trc_soilUp.push_back(false);
          Rep_Trc_soil3.push_back(false);
          Rep_Trc_soilAv.push_back(false);
          Rep_Trc_GWall.push_back(false);
          Rep_Trc_GWtop.push_back(false);
          Rep_Trc_evapS.push_back(false);
          Rep_Trc_evapS_sum.push_back(false);
          Rep_Trc_evapI.push_back(false);
          Rep_Trc_evapI_sum.push_back(false);
          Rep_Trc_evapT.push_back(false);
          Rep_Trc_evapT_sum.push_back(false);
          Rep_Trc_SrftoChn.push_back(false);
          Rep_Trc_MW1.push_back(false);
          Rep_Trc_MW2.push_back(false);
          Rep_Trc_TB1.push_back(false);
          Rep_Trc_TB2.push_back(false);
        }

        // ------------------ Report time series

        // Precip: only relevant for isotopes and Cl
        if(nameTrc == "d2H" || nameTrc == "d18O" || nameTrc == "cCl"){
          RepTs_Trc_precip.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_precip"));
	  if(sw_irrig)
	    RepTs_Trc_irrig.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_irrig"));
	} else {
          RepTs_Trc_precip.push_back(false);
	  if(sw_irrig)
	    RepTs_Trc_irrig.push_back(false);
	}

        // Ambient air: only relevant for isotopes and Cl
        if(nameTrc == "d2H" || nameTrc == "d18O")
          RepTs_Trc_air.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_air"));
        else
          RepTs_Trc_air.push_back(false);

        // canopy /snow : only relevant for isotopes, Cl and age
        if(nameTrc == "d2H" || nameTrc == "d18O" || nameTrc == "cCl" || nameTrc == "Age"){
          RepTs_Trc_canopy.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_canopy"));
          RepTs_Trc_canopy_sum.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_canopy_sum"));
          RepTs_Trc_snowpack.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_snowpack"));
          RepTs_Trc_snowmelt.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_snowmelt"));
          // evap I not relevant for Cl
          if(nameTrc != "cCl"){
            RepTs_Trc_evapI.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_evapI"));
            RepTs_Trc_evapI_sum.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_evapI_sum"));
          } else {
            RepTs_Trc_evapI.push_back(false);
            RepTs_Trc_evapI_sum.push_back(false);
          }
        } else {
          RepTs_Trc_canopy.push_back(false);
          RepTs_Trc_canopy_sum.push_back(false);
          RepTs_Trc_snowpack.push_back(false);
          RepTs_Trc_snowmelt.push_back(false);
          RepTs_Trc_evapI.push_back(false);
          RepTs_Trc_evapI_sum.push_back(false);
        }

        // Channel : all tracers
        RepTs_Trc_channel.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_channel"));
        RepTs_Trc_GW1toChn.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_GWseepageL1toChn"));
        RepTs_Trc_GW2toChn.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_GWseepageL2toChn"));
        RepTs_Trc_GW3toChn.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_GWseepageL3toChn"));

        // Most of it: irrelevant for seeping tags
        if(nameTrc != "fGWseep" && nameTrc != "fGWseep1" &&
          nameTrc != "fGWseep2" && nameTrc != "fGWseep3"){

          RepTs_Trc_ponding.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_ponding"));
          RepTs_Trc_infilt.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_infilt"));
          RepTs_Trc_soil1.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soil1"));
          RepTs_Trc_soil2.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soil2"));
          RepTs_Trc_soilUp.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soilUp"));
          RepTs_Trc_soil3.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soil3"));
          RepTs_Trc_soilAv.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soilAv"));
          RepTs_Trc_GWall.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_groundwater"));
          RepTs_Trc_GWtop.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_watertable"));

          RepTs_Trc_SrftoChn.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_SrftoChn"));
          RepTs_Trc_MW1.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soil1_MobileWater"));
          RepTs_Trc_MW2.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soil2_MobileWater"));
          RepTs_Trc_TB1.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soil1_TightlyBound"));
          RepTs_Trc_TB2.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_soil2_TightlyBound"));

          // evap: irrevlant for cl
          if(nameTrc != "cCl" ){
            RepTs_Trc_evapS.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_evapS"));
            RepTs_Trc_evapS_sum.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_evapS_sum"));
            RepTs_Trc_evapT.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_evapT"));
            RepTs_Trc_evapT_sum.push_back(ConfigTrck.read<bool>("Ts_"+nameTrc+"_evapT_sum"));
          } else {
            RepTs_Trc_evapS.push_back(false);
            RepTs_Trc_evapS_sum.push_back(false);
            RepTs_Trc_evapT.push_back(false);
            RepTs_Trc_evapT_sum.push_back(false);
          }
        } else {

          // For seep-tagging tracers
          RepTs_Trc_ponding.push_back(false);
          RepTs_Trc_infilt.push_back(false);
          RepTs_Trc_soil1.push_back(false);
          RepTs_Trc_soil2.push_back(false);
          RepTs_Trc_soilUp.push_back(false);
          RepTs_Trc_soil3.push_back(false);
          RepTs_Trc_soilAv.push_back(false);
          RepTs_Trc_GWall.push_back(false);
          RepTs_Trc_GWtop.push_back(false);
          RepTs_Trc_evapS.push_back(false);
          RepTs_Trc_evapS_sum.push_back(false);
          RepTs_Trc_evapI.push_back(false);
          RepTs_Trc_evapI_sum.push_back(false);
          RepTs_Trc_evapT.push_back(false);
          RepTs_Trc_evapT_sum.push_back(false);
          RepTs_Trc_SrftoChn.push_back(false);
          RepTs_Trc_MW1.push_back(false);
          RepTs_Trc_MW2.push_back(false);
          RepTs_Trc_TB1.push_back(false);
          RepTs_Trc_TB2.push_back(false);
        }

      } // end if(read)

    } // end loop on tracers

  } // end try

  catch(ConfigFile::file_not_found &fn){
    cout << "Tracking file " << fn.filename << " not found\n";
    exit(EXIT_SUCCESS);
  }
  catch(ConfigFile::key_not_found &fn){
    cout << "Tracking key " << fn.key << " not found\n";
    exit(EXIT_SUCCESS);
  }
  catch(std::exception &e){
    cout << e.what();
    exit(EXIT_SUCCESS);
  }



  return 1;
}
