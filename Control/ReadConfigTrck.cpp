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

    // For 2H and 18O: fractionation
    sw_frac = ConfigTrck.read<bool>("water_frac");
    // Two-pore domain option (experimental)
    sw_TPD = ConfigTrck.read<bool>("water_two-pore_domain");



    if(sw_frac){
      toggle_hs = ConfigTrck.read<bool>("Fractionation_surface_relhum");
      toggle_n = ConfigTrck.read<bool>("Fractionation_turbulent_factor");
      toggle_ek = ConfigTrck.read<bool>("Fractionation_kinetic_diffusion");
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


    if(sw_2H){

      // Precipitation input
      ConfigTrck.readInto(fn_d2H_precip, "d2H_precip");
      // Initial values
      //ConfigTrck.readInto(fn_d2Hcanopy, "init_d2H_canopy");
      ConfigTrck.readInto(fn_d2H_snowpack, "init_d2H_snowpack");
      ConfigTrck.readInto(fn_d2H_surface, "init_d2H_surface");
      ConfigTrck.readInto(fn_d2H_soilL1, "init_d2H_soil1");
      ConfigTrck.readInto(fn_d2H_soilL2, "init_d2H_soil2");
      ConfigTrck.readInto(fn_d2H_soilL3, "init_d2H_soil3");
      //ConfigTrck.readInto(fn_d2Hgroundwater, "init_d2H_groundwater");
      //ConfigTrck.readInto(fn_d2Hchannel, "init_d2H_channel");

      // Report maps
      Rep_d2H_precip = ConfigTrck.read<bool>("Rep_d2H_precip");
      Rep_d2H_canopy = ConfigTrck.read<bool>("Rep_d2H_canopy");
      Rep_d2H_canopy_sum = ConfigTrck.read<bool>("Rep_d2H_canopy_sum");
      Rep_d2H_snowpack = ConfigTrck.read<bool>("Rep_d2H_snowpack");
      Rep_d2H_snowmelt = ConfigTrck.read<bool>("Rep_d2H_snowmelt");
      Rep_d2H_ponding = ConfigTrck.read<bool>("Rep_d2H_ponding");
      Rep_d2H_channel = ConfigTrck.read<bool>("Rep_d2H_channel");
      Rep_d2H_infilt = ConfigTrck.read<bool>("Rep_d2H_infilt");
      Rep_d2H_soil1 = ConfigTrck.read<bool>("Rep_d2H_soil1");
      Rep_d2H_soil2 = ConfigTrck.read<bool>("Rep_d2H_soil2");
      Rep_d2H_soilUp = ConfigTrck.read<bool>("Rep_d2H_soilUp");
      Rep_d2H_soil3 = ConfigTrck.read<bool>("Rep_d2H_soil3");
      Rep_d2H_soilAv = ConfigTrck.read<bool>("Rep_d2H_soilAv");
      Rep_d2H_GWall = ConfigTrck.read<bool>("Rep_d2H_groundwater");
      Rep_d2H_GWtop = ConfigTrck.read<bool>("Rep_d2H_watertable");
      Rep_d2H_evapS = ConfigTrck.read<bool>("Rep_d2H_evapS");
      Rep_d2H_evapS_sum = ConfigTrck.read<bool>("Rep_d2H_evapS_sum");
      Rep_d2H_evapI = ConfigTrck.read<bool>("Rep_d2H_evapI");
      Rep_d2H_evapI_sum = ConfigTrck.read<bool>("Rep_d2H_evapI_sum");
      Rep_d2H_evapT = ConfigTrck.read<bool>("Rep_d2H_evapT");
      Rep_d2H_evapT_sum = ConfigTrck.read<bool>("Rep_d2H_evapT_sum");
      Rep_d2H_GW1toChn = ConfigTrck.read<bool>("Rep_d2H_GWseepageL1toChn");
      Rep_d2H_GW2toChn = ConfigTrck.read<bool>("Rep_d2H_GWseepageL2toChn");
      Rep_d2H_GW3toChn = ConfigTrck.read<bool>("Rep_d2H_GWseepageL3toChn");
      Rep_d2H_SrftoChn = ConfigTrck.read<bool>("Rep_d2H_SrftoChn");
      Rep_d2H_MW1 = ConfigTrck.read<bool>("Rep_d2H_soil1_MobileWater");
      Rep_d2H_MW2 = ConfigTrck.read<bool>("Rep_d2H_soil2_MobileWater");
      Rep_d2H_TB1 = ConfigTrck.read<bool>("Rep_d2H_soil1_TightlyBound");
      Rep_d2H_TB2 = ConfigTrck.read<bool>("Rep_d2H_soil2_TightlyBound");
      // Report time series
      RepTs_d2H_precip = ConfigTrck.read<bool>("Ts_d2H_precip");
      RepTs_d2H_canopy = ConfigTrck.read<bool>("Ts_d2H_canopy");
      RepTs_d2H_canopy_sum = ConfigTrck.read<bool>("Ts_d2H_canopy_sum");
      RepTs_d2H_snowpack = ConfigTrck.read<bool>("Ts_d2H_snowpack");
      RepTs_d2H_snowmelt = ConfigTrck.read<bool>("Ts_d2H_snowmelt");
      RepTs_d2H_ponding = ConfigTrck.read<bool>("Ts_d2H_ponding");
      RepTs_d2H_channel = ConfigTrck.read<bool>("Ts_d2H_channel");
      RepTs_d2H_infilt = ConfigTrck.read<bool>("Ts_d2H_infilt");
      RepTs_d2H_soil1 = ConfigTrck.read<bool>("Ts_d2H_soil1");
      RepTs_d2H_soil2 = ConfigTrck.read<bool>("Ts_d2H_soil2");
      RepTs_d2H_soilUp = ConfigTrck.read<bool>("Ts_d2H_soilUp");
      RepTs_d2H_soil3 = ConfigTrck.read<bool>("Ts_d2H_soil3");
      RepTs_d2H_soilAv = ConfigTrck.read<bool>("Ts_d2H_soilAv");
      RepTs_d2H_GWall = ConfigTrck.read<bool>("Ts_d2H_groundwater");
      RepTs_d2H_GWtop = ConfigTrck.read<bool>("Ts_d2H_watertable");
      RepTs_d2H_evapS = ConfigTrck.read<bool>("Ts_d2H_evapS");
      RepTs_d2H_evapS_sum = ConfigTrck.read<bool>("Ts_d2H_evapS_sum");
      RepTs_d2H_evapI = ConfigTrck.read<bool>("Ts_d2H_evapI");
      RepTs_d2H_evapI_sum = ConfigTrck.read<bool>("Ts_d2H_evapI_sum");
      RepTs_d2H_evapT = ConfigTrck.read<bool>("Ts_d2H_evapT");
      RepTs_d2H_evapT_sum = ConfigTrck.read<bool>("Ts_d2H_evapT_sum");
      RepTs_d2H_GW1toChn = ConfigTrck.read<bool>("Ts_d2H_GWseepageL1toChn");
      RepTs_d2H_GW2toChn = ConfigTrck.read<bool>("Ts_d2H_GWseepageL2toChn");
      RepTs_d2H_GW3toChn = ConfigTrck.read<bool>("Ts_d2H_GWseepageL3toChn");
      RepTs_d2H_SrftoChn = ConfigTrck.read<bool>("Ts_d2H_SrftoChn");
      RepTs_d2H_MW1 = ConfigTrck.read<bool>("Ts_d2H_soil1_MobileWater");
      RepTs_d2H_MW2 = ConfigTrck.read<bool>("Ts_d2H_soil2_MobileWater");
      RepTs_d2H_TB1 = ConfigTrck.read<bool>("Ts_d2H_soil1_TightlyBound");
      RepTs_d2H_TB2 = ConfigTrck.read<bool>("Ts_d2H_soil2_TightlyBound");
    }

    if(sw_18O){
      // Precipitation input
      ConfigTrck.readInto(fn_d18O_precip, "d18O_precip");
      // Initial values
      //ConfigTrck.readInto(fn_d18O_canopy, "init_d18O_canopy");
      ConfigTrck.readInto(fn_d18O_snowpack, "init_d18O_snowpack");
      ConfigTrck.readInto(fn_d18O_surface, "init_d18O_surface");
      ConfigTrck.readInto(fn_d18O_soilL1, "init_d18O_soil1");
      ConfigTrck.readInto(fn_d18O_soilL2, "init_d18O_soil2");
      ConfigTrck.readInto(fn_d18O_soilL3, "init_d18O_soil3");
      //ConfigTrck.readInto(fn_d18O_groundwater, "init_d18O_groundwater");
      //ConfigTrck.readInto(fn_d18O_channel, "init_d18O_channel");

      // Report maps
      Rep_d18O_precip = ConfigTrck.read<bool>("Rep_d18O_precip");
      Rep_d18O_canopy = ConfigTrck.read<bool>("Rep_d18O_canopy");
      Rep_d18O_canopy_sum = ConfigTrck.read<bool>("Rep_d18O_canopy_sum");
      Rep_d18O_snowpack = ConfigTrck.read<bool>("Rep_d18O_snowpack");
      Rep_d18O_snowmelt = ConfigTrck.read<bool>("Rep_d18O_snowmelt");
      Rep_d18O_ponding = ConfigTrck.read<bool>("Rep_d18O_ponding");
      Rep_d18O_channel = ConfigTrck.read<bool>("Rep_d18O_channel");
      Rep_d18O_infilt = ConfigTrck.read<bool>("Rep_d18O_infilt");
      Rep_d18O_soil1 = ConfigTrck.read<bool>("Rep_d18O_soil1");
      Rep_d18O_soil2 = ConfigTrck.read<bool>("Rep_d18O_soil2");
      Rep_d18O_soilUp = ConfigTrck.read<bool>("Rep_d18O_soilUp");
      Rep_d18O_soil3 = ConfigTrck.read<bool>("Rep_d18O_soil3");
      Rep_d18O_soilAv = ConfigTrck.read<bool>("Rep_d18O_soilAv");
      Rep_d18O_GWall = ConfigTrck.read<bool>("Rep_d18O_groundwater");
      Rep_d18O_GWtop = ConfigTrck.read<bool>("Rep_d18O_watertable");
      Rep_d18O_evapS = ConfigTrck.read<bool>("Rep_d18O_evapS");
      Rep_d18O_evapS_sum = ConfigTrck.read<bool>("Rep_d18O_evapS_sum");
      Rep_d18O_evapI = ConfigTrck.read<bool>("Rep_d18O_evapI");
      Rep_d18O_evapI_sum = ConfigTrck.read<bool>("Rep_d18O_evapI_sum");
      Rep_d18O_evapT = ConfigTrck.read<bool>("Rep_d18O_evapT");
      Rep_d18O_evapT_sum = ConfigTrck.read<bool>("Rep_d18O_evapT_sum");
      Rep_d18O_GW1toChn = ConfigTrck.read<bool>("Rep_d18O_GWseepageL1toChn");
      Rep_d18O_GW2toChn = ConfigTrck.read<bool>("Rep_d18O_GWseepageL2toChn");
      Rep_d18O_GW3toChn = ConfigTrck.read<bool>("Rep_d18O_GWseepageL3toChn");
      Rep_d18O_SrftoChn = ConfigTrck.read<bool>("Rep_d18O_SrftoChn");
      Rep_d18O_MW1 = ConfigTrck.read<bool>("Rep_d18O_soil1_MobileWater");
      Rep_d18O_MW2 = ConfigTrck.read<bool>("Rep_d18O_soil2_MobileWater");
      Rep_d18O_TB1 = ConfigTrck.read<bool>("Rep_d18O_soil1_TightlyBound");
      Rep_d18O_TB2 = ConfigTrck.read<bool>("Rep_d18O_soil2_TightlyBound");
      // Report time series
      RepTs_d18O_precip = ConfigTrck.read<bool>("Ts_d18O_precip");
      RepTs_d18O_canopy = ConfigTrck.read<bool>("Ts_d18O_canopy");
      RepTs_d18O_canopy_sum = ConfigTrck.read<bool>("Ts_d18O_canopy_sum");
      RepTs_d18O_snowpack = ConfigTrck.read<bool>("Ts_d18O_snowpack");
      RepTs_d18O_snowmelt = ConfigTrck.read<bool>("Ts_d18O_snowmelt");
      RepTs_d18O_ponding = ConfigTrck.read<bool>("Ts_d18O_ponding");
      RepTs_d18O_channel = ConfigTrck.read<bool>("Ts_d18O_channel");
      RepTs_d18O_infilt = ConfigTrck.read<bool>("Ts_d18O_infilt");
      RepTs_d18O_soil1 = ConfigTrck.read<bool>("Ts_d18O_soil1");
      RepTs_d18O_soil2 = ConfigTrck.read<bool>("Ts_d18O_soil2");
      RepTs_d18O_soilUp = ConfigTrck.read<bool>("Ts_d18O_soilUp");
      RepTs_d18O_soil3 = ConfigTrck.read<bool>("Ts_d18O_soil3");
      RepTs_d18O_soilAv = ConfigTrck.read<bool>("Ts_d18O_soilAv");
      RepTs_d18O_GWall = ConfigTrck.read<bool>("Ts_d18O_groundwater");
      RepTs_d18O_GWtop = ConfigTrck.read<bool>("Ts_d18O_watertable");
      RepTs_d18O_evapS = ConfigTrck.read<bool>("Ts_d18O_evapS");
      RepTs_d18O_evapS_sum = ConfigTrck.read<bool>("Ts_d18O_evapS_sum");
      RepTs_d18O_evapI = ConfigTrck.read<bool>("Ts_d18O_evapI");
      RepTs_d18O_evapI_sum = ConfigTrck.read<bool>("Ts_d18O_evapI_sum");
      RepTs_d18O_evapT = ConfigTrck.read<bool>("Ts_d18O_evapT");
      RepTs_d18O_evapT_sum = ConfigTrck.read<bool>("Ts_d18O_evapT_sum");
      RepTs_d18O_GW1toChn = ConfigTrck.read<bool>("Ts_d18O_GWseepageL1toChn");
      RepTs_d18O_GW2toChn = ConfigTrck.read<bool>("Ts_d18O_GWseepageL2toChn");
      RepTs_d18O_GW3toChn = ConfigTrck.read<bool>("Ts_d18O_GWseepageL3toChn");
      RepTs_d18O_SrftoChn = ConfigTrck.read<bool>("Ts_d18O_SrftoChn");
      RepTs_d18O_MW1 = ConfigTrck.read<bool>("Ts_d18O_soil1_MobileWater");
      RepTs_d18O_MW2 = ConfigTrck.read<bool>("Ts_d18O_soil2_MobileWater");
      RepTs_d18O_TB1 = ConfigTrck.read<bool>("Ts_d18O_soil1_TightlyBound");
      RepTs_d18O_TB2 = ConfigTrck.read<bool>("Ts_d18O_soil2_TightlyBound");
    }

    if(sw_Cl){

      // Precipitation input
      ConfigTrck.readInto(fn_cCl_precip, "cCl_precip");
      // Initial values
      //ConfigTrck.readInto(fn_cCl_canopy, "init_cCl_canopy");
      ConfigTrck.readInto(fn_cCl_snowpack, "init_cCl_snowpack");
      ConfigTrck.readInto(fn_cCl_surface, "init_cCl_surface");
      ConfigTrck.readInto(fn_cCl_soilL1, "init_cCl_soil1");
      ConfigTrck.readInto(fn_cCl_soilL2, "init_cCl_soil2");
      ConfigTrck.readInto(fn_cCl_soilL3, "init_cCl_soil3");
      //ConfigTrck.readInto(fn_cCl_groundwater, "init_cCl_groundwater");
      //ConfigTrck.readInto(fn_cCl_channel, "init_cCl_channel");

      // Report maps
      Rep_cCl_precip = ConfigTrck.read<bool>("Rep_cCl_precip");
      Rep_cCl_canopy = ConfigTrck.read<bool>("Rep_cCl_canopy");
      Rep_cCl_canopy_sum = ConfigTrck.read<bool>("Rep_cCl_canopy_sum");
      Rep_cCl_snowpack = ConfigTrck.read<bool>("Rep_cCl_snowpack");
      Rep_cCl_snowmelt = ConfigTrck.read<bool>("Rep_cCl_snowmelt");
      Rep_cCl_ponding = ConfigTrck.read<bool>("Rep_cCl_ponding");
      Rep_cCl_channel = ConfigTrck.read<bool>("Rep_cCl_channel");
      Rep_cCl_infilt = ConfigTrck.read<bool>("Rep_cCl_infilt");
      Rep_cCl_soil1 = ConfigTrck.read<bool>("Rep_cCl_soil1");
      Rep_cCl_soil2 = ConfigTrck.read<bool>("Rep_cCl_soil2");
      Rep_cCl_soilUp = ConfigTrck.read<bool>("Rep_cCl_soilUp");
      Rep_cCl_soil3 = ConfigTrck.read<bool>("Rep_cCl_soil3");
      Rep_cCl_soilAv = ConfigTrck.read<bool>("Rep_cCl_soilAv");
      Rep_cCl_GWall = ConfigTrck.read<bool>("Rep_cCl_groundwater");
      Rep_cCl_GWtop = ConfigTrck.read<bool>("Rep_cCl_watertable");
      Rep_cCl_GW1toChn = ConfigTrck.read<bool>("Rep_cCl_GWseepageL1toChn");
      Rep_cCl_GW2toChn = ConfigTrck.read<bool>("Rep_cCl_GWseepageL2toChn");
      Rep_cCl_GW3toChn = ConfigTrck.read<bool>("Rep_cCl_GWseepageL3toChn");
      Rep_cCl_SrftoChn = ConfigTrck.read<bool>("Rep_cCl_SrftoChn");
      Rep_cCl_MW1 = ConfigTrck.read<bool>("Rep_cCl_soil1_MobileWater");
      Rep_cCl_MW2 = ConfigTrck.read<bool>("Rep_cCl_soil2_MobileWater");
      Rep_cCl_TB1 = ConfigTrck.read<bool>("Rep_cCl_soil1_TightlyBound");
      Rep_cCl_TB2 = ConfigTrck.read<bool>("Rep_cCl_soil2_TightlyBound");
      // Report time series
      RepTs_cCl_precip = ConfigTrck.read<bool>("Ts_cCl_precip");
      RepTs_cCl_canopy = ConfigTrck.read<bool>("Ts_cCl_canopy");
      RepTs_cCl_canopy_sum = ConfigTrck.read<bool>("Ts_cCl_canopy_sum");
      RepTs_cCl_snowpack = ConfigTrck.read<bool>("Ts_cCl_snowpack");
      RepTs_cCl_snowmelt = ConfigTrck.read<bool>("Ts_cCl_snowmelt");
      RepTs_cCl_ponding = ConfigTrck.read<bool>("Ts_cCl_ponding");
      RepTs_cCl_channel = ConfigTrck.read<bool>("Ts_cCl_channel");
      RepTs_cCl_infilt = ConfigTrck.read<bool>("Ts_cCl_infilt");
      RepTs_cCl_soil1 = ConfigTrck.read<bool>("Ts_cCl_soil1");
      RepTs_cCl_soil2 = ConfigTrck.read<bool>("Ts_cCl_soil2");
      RepTs_cCl_soilUp = ConfigTrck.read<bool>("Ts_cCl_soilUp");
      RepTs_cCl_soil3 = ConfigTrck.read<bool>("Ts_cCl_soil3");
      RepTs_cCl_soilAv = ConfigTrck.read<bool>("Ts_cCl_soilAv");
      RepTs_cCl_GWall = ConfigTrck.read<bool>("Ts_cCl_groundwater");
      RepTs_cCl_GWtop = ConfigTrck.read<bool>("Ts_cCl_watertable");
      RepTs_cCl_GW1toChn = ConfigTrck.read<bool>("Ts_cCl_GWseepageL1toChn");
      RepTs_cCl_GW2toChn = ConfigTrck.read<bool>("Ts_cCl_GWseepageL2toChn");
      RepTs_cCl_GW3toChn = ConfigTrck.read<bool>("Ts_cCl_GWseepageL3toChn");
      RepTs_cCl_SrftoChn = ConfigTrck.read<bool>("Ts_cCl_SrftoChn");
      RepTs_cCl_MW1 = ConfigTrck.read<bool>("Ts_cCl_soil1_MobileWater");
      RepTs_cCl_MW2 = ConfigTrck.read<bool>("Ts_cCl_soil2_MobileWater");
      RepTs_cCl_TB1 = ConfigTrck.read<bool>("Ts_cCl_soil1_TightlyBound");
      RepTs_cCl_TB2 = ConfigTrck.read<bool>("Ts_cCl_soil2_TightlyBound");
    }


    if(sw_Age){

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

      // Report maps
      Rep_Age_canopy = ConfigTrck.read<bool>("Rep_Age_canopy");
      Rep_Age_canopy_sum = ConfigTrck.read<bool>("Rep_Age_canopy_sum");
      Rep_Age_snowpack = ConfigTrck.read<bool>("Rep_Age_snowpack");
      Rep_Age_snowmelt = ConfigTrck.read<bool>("Rep_Age_snowmelt");
      Rep_Age_ponding = ConfigTrck.read<bool>("Rep_Age_ponding");
      Rep_Age_channel = ConfigTrck.read<bool>("Rep_Age_channel");
      Rep_Age_infilt = ConfigTrck.read<bool>("Rep_Age_infilt");
      Rep_Age_soil1 = ConfigTrck.read<bool>("Rep_Age_soil1");
      Rep_Age_soil2 = ConfigTrck.read<bool>("Rep_Age_soil2");
      Rep_Age_soilUp = ConfigTrck.read<bool>("Rep_Age_soilUp");
      Rep_Age_soil3 = ConfigTrck.read<bool>("Rep_Age_soil3");
      Rep_Age_soilAv = ConfigTrck.read<bool>("Rep_Age_soilAv");
      Rep_Age_GWall = ConfigTrck.read<bool>("Rep_Age_groundwater");
      Rep_Age_GWtop = ConfigTrck.read<bool>("Rep_Age_watertable");
      Rep_Age_evapS = ConfigTrck.read<bool>("Rep_Age_evapS");
      Rep_Age_evapS_sum = ConfigTrck.read<bool>("Rep_Age_evapS_sum");
      Rep_Age_evapI = ConfigTrck.read<bool>("Rep_Age_evapI");
      Rep_Age_evapI_sum = ConfigTrck.read<bool>("Rep_Age_evapI_sum");
      Rep_Age_evapT = ConfigTrck.read<bool>("Rep_Age_evapT");
      Rep_Age_evapT_sum = ConfigTrck.read<bool>("Rep_Age_evapT_sum");
      Rep_Age_GW1toChn = ConfigTrck.read<bool>("Rep_Age_GWseepageL1toChn");
      Rep_Age_GW2toChn = ConfigTrck.read<bool>("Rep_Age_GWseepageL2toChn");
      Rep_Age_GW3toChn = ConfigTrck.read<bool>("Rep_Age_GWseepageL3toChn");
      Rep_Age_SrftoChn = ConfigTrck.read<bool>("Rep_Age_SrftoChn");
      Rep_Age_recharge = ConfigTrck.read<bool>("Rep_Age_Recharge");
      Rep_Age_MW1 = ConfigTrck.read<bool>("Rep_Age_soil1_MobileWater");
      Rep_Age_MW2 = ConfigTrck.read<bool>("Rep_Age_soil2_MobileWater");
      //Rep_Age_MWUp = ConfigTrck.read<bool>("Rep_Age_soilUp_MobileWater");
      //Rep_Age_MWav = ConfigTrck.read<bool>("Rep_Age_soilAv_MobileWater");
      Rep_Age_TB1 = ConfigTrck.read<bool>("Rep_Age_soil1_TightlyBound");
      Rep_Age_TB2 = ConfigTrck.read<bool>("Rep_Age_soil2_TightlyBound");
      //Rep_Age_TBUp = ConfigTrck.read<bool>("Rep_Age_soilUp_TightlyBound");
      //Rep_Age_TBav = ConfigTrck.read<bool>("Rep_Age_soilAv_TightlyBound");
      // Report time series
      RepTs_Age_canopy = ConfigTrck.read<bool>("Ts_Age_canopy");
      RepTs_Age_canopy_sum = ConfigTrck.read<bool>("Ts_Age_canopy_sum");
      RepTs_Age_snowpack = ConfigTrck.read<bool>("Ts_Age_snowpack");
      RepTs_Age_snowmelt = ConfigTrck.read<bool>("Ts_Age_snowmelt");
      RepTs_Age_ponding = ConfigTrck.read<bool>("Ts_Age_ponding");
      RepTs_Age_channel = ConfigTrck.read<bool>("Ts_Age_channel");
      RepTs_Age_infilt = ConfigTrck.read<bool>("Ts_Age_infilt");
      RepTs_Age_soil1 = ConfigTrck.read<bool>("Ts_Age_soil1");
      RepTs_Age_soil2 = ConfigTrck.read<bool>("Ts_Age_soil2");
      RepTs_Age_soilUp = ConfigTrck.read<bool>("Ts_Age_soilUp");
      RepTs_Age_soil3 = ConfigTrck.read<bool>("Ts_Age_soil3");
      RepTs_Age_soilAv = ConfigTrck.read<bool>("Ts_Age_soilAv");
      RepTs_Age_GWall = ConfigTrck.read<bool>("Ts_Age_groundwater");
      RepTs_Age_GWtop = ConfigTrck.read<bool>("Ts_Age_watertable");
      RepTs_Age_evapS = ConfigTrck.read<bool>("Ts_Age_evapS");
      RepTs_Age_evapS_sum = ConfigTrck.read<bool>("Ts_Age_evapS_sum");
      RepTs_Age_evapI = ConfigTrck.read<bool>("Ts_Age_evapI");
      RepTs_Age_evapI_sum = ConfigTrck.read<bool>("Ts_Age_evapI_sum");
      RepTs_Age_evapT = ConfigTrck.read<bool>("Ts_Age_evapT");
      RepTs_Age_evapT_sum = ConfigTrck.read<bool>("Ts_Age_evapT_sum");
      RepTs_Age_GW1toChn = ConfigTrck.read<bool>("Ts_Age_GWseepageL1toChn");
      RepTs_Age_GW2toChn = ConfigTrck.read<bool>("Ts_Age_GWseepageL2toChn");
      RepTs_Age_GW3toChn = ConfigTrck.read<bool>("Ts_Age_GWseepageL3toChn");
      RepTs_Age_SrftoChn = ConfigTrck.read<bool>("Ts_Age_SrftoChn");
      RepTs_Age_recharge = ConfigTrck.read<bool>("Ts_Age_Recharge");
      RepTs_Age_MW1 = ConfigTrck.read<bool>("Ts_Age_soil1_MobileWater");
      RepTs_Age_MW2 = ConfigTrck.read<bool>("Ts_Age_soil2_MobileWater");
      //RepTs_Age_MWUp = ConfigTrck.read<bool>("Ts_Age_soilUp_MobileWater");
      RepTs_Age_TB1 = ConfigTrck.read<bool>("Ts_Age_soil1_TightlyBound");
      RepTs_Age_TB2 = ConfigTrck.read<bool>("Ts_Age_soil2_TightlyBound");
      //RepTs_Age_TBUp = ConfigTrck.read<bool>("Ts_Age_soilUp_TightlyBound");
    }

    if(sw_fMelt){

      // Report maps
      Rep_fMelt_ponding = ConfigTrck.read<bool>("Rep_fMelt_ponding");
      Rep_fMelt_channel = ConfigTrck.read<bool>("Rep_fMelt_channel");
      Rep_fMelt_infilt = ConfigTrck.read<bool>("Rep_fMelt_infilt");
      Rep_fMelt_soil1 = ConfigTrck.read<bool>("Rep_fMelt_soil1");
      Rep_fMelt_soil2 = ConfigTrck.read<bool>("Rep_fMelt_soil2");
      Rep_fMelt_soilUp = ConfigTrck.read<bool>("Rep_fMelt_soilUp");
      Rep_fMelt_soil3 = ConfigTrck.read<bool>("Rep_fMelt_soil3");
      Rep_fMelt_soilAv = ConfigTrck.read<bool>("Rep_fMelt_soilAv");
      Rep_fMelt_GWall = ConfigTrck.read<bool>("Rep_fMelt_groundwater");
      Rep_fMelt_GWtop = ConfigTrck.read<bool>("Rep_fMelt_watertable");
      Rep_fMelt_evapS = ConfigTrck.read<bool>("Rep_fMelt_evapS");
      Rep_fMelt_evapS_sum = ConfigTrck.read<bool>("Rep_fMelt_evapS_sum");
      Rep_fMelt_evapT = ConfigTrck.read<bool>("Rep_fMelt_evapT");
      Rep_fMelt_evapT_sum = ConfigTrck.read<bool>("Rep_fMelt_evapT_sum");
      Rep_fMelt_GW1toChn = ConfigTrck.read<bool>("Rep_fMelt_GWseepageL1toChn");
      Rep_fMelt_GW2toChn = ConfigTrck.read<bool>("Rep_fMelt_GWseepageL2toChn");
      Rep_fMelt_GW3toChn = ConfigTrck.read<bool>("Rep_fMelt_GWseepageL3toChn");
      Rep_fMelt_SrftoChn = ConfigTrck.read<bool>("Rep_fMelt_SrftoChn");
      Rep_fMelt_MW1 = ConfigTrck.read<bool>("Rep_fMelt_soil1_MobileWater");
      Rep_fMelt_MW2 = ConfigTrck.read<bool>("Rep_fMelt_soil2_MobileWater");
      Rep_fMelt_TB1 = ConfigTrck.read<bool>("Rep_fMelt_soil1_TightlyBound");
      Rep_fMelt_TB2 = ConfigTrck.read<bool>("Rep_fMelt_soil2_TightlyBound");
      // Report time series
      RepTs_fMelt_ponding = ConfigTrck.read<bool>("Ts_fMelt_ponding");
      RepTs_fMelt_channel = ConfigTrck.read<bool>("Ts_fMelt_channel");
      RepTs_fMelt_infilt = ConfigTrck.read<bool>("Ts_fMelt_infilt");
      RepTs_fMelt_soil1 = ConfigTrck.read<bool>("Ts_fMelt_soil1");
      RepTs_fMelt_soil2 = ConfigTrck.read<bool>("Ts_fMelt_soil2");
      RepTs_fMelt_soilUp = ConfigTrck.read<bool>("Ts_fMelt_soilUp");
      RepTs_fMelt_soil3 = ConfigTrck.read<bool>("Ts_fMelt_soil3");
      RepTs_fMelt_soilAv = ConfigTrck.read<bool>("Ts_fMelt_soilAv");
      RepTs_fMelt_GWall = ConfigTrck.read<bool>("Ts_fMelt_groundwater");
      RepTs_fMelt_GWtop = ConfigTrck.read<bool>("Ts_fMelt_watertable");
      RepTs_fMelt_evapS = ConfigTrck.read<bool>("Ts_fMelt_evapS");
      RepTs_fMelt_evapS_sum = ConfigTrck.read<bool>("Ts_fMelt_evapS_sum");
      RepTs_fMelt_evapT = ConfigTrck.read<bool>("Ts_fMelt_evapT");
      RepTs_fMelt_evapT_sum = ConfigTrck.read<bool>("Ts_fMelt_evapT_sum");
      RepTs_fMelt_GW1toChn = ConfigTrck.read<bool>("Ts_fMelt_GWseepageL1toChn");
      RepTs_fMelt_GW2toChn = ConfigTrck.read<bool>("Ts_fMelt_GWseepageL2toChn");
      RepTs_fMelt_GW3toChn = ConfigTrck.read<bool>("Ts_fMelt_GWseepageL3toChn");
      RepTs_fMelt_SrftoChn = ConfigTrck.read<bool>("Ts_fMelt_SrftoChn");
      RepTs_fMelt_MW1 = ConfigTrck.read<bool>("Ts_fMelt_soil1_MobileWater");
      RepTs_fMelt_MW2 = ConfigTrck.read<bool>("Ts_fMelt_soil2_MobileWater");
      RepTs_fMelt_TB1 = ConfigTrck.read<bool>("Ts_fMelt_soil1_TightlyBound");
      RepTs_fMelt_TB2 = ConfigTrck.read<bool>("Ts_fMelt_soil2_TightlyBound");
    }

    if(sw_fGWlat){

      // Report maps
      Rep_fGWlat_ponding = ConfigTrck.read<bool>("Rep_fGWlat_ponding");
      Rep_fGWlat_channel = ConfigTrck.read<bool>("Rep_fGWlat_channel");
      Rep_fGWlat_infilt = ConfigTrck.read<bool>("Rep_fGWlat_infilt");
      Rep_fGWlat_soil1 = ConfigTrck.read<bool>("Rep_fGWlat_soil1");
      Rep_fGWlat_soil2 = ConfigTrck.read<bool>("Rep_fGWlat_soil2");
      Rep_fGWlat_soilUp = ConfigTrck.read<bool>("Rep_fGWlat_soilUp");
      Rep_fGWlat_soil3 = ConfigTrck.read<bool>("Rep_fGWlat_soil3");
      Rep_fGWlat_soilAv = ConfigTrck.read<bool>("Rep_fGWlat_soilAv");
      Rep_fGWlat_GWall = ConfigTrck.read<bool>("Rep_fGWlat_groundwater");
      Rep_fGWlat_GWtop = ConfigTrck.read<bool>("Rep_fGWlat_watertable");
      Rep_fGWlat_evapS = ConfigTrck.read<bool>("Rep_fGWlat_evapS");
      Rep_fGWlat_evapS_sum = ConfigTrck.read<bool>("Rep_fGWlat_evapS_sum");
      Rep_fGWlat_evapT = ConfigTrck.read<bool>("Rep_fGWlat_evapT");
      Rep_fGWlat_evapT_sum = ConfigTrck.read<bool>("Rep_fGWlat_evapT_sum");
      Rep_fGWlat_GW1toChn = ConfigTrck.read<bool>("Rep_fGWlat_GWseepageL1toChn");
      Rep_fGWlat_GW2toChn = ConfigTrck.read<bool>("Rep_fGWlat_GWseepageL2toChn");
      Rep_fGWlat_GW3toChn = ConfigTrck.read<bool>("Rep_fGWlat_GWseepageL3toChn");
      Rep_fGWlat_SrftoChn = ConfigTrck.read<bool>("Rep_fGWlat_SrftoChn");
      Rep_fGWlat_MW1 = ConfigTrck.read<bool>("Rep_fGWlat_soil1_MobileWater");
      Rep_fGWlat_MW2 = ConfigTrck.read<bool>("Rep_fGWlat_soil2_MobileWater");
      Rep_fGWlat_TB1 = ConfigTrck.read<bool>("Rep_fGWlat_soil1_TightlyBound");
      Rep_fGWlat_TB2 = ConfigTrck.read<bool>("Rep_fGWlat_soil2_TightlyBound");
      // Report time series
      RepTs_fGWlat_ponding = ConfigTrck.read<bool>("Ts_fGWlat_ponding");
      RepTs_fGWlat_channel = ConfigTrck.read<bool>("Ts_fGWlat_channel");
      RepTs_fGWlat_infilt = ConfigTrck.read<bool>("Ts_fGWlat_infilt");
      RepTs_fGWlat_soil1 = ConfigTrck.read<bool>("Ts_fGWlat_soil1");
      RepTs_fGWlat_soil2 = ConfigTrck.read<bool>("Ts_fGWlat_soil2");
      RepTs_fGWlat_soilUp = ConfigTrck.read<bool>("Ts_fGWlat_soilUp");
      RepTs_fGWlat_soil3 = ConfigTrck.read<bool>("Ts_fGWlat_soil3");
      RepTs_fGWlat_soilAv = ConfigTrck.read<bool>("Ts_fGWlat_soilAv");
      RepTs_fGWlat_GWall = ConfigTrck.read<bool>("Ts_fGWlat_groundwater");
      RepTs_fGWlat_GWtop = ConfigTrck.read<bool>("Ts_fGWlat_watertable");
      RepTs_fGWlat_evapS = ConfigTrck.read<bool>("Ts_fGWlat_evapS");
      RepTs_fGWlat_evapS_sum = ConfigTrck.read<bool>("Ts_fGWlat_evapS_sum");
      RepTs_fGWlat_evapT = ConfigTrck.read<bool>("Ts_fGWlat_evapT");
      RepTs_fGWlat_evapT_sum = ConfigTrck.read<bool>("Ts_fGWlat_evapT_sum");
      RepTs_fGWlat_GW1toChn = ConfigTrck.read<bool>("Ts_fGWlat_GWseepageL1toChn");
      RepTs_fGWlat_GW2toChn = ConfigTrck.read<bool>("Ts_fGWlat_GWseepageL2toChn");
      RepTs_fGWlat_GW3toChn = ConfigTrck.read<bool>("Ts_fGWlat_GWseepageL3toChn");
      RepTs_fGWlat1_SrftoChn = ConfigTrck.read<bool>("Ts_fGWlat_SrftoChn");
      RepTs_fGWlat_MW1 = ConfigTrck.read<bool>("Ts_fGWlat_soil1_MobileWater");
      RepTs_fGWlat_MW2 = ConfigTrck.read<bool>("Ts_fGWlat_soil2_MobileWater");
      RepTs_fGWlat_TB1 = ConfigTrck.read<bool>("Ts_fGWlat_soil1_TightlyBound");
      RepTs_fGWlat_TB2 = ConfigTrck.read<bool>("Ts_fGWlat_soil2_TightlyBound");
    }

    if(sw_fGWlat1){

      // Report maps
      Rep_fGWlat1_ponding = ConfigTrck.read<bool>("Rep_fGWlat1_ponding");
      Rep_fGWlat1_channel = ConfigTrck.read<bool>("Rep_fGWlat1_channel");
      Rep_fGWlat1_infilt = ConfigTrck.read<bool>("Rep_fGWlat1_infilt");
      Rep_fGWlat1_soil1 = ConfigTrck.read<bool>("Rep_fGWlat1_soil1");
      Rep_fGWlat1_soil2 = ConfigTrck.read<bool>("Rep_fGWlat1_soil2");
      Rep_fGWlat1_soilUp = ConfigTrck.read<bool>("Rep_fGWlat1_soilUp");
      Rep_fGWlat1_soil3 = ConfigTrck.read<bool>("Rep_fGWlat1_soil3");
      Rep_fGWlat1_soilAv = ConfigTrck.read<bool>("Rep_fGWlat1_soilAv");
      Rep_fGWlat1_GWall = ConfigTrck.read<bool>("Rep_fGWlat1_groundwater");
      Rep_fGWlat1_GWtop = ConfigTrck.read<bool>("Rep_fGWlat1_watertable");
      Rep_fGWlat1_evapS = ConfigTrck.read<bool>("Rep_fGWlat1_evapS");
      Rep_fGWlat1_evapS_sum = ConfigTrck.read<bool>("Rep_fGWlat1_evapS_sum");
      Rep_fGWlat1_evapT = ConfigTrck.read<bool>("Rep_fGWlat1_evapT");
      Rep_fGWlat1_evapT_sum = ConfigTrck.read<bool>("Rep_fGWlat1_evapT_sum");
      Rep_fGWlat1_GW1toChn = ConfigTrck.read<bool>("Rep_fGWlat1_GWseepageL1toChn");
      Rep_fGWlat1_GW2toChn = ConfigTrck.read<bool>("Rep_fGWlat1_GWseepageL2toChn");
      Rep_fGWlat1_GW3toChn = ConfigTrck.read<bool>("Rep_fGWlat1_GWseepageL3toChn");
      Rep_fGWlat1_SrftoChn = ConfigTrck.read<bool>("Rep_fGWlat1_SrftoChn");
      Rep_fGWlat1_MW1 = ConfigTrck.read<bool>("Rep_fGWlat1_soil1_MobileWater");
      Rep_fGWlat1_MW2 = ConfigTrck.read<bool>("Rep_fGWlat1_soil2_MobileWater");
      Rep_fGWlat1_TB1 = ConfigTrck.read<bool>("Rep_fGWlat1_soil1_TightlyBound");
      Rep_fGWlat1_TB2 = ConfigTrck.read<bool>("Rep_fGWlat1_soil2_TightlyBound");
      // Report time series
      RepTs_fGWlat1_ponding = ConfigTrck.read<bool>("Ts_fGWlat1_ponding");
      RepTs_fGWlat1_channel = ConfigTrck.read<bool>("Ts_fGWlat1_channel");
      RepTs_fGWlat1_infilt = ConfigTrck.read<bool>("Ts_fGWlat1_infilt");
      RepTs_fGWlat1_soil1 = ConfigTrck.read<bool>("Ts_fGWlat1_soil1");
      RepTs_fGWlat1_soil2 = ConfigTrck.read<bool>("Ts_fGWlat1_soil2");
      RepTs_fGWlat1_soilUp = ConfigTrck.read<bool>("Ts_fGWlat1_soilUp");
      RepTs_fGWlat1_soil3 = ConfigTrck.read<bool>("Ts_fGWlat1_soil3");
      RepTs_fGWlat1_soilAv = ConfigTrck.read<bool>("Ts_fGWlat1_soilAv");
      RepTs_fGWlat1_GWall = ConfigTrck.read<bool>("Ts_fGWlat1_groundwater");
      RepTs_fGWlat1_GWtop = ConfigTrck.read<bool>("Ts_fGWlat1_watertable");
      RepTs_fGWlat1_evapS = ConfigTrck.read<bool>("Ts_fGWlat1_evapS");
      RepTs_fGWlat1_evapS_sum = ConfigTrck.read<bool>("Ts_fGWlat1_evapS_sum");
      RepTs_fGWlat1_evapT = ConfigTrck.read<bool>("Ts_fGWlat1_evapT");
      RepTs_fGWlat1_evapT_sum = ConfigTrck.read<bool>("Ts_fGWlat1_evapT_sum");
      RepTs_fGWlat1_GW1toChn = ConfigTrck.read<bool>("Ts_fGWlat1_GWseepageL1toChn");
      RepTs_fGWlat1_GW2toChn = ConfigTrck.read<bool>("Ts_fGWlat1_GWseepageL2toChn");
      RepTs_fGWlat1_GW3toChn = ConfigTrck.read<bool>("Ts_fGWlat1_GWseepageL3toChn");
      RepTs_fGWlat1_SrftoChn = ConfigTrck.read<bool>("Ts_fGWlat1_SrftoChn");
      RepTs_fGWlat1_MW1 = ConfigTrck.read<bool>("Ts_fGWlat1_soil1_MobileWater");
      RepTs_fGWlat1_MW2 = ConfigTrck.read<bool>("Ts_fGWlat1_soil2_MobileWater");
      RepTs_fGWlat1_TB1 = ConfigTrck.read<bool>("Ts_fGWlat1_soil1_TightlyBound");
      RepTs_fGWlat1_TB2 = ConfigTrck.read<bool>("Ts_fGWlat1_soil2_TightlyBound");
    }

    if(sw_fGWlat2){

      // Report maps
      Rep_fGWlat2_ponding = ConfigTrck.read<bool>("Rep_fGWlat2_ponding");
      Rep_fGWlat2_channel = ConfigTrck.read<bool>("Rep_fGWlat2_channel");
      Rep_fGWlat2_infilt = ConfigTrck.read<bool>("Rep_fGWlat2_infilt");
      Rep_fGWlat2_soil1 = ConfigTrck.read<bool>("Rep_fGWlat2_soil1");
      Rep_fGWlat2_soil2 = ConfigTrck.read<bool>("Rep_fGWlat2_soil2");
      Rep_fGWlat2_soilUp = ConfigTrck.read<bool>("Rep_fGWlat2_soilUp");
      Rep_fGWlat2_soil3 = ConfigTrck.read<bool>("Rep_fGWlat2_soil3");
      Rep_fGWlat2_soilAv = ConfigTrck.read<bool>("Rep_fGWlat2_soilAv");
      Rep_fGWlat2_GWall = ConfigTrck.read<bool>("Rep_fGWlat2_groundwater");
      Rep_fGWlat2_GWtop = ConfigTrck.read<bool>("Rep_fGWlat2_watertable");
      Rep_fGWlat2_evapS = ConfigTrck.read<bool>("Rep_fGWlat2_evapS");
      Rep_fGWlat2_evapS_sum = ConfigTrck.read<bool>("Rep_fGWlat2_evapS_sum");
      Rep_fGWlat2_evapT = ConfigTrck.read<bool>("Rep_fGWlat2_evapT");
      Rep_fGWlat2_evapT_sum = ConfigTrck.read<bool>("Rep_fGWlat2_evapT_sum");
      Rep_fGWlat2_GW1toChn = ConfigTrck.read<bool>("Rep_fGWlat2_GWseepageL1toChn");
      Rep_fGWlat2_GW2toChn = ConfigTrck.read<bool>("Rep_fGWlat2_GWseepageL2toChn");
      Rep_fGWlat2_GW3toChn = ConfigTrck.read<bool>("Rep_fGWlat2_GWseepageL3toChn");
      Rep_fGWlat2_SrftoChn = ConfigTrck.read<bool>("Rep_fGWlat2_SrftoChn");
      Rep_fGWlat2_MW1 = ConfigTrck.read<bool>("Rep_fGWlat2_soil1_MobileWater");
      Rep_fGWlat2_MW2 = ConfigTrck.read<bool>("Rep_fGWlat2_soil2_MobileWater");
      Rep_fGWlat2_TB1 = ConfigTrck.read<bool>("Rep_fGWlat2_soil1_TightlyBound");
      Rep_fGWlat2_TB2 = ConfigTrck.read<bool>("Rep_fGWlat2_soil2_TightlyBound");
      // Report time series
      RepTs_fGWlat2_ponding = ConfigTrck.read<bool>("Ts_fGWlat2_ponding");
      RepTs_fGWlat2_channel = ConfigTrck.read<bool>("Ts_fGWlat2_channel");
      RepTs_fGWlat2_infilt = ConfigTrck.read<bool>("Ts_fGWlat2_infilt");
      RepTs_fGWlat2_soil1 = ConfigTrck.read<bool>("Ts_fGWlat2_soil1");
      RepTs_fGWlat2_soil2 = ConfigTrck.read<bool>("Ts_fGWlat2_soil2");
      RepTs_fGWlat2_soilUp = ConfigTrck.read<bool>("Ts_fGWlat2_soilUp");
      RepTs_fGWlat2_soil3 = ConfigTrck.read<bool>("Ts_fGWlat2_soil3");
      RepTs_fGWlat2_soilAv = ConfigTrck.read<bool>("Ts_fGWlat2_soilAv");
      RepTs_fGWlat2_GWall = ConfigTrck.read<bool>("Ts_fGWlat2_groundwater");
      RepTs_fGWlat2_GWtop = ConfigTrck.read<bool>("Ts_fGWlat2_watertable");
      RepTs_fGWlat2_evapS = ConfigTrck.read<bool>("Ts_fGWlat2_evapS");
      RepTs_fGWlat2_evapS_sum = ConfigTrck.read<bool>("Ts_fGWlat2_evapS_sum");
      RepTs_fGWlat2_evapT = ConfigTrck.read<bool>("Ts_fGWlat2_evapT");
      RepTs_fGWlat2_evapT_sum = ConfigTrck.read<bool>("Ts_fGWlat2_evapT_sum");
      RepTs_fGWlat2_GW1toChn = ConfigTrck.read<bool>("Ts_fGWlat2_GWseepageL1toChn");
      RepTs_fGWlat2_GW2toChn = ConfigTrck.read<bool>("Ts_fGWlat2_GWseepageL2toChn");
      RepTs_fGWlat2_GW3toChn = ConfigTrck.read<bool>("Ts_fGWlat2_GWseepageL3toChn");
      RepTs_fGWlat2_SrftoChn = ConfigTrck.read<bool>("Ts_fGWlat2_SrftoChn");
      RepTs_fGWlat2_MW1 = ConfigTrck.read<bool>("Ts_fGWlat2_soil1_MobileWater");
      RepTs_fGWlat2_MW2 = ConfigTrck.read<bool>("Ts_fGWlat2_soil2_MobileWater");
      RepTs_fGWlat2_TB1 = ConfigTrck.read<bool>("Ts_fGWlat2_soil1_TightlyBound");
      RepTs_fGWlat2_TB2 = ConfigTrck.read<bool>("Ts_fGWlat2_soil2_TightlyBound");
    }

    if(sw_fGWlat3){

      // Report maps
      Rep_fGWlat3_ponding = ConfigTrck.read<bool>("Rep_fGWlat3_ponding");
      Rep_fGWlat3_channel = ConfigTrck.read<bool>("Rep_fGWlat3_channel");
      Rep_fGWlat3_infilt = ConfigTrck.read<bool>("Rep_fGWlat3_infilt");
      Rep_fGWlat3_soil1 = ConfigTrck.read<bool>("Rep_fGWlat3_soil1");
      Rep_fGWlat3_soil2 = ConfigTrck.read<bool>("Rep_fGWlat3_soil2");
      Rep_fGWlat3_soilUp = ConfigTrck.read<bool>("Rep_fGWlat3_soilUp");
      Rep_fGWlat3_soil3 = ConfigTrck.read<bool>("Rep_fGWlat3_soil3");
      Rep_fGWlat3_soilAv = ConfigTrck.read<bool>("Rep_fGWlat3_soilAv");
      Rep_fGWlat3_GWall = ConfigTrck.read<bool>("Rep_fGWlat3_groundwater");
      Rep_fGWlat3_GWtop = ConfigTrck.read<bool>("Rep_fGWlat3_watertable");
      Rep_fGWlat3_evapS = ConfigTrck.read<bool>("Rep_fGWlat3_evapS");
      Rep_fGWlat3_evapS_sum = ConfigTrck.read<bool>("Rep_fGWlat3_evapS_sum");
      Rep_fGWlat3_evapT = ConfigTrck.read<bool>("Rep_fGWlat3_evapT");
      Rep_fGWlat3_evapT_sum = ConfigTrck.read<bool>("Rep_fGWlat3_evapT_sum");
      Rep_fGWlat3_GW1toChn = ConfigTrck.read<bool>("Rep_fGWlat3_GWseepageL1toChn");
      Rep_fGWlat3_GW2toChn = ConfigTrck.read<bool>("Rep_fGWlat3_GWseepageL2toChn");
      Rep_fGWlat3_GW3toChn = ConfigTrck.read<bool>("Rep_fGWlat3_GWseepageL3toChn");
      Rep_fGWlat3_SrftoChn = ConfigTrck.read<bool>("Rep_fGWlat3_SrftoChn");
      Rep_fGWlat3_MW1 = ConfigTrck.read<bool>("Rep_fGWlat3_soil1_MobileWater");
      Rep_fGWlat3_MW2 = ConfigTrck.read<bool>("Rep_fGWlat3_soil2_MobileWater");
      Rep_fGWlat3_TB1 = ConfigTrck.read<bool>("Rep_fGWlat3_soil1_TightlyBound");
      Rep_fGWlat3_TB2 = ConfigTrck.read<bool>("Rep_fGWlat3_soil2_TightlyBound");
      // Report time series
      RepTs_fGWlat3_ponding = ConfigTrck.read<bool>("Ts_fGWlat3_ponding");
      RepTs_fGWlat3_channel = ConfigTrck.read<bool>("Ts_fGWlat3_channel");
      RepTs_fGWlat3_infilt = ConfigTrck.read<bool>("Ts_fGWlat3_infilt");
      RepTs_fGWlat3_soil1 = ConfigTrck.read<bool>("Ts_fGWlat3_soil1");
      RepTs_fGWlat3_soil2 = ConfigTrck.read<bool>("Ts_fGWlat3_soil2");
      RepTs_fGWlat3_soilUp = ConfigTrck.read<bool>("Ts_fGWlat3_soilUp");
      RepTs_fGWlat3_soil3 = ConfigTrck.read<bool>("Ts_fGWlat3_soil3");
      RepTs_fGWlat3_soilAv = ConfigTrck.read<bool>("Ts_fGWlat3_soilAv");
      RepTs_fGWlat3_GWall = ConfigTrck.read<bool>("Ts_fGWlat3_groundwater");
      RepTs_fGWlat3_GWtop = ConfigTrck.read<bool>("Ts_fGWlat3_watertable");
      RepTs_fGWlat3_evapS = ConfigTrck.read<bool>("Ts_fGWlat3_evapS");
      RepTs_fGWlat3_evapS_sum = ConfigTrck.read<bool>("Ts_fGWlat3_evapS_sum");
      RepTs_fGWlat3_evapT = ConfigTrck.read<bool>("Ts_fGWlat3_evapT");
      RepTs_fGWlat3_evapT_sum = ConfigTrck.read<bool>("Ts_fGWlat3_evapT_sum");
      RepTs_fGWlat3_GW1toChn = ConfigTrck.read<bool>("Ts_fGWlat3_GWseepageL1toChn");
      RepTs_fGWlat3_GW2toChn = ConfigTrck.read<bool>("Ts_fGWlat3_GWseepageL2toChn");
      RepTs_fGWlat3_GW3toChn = ConfigTrck.read<bool>("Ts_fGWlat3_GWseepageL3toChn");
      RepTs_fGWlat3_SrftoChn = ConfigTrck.read<bool>("Ts_fGWlat3_SrftoChn");
      RepTs_fGWlat3_MW1 = ConfigTrck.read<bool>("Ts_fGWlat3_soil1_MobileWater");
      RepTs_fGWlat3_MW2 = ConfigTrck.read<bool>("Ts_fGWlat3_soil2_MobileWater");
      RepTs_fGWlat3_TB1 = ConfigTrck.read<bool>("Ts_fGWlat3_soil1_TightlyBound");
      RepTs_fGWlat3_TB2 = ConfigTrck.read<bool>("Ts_fGWlat3_soil2_TightlyBound");
    }

    if(sw_fGWseep){

      // Report maps
      Rep_fGWseep_channel = ConfigTrck.read<bool>("Rep_fGWseep_channel");
      Rep_fGWseep_GW1toChn = ConfigTrck.read<bool>("Rep_fGWseep_GWseepageL1toChn");
      Rep_fGWseep_GW2toChn = ConfigTrck.read<bool>("Rep_fGWseep_GWseepageL2toChn");
      Rep_fGWseep_GW3toChn = ConfigTrck.read<bool>("Rep_fGWseep_GWseepageL3toChn");
      // Report time series
      RepTs_fGWseep_channel = ConfigTrck.read<bool>("Ts_fGWseep_channel");
      RepTs_fGWseep_GW1toChn = ConfigTrck.read<bool>("Ts_fGWseep_GWseepageL1toChn");
      RepTs_fGWseep_GW2toChn = ConfigTrck.read<bool>("Ts_fGWseep_GWseepageL2toChn");
      RepTs_fGWseep_GW3toChn = ConfigTrck.read<bool>("Ts_fGWseep_GWseepageL3toChn");

    }

    if(sw_fGWseep1){

      // Report maps
      Rep_fGWseep1_channel = ConfigTrck.read<bool>("Rep_fGWseep1_channel");
      Rep_fGWseep1_GW1toChn = ConfigTrck.read<bool>("Rep_fGWseep1_GWseepageL1toChn");
      Rep_fGWseep1_GW2toChn = ConfigTrck.read<bool>("Rep_fGWseep1_GWseepageL2toChn");
      Rep_fGWseep1_GW3toChn = ConfigTrck.read<bool>("Rep_fGWseep1_GWseepageL3toChn");

      // Report time series
      RepTs_fGWseep1_channel = ConfigTrck.read<bool>("Ts_fGWseep1_channel");
      RepTs_fGWseep1_GW1toChn = ConfigTrck.read<bool>("Ts_fGWseep1_GWseepageL1toChn");
      RepTs_fGWseep1_GW2toChn = ConfigTrck.read<bool>("Ts_fGWseep1_GWseepageL2toChn");
      RepTs_fGWseep1_GW3toChn = ConfigTrck.read<bool>("Ts_fGWseep1_GWseepageL3toChn");

    }

    if(sw_fGWseep2){

      // Report maps
      Rep_fGWseep2_channel = ConfigTrck.read<bool>("Rep_fGWseep2_channel");
      Rep_fGWseep2_GW1toChn = ConfigTrck.read<bool>("Rep_fGWseep2_GWseepageL1toChn");
      Rep_fGWseep2_GW2toChn = ConfigTrck.read<bool>("Rep_fGWseep2_GWseepageL2toChn");
      Rep_fGWseep2_GW3toChn = ConfigTrck.read<bool>("Rep_fGWseep2_GWseepageL3toChn");

      // Report time series
      RepTs_fGWseep2_channel = ConfigTrck.read<bool>("Ts_fGWseep2_channel");
      RepTs_fGWseep2_GW1toChn = ConfigTrck.read<bool>("Ts_fGWseep2_GWseepageL1toChn");
      RepTs_fGWseep2_GW2toChn = ConfigTrck.read<bool>("Ts_fGWseep2_GWseepageL2toChn");
      RepTs_fGWseep2_GW3toChn = ConfigTrck.read<bool>("Ts_fGWseep2_GWseepageL3toChn");

    }

    if(sw_fGWseep3){

      // Report maps
      Rep_fGWseep3_channel = ConfigTrck.read<bool>("Rep_fGWseep3_channel");
      Rep_fGWseep3_GW1toChn = ConfigTrck.read<bool>("Rep_fGWseep3_GWseepageL1toChn");
      Rep_fGWseep3_GW2toChn = ConfigTrck.read<bool>("Rep_fGWseep3_GWseepageL2toChn");
      Rep_fGWseep3_GW3toChn = ConfigTrck.read<bool>("Rep_fGWseep3_GWseepageL3toChn");

      // Report time series
      RepTs_fGWseep3_channel = ConfigTrck.read<bool>("Ts_fGWseep3_channel");
      RepTs_fGWseep3_GW1toChn = ConfigTrck.read<bool>("Ts_fGWseep3_GWseepageL1toChn");
      RepTs_fGWseep3_GW2toChn = ConfigTrck.read<bool>("Ts_fGWseep3_GWseepageL2toChn");
      RepTs_fGWseep3_GW3toChn = ConfigTrck.read<bool>("Ts_fGWseep3_GWseepageL3toChn");

    }

  }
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
