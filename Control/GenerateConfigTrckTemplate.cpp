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
 * GenerateConfigTemplateTrck.cpp
 *
 *  Created on: Jan 30, 2018
 *      Author: Sylvain Kuppel
 */

#include  <fstream>
#include <unistd.h>

#include "Sativa.h"

void GenerateConfigTrckTemplate(const char *fn){

  ofstream ofOut;

  try {

    ofOut.open(fn);
    if(!ofOut)
      throw std::ios::failure("Error opening file ");


    ofOut << "# == EcH2O-iso tracking configuration file v3.0 ==" << endl;
    ofOut << "# ----------------                ----------------" << endl;
    ofOut << "# further details can be found at " << endl;
    ofOut << "# http://ech2o-iso.readthedocs.io/en/latest/Keywords.html" << endl << endl;

    ofOut << "# " << endl << "# Units (inputs and outputs): " << endl;
    ofOut << "# - Deuterium ratios (d2H):        permille" << endl;
    ofOut << "# - Oxygen 18 ratios (d18O):       permille" << endl;
    ofOut << "# - Chloride concentrations (cCl): mg.L-1" << endl;
    ofOut << "# - Water age:                     days" << endl ;
    ofOut << "# - Artificial tracers (f*):      fraction" << endl << endl;

    ofOut << "## Boolean switches for tracking" << endl;
    ofOut << "water_2H = 1 # Deuterium" << endl;
    ofOut << "water_18O = 0 # Oxygen-18" << endl;
    ofOut << "water_Cl = 0 # Chloride" << endl;
    ofOut << "water_Age = 1 # Water age" << endl;
    ofOut << "water_fMelt = 1 # fraction of snowmelt water" << endl ;
    ofOut << "water_fGWlat = 1 # fraction of water that once laterally flowed (gw in L1, L2 or L3)" << endl;
    ofOut << "water_fGWlat1 = 0 # fraction of water that once laterally flowed in L1 (gw)" << endl ;
    ofOut << "water_fGWlat2 = 0 # fraction of water that once laterally flowed in L2 (gw)" << endl ;
    ofOut << "water_fGWlat3 = 0 # fraction of water that once laterally flowed in L3 (gw)" << endl ;
    ofOut << "water_fGWseep = 1 # fraction of stream water that once seeped from GW (L1, L2 or L3)" << endl ;
    ofOut << "water_fGWseep1 = 0 # fraction of stream water that once seeped from GW (L1)" << endl ;
    ofOut << "water_fGWseep2 = 0 # fraction of stream water that once seeped from GW (L2)" << endl ;
    ofOut << "water_fGWseep3 = 0 # fraction of stream water that once seeped from GW (L3)" << endl << endl ;

    ofOut << "# Isotopic fractionation from soil evaporation" << endl;
    ofOut << "water_frac = 1" << endl ;
    ofOut << "# Two-pore domain conceptualization in the soil" << endl;
    ofOut << "water_two-pore_domain = 0" << endl << endl;

    ofOut << "# Approach for full mixing" << endl;
    ofOut << "# 0--> mixing computation uses Vres(t) and Cres(t+1)" << endl;
    ofOut << "# 1--> mixing computation uses (Cres(t)+Cres(t+1))/2, and " << endl;
    ofOut << "#  useful volume = (Vres(t)+Fin+max(0,Vres(t)-Fout))/2 (still ignore storage limitations if Fin or Fout large)" << endl;
    ofOut << "Mixing_mode = 1" << endl << endl ;

    ofOut << "## Toggles switches (only used of water_frac = 1)" << endl;
    ofOut << "# Surface relative humidity - taking into account air space between pores" << endl;
    ofOut << "# 0--> soilRH=1, 1--> soilRH follows Lee and Pielke 1992 (consistent with the evaporation routine)"<< endl;
    ofOut << "# 2--> soilRH follows Sorderberg et al. (2012)" << endl;
    ofOut << "Fractionation_surface_relhum = 1" << endl;
    ofOut << "# Turbulent factor in kinetic fractionation (n)" << endl;
    ofOut << "# 0--> n=1, 1--> n depends on soil water content, following Mathieu and Bariac (1996)" << endl;
    ofOut << "Fractionation_turbulent_factor = 1" << endl;
    ofOut << "# Ratio of isotope diffusivity" << endl;
    ofOut << "# 0--> Di/D = 0.9757 (2H) and 0.9727 (18O), from Merlivat (1978)" << endl;
    ofOut << "# 1--> Di/D = 0.9877 (2H) and 0.9859 (18O), from Vogt (1976)" << endl;
    ofOut << "# 2--> Empirical model by Merlivat and Jouzel (1979) adapted by Haese et al. (2013)" << endl;
    ofOut << "Fractionation_kinetic_diffusion = 0" << endl ;
    ofOut << "# Method for retrieving isotopic signature of ambient air" << endl;
    ofOut << "# 0--> From precipitation, assuming isotopic equilibrium (Gat, 1995; Gibson and Reid, 2014)" << endl;
    ofOut << "# 1--> From specific forcing file (see d*_air keywords below)" << endl;
    ofOut << "Signature_air_moisture = 0" << endl << endl ;

    ofOut << "# -- Inputs files (only necessary if the corresponding switch is =1)" << endl;
    ofOut << "#" << endl;
    ofOut << "# Climate input for isotopes" << endl;
    ofOut << "# bin files to be contained in folder pointed by Clim_Maps_Folder (see main config file)" << endl;
    ofOut << "# Precipitation signatures" << endl ;
    ofOut << "d2H_precip = d2H_precip.bin" << endl;
    ofOut << "d18O_precip = d18O_precip.bin" << endl;
    ofOut << "cCl_precip = cCl_precip.bin" << endl;
    ofOut << "# If irrigation input activated" << endl ;
    ofOut << "d2H_irrig = d2H_irrig.bin" << endl;
    ofOut << "d18O_irrig = d18O_irrig.bin" << endl;
    ofOut << "cCl_irrig = cCl_irrig.bin" << endl;
    ofOut << "#" << endl;
    ofOut << "# Isotopic signature of ambient air moisture (if evaporation fractionation activated," << endl ;
    ofOut << "# (and not calculated from precipitation signature - related option above = 1)" << endl ;
    ofOut << "d2H_air = d2H.bin" << endl;
    ofOut << "d18O_air = d18O.bin" << endl;
    ofOut << "#" << endl;
    ofOut << "# Domain (where value != NA) where water ages, in order to track transit / residence" << endl;
    ofOut << "# times there only (precipitation / lateral inputs have both age zero)" << endl;
    ofOut << "# (if the file doesn't exist, the whole simulation domain -the DEM- is used by default)" << endl;
    ofOut << "Age_Domain = AgeDomain.map" << endl;
    ofOut << "#" << endl ;
    ofOut << "# Initial states: " << endl;
    ofOut << "# map files to be contained in folder pointed by Maps_Folder (see main config file)" << endl;
    ofOut << "#" << endl;
    ofOut << "init_d2H_snowpack = d2H_snowpack.map" << endl;
    ofOut << "init_d2H_surface = d2H_surface.map" << endl;
    ofOut << "init_d2H_soil1 = d2H_soilL1.map" << endl;
    ofOut << "init_d2H_soil2 = d2H_soilL2.map" << endl;
    ofOut << "init_d2H_soil3 = d2H_soilL3.map" << endl << endl ;
    //ofOut << "init_d2H_groundwater = d2H_groundwater.map" << endl << endl ;

    ofOut << "init_d18O_snowpack = d18O_snowpack.map" << endl;
    ofOut << "init_d18O_surface = d18O_surface.map" << endl;
    ofOut << "init_d18O_soil1 = d18O_soilL1.map" << endl;
    ofOut << "init_d18O_soil2 = d18O_soilL2.map" << endl;
    ofOut << "init_d18O_soil3 = d18O_soilL3.map" << endl << endl ;
    //ofOut << "init_d18O_groundwater = d18O_groundwater.map" << endl << endl;

    ofOut << "init_cCl_snowpack = cCl_snowpack.map" << endl;
    ofOut << "init_cCl_surface = cCl_surface.map" << endl;
    ofOut << "init_cCl_soil1 = cCl_soilL1.map" << endl;
    ofOut << "init_cCl_soil2 = cCl_soilL2.map" << endl;
    ofOut << "init_cCl_soil3 = cCl_soilL3.map" << endl << endl;
    //ofOut << "init_cCl_groundwater = cCl_groundwater.map" << endl << endl;

    ofOut << "init_Age_snowpack = Age_snowpack.map" << endl;
    ofOut << "init_Age_surface = Age_surface.map" << endl;
    ofOut << "init_Age_soil1 = Age_soilL1.map" << endl;
    ofOut << "init_Age_soil2 = Age_soilL2.map" << endl;
    ofOut << "init_Age_soil3 = Age_soilL3.map" << endl << endl ;
    //ofOut << "init_Age_groundwater = Age_groundwater.map" << endl << endl;

    ofOut << "init_fMelt_snowpack = fMelt_snowpack.map" << endl;
    ofOut << "init_fMelt_surface = fMelt_surface.map" << endl;
    ofOut << "init_fMelt_soil1 = fMelt_soilL1.map" << endl;
    ofOut << "init_fMelt_soil2 = fMelt_soilL2.map" << endl;
    ofOut << "init_fMelt_soil3 = fMelt_soilL3.map" << endl << endl ;

    ofOut << "init_fGWlat_snowpack = fGWlat_snowpack.map" << endl;
    ofOut << "init_fGWlat_surface = fGWlat_surface.map" << endl;
    ofOut << "init_fGWlat_soil1 = fGWlat_soilL1.map" << endl;
    ofOut << "init_fGWlat_soil2 = fGWlat_soilL2.map" << endl;
    ofOut << "init_fGWlat_soil3 = fGWlat_soilL3.map" << endl << endl ;

    ofOut << "init_fGWlat1_snowpack = fGWlat1_snowpack.map" << endl;
    ofOut << "init_fGWlat1_surface = fGWlat1_surface.map" << endl;
    ofOut << "init_fGWlat1_soil1 = fGWlat1_soilL1.map" << endl;
    ofOut << "init_fGWlat1_soil2 = fGWlat1_soilL2.map" << endl;
    ofOut << "init_fGWlat1_soil3 = fGWlat1_soilL3.map" << endl << endl ;

    ofOut << "init_fGWlat2_snowpack = fGWlat2_snowpack.map" << endl;
    ofOut << "init_fGWlat2_surface = fGWlat2_surface.map" << endl;
    ofOut << "init_fGWlat2_soil1 = fGWlat2_soilL1.map" << endl;
    ofOut << "init_fGWlat2_soil2 = fGWlat2_soilL2.map" << endl;
    ofOut << "init_fGWlat2_soil3 = fGWlat2_soilL3.map" << endl << endl ;

    ofOut << "init_fGWlat3_snowpack = fGWlat3_snowpack.map" << endl;
    ofOut << "init_fGWlat3_surface = fGWlat3_surface.map" << endl;
    ofOut << "init_fGWlat3_soil1 = fGWlat3_soilL1.map" << endl;
    ofOut << "init_fGWlat3_soil2 = fGWlat3_soilL2.map" << endl;
    ofOut << "init_fGWlat3_soil3 = fGWlat3_soilL3.map" << endl << endl ;

    ofOut << "init_fGWseep_snowpack = fGWseep_snowpack.map" << endl;
    ofOut << "init_fGWseep_surface = fGWseep_surface.map" << endl;
    ofOut << "init_fGWseep_soil1 = fGWseep_soilL1.map" << endl;
    ofOut << "init_fGWseep_soil2 = fGWseep_soilL2.map" << endl;
    ofOut << "init_fGWseep_soil3 = fGWseep_soilL3.map" << endl << endl ;

    ofOut << "init_fGWseep1_snowpack = fGWseep1_snowpack.map" << endl;
    ofOut << "init_fGWseep1_surface = fGWseep1_surface.map" << endl;
    ofOut << "init_fGWseep1_soil1 = fGWseep1_soilL1.map" << endl;
    ofOut << "init_fGWseep1_soil2 = fGWseep1_soilL2.map" << endl;
    ofOut << "init_fGWseep1_soil3 = fGWseep1_soilL3.map" << endl << endl ;

    ofOut << "init_fGWseep2_snowpack = fGWseep2_snowpack.map" << endl;
    ofOut << "init_fGWseep2_surface = fGWseep2_surface.map" << endl;
    ofOut << "init_fGWseep2_soil1 = fGWseep2_soilL1.map" << endl;
    ofOut << "init_fGWseep2_soil2 = fGWseep2_soilL2.map" << endl;
    ofOut << "init_fGWseep2_soil3 = fGWseep2_soilL3.map" << endl << endl ;

    ofOut << "init_fGWseep3_snowpack = fGWseep3_snowpack.map" << endl;
    ofOut << "init_fGWseep3_surface = fGWseep3_surface.map" << endl;
    ofOut << "init_fGWseep3_soil1 = fGWseep3_soilL1.map" << endl;
    ofOut << "init_fGWseep3_soil2 = fGWseep3_soilL2.map" << endl;
    ofOut << "init_fGWseep3_soil3 = fGWseep3_soilL3.map" << endl << endl ;

    ofOut << "# Two-pores domain:" << endl;
    ofOut << "# if activated, map of pressure head delimiting the two domains" << endl ;
    ofOut << "MobileWater_Transition_Head = TPD_transition_head.map # in meters of head" << endl << endl ;

    ofOut << "#   " << endl;
    ofOut << "# Report map section " << endl;
    ofOut << "#   " << endl << endl ;


    ofOut << "# If two-pore domain activated  " << endl ;
    ofOut << "Rep_Moisture_MobileWater_L1 = 0" << endl;
    ofOut << "Rep_Moisture_MobileWater_L2 = 0" << endl;
    ofOut << "Rep_Frac_MobileWater_L1 = 0" << endl;
    ofOut << "Rep_Frac_MobileWater_L2 = 0" << endl;
    ofOut << "Rep_Frac_MobileWater_Up = 0" << endl << endl ;

    ofOut << "Rep_d2H_precip = 0" << endl;
    ofOut << "Rep_d2H_irrig = 0" << endl;
    ofOut << "Rep_d2H_air = 0" << endl;
    ofOut << "Rep_d2H_canopy = 0" << endl;
    ofOut << "Rep_d2H_canopy_sum = 0" << endl;
    ofOut << "Rep_d2H_snowpack = 0" << endl;
    ofOut << "Rep_d2H_snowmelt = 0" << endl;
    ofOut << "Rep_d2H_ponding = 0" << endl;
    ofOut << "Rep_d2H_channel = 0" << endl;
    ofOut << "Rep_d2H_infilt = 0" << endl;
    ofOut << "Rep_d2H_soil1 = 0" << endl;
    ofOut << "Rep_d2H_soil2 = 0" << endl;
    ofOut << "Rep_d2H_soilUp = 0" << endl;
    ofOut << "Rep_d2H_soil3 = 0" << endl;
    ofOut << "Rep_d2H_soilAv = 0" << endl;
    ofOut << "Rep_d2H_groundwater = 0" << endl;
    ofOut << "Rep_d2H_watertable = 0" << endl;
    ofOut << "Rep_d2H_evapS = 0" << endl;
    ofOut << "Rep_d2H_evapS_sum = 0" << endl;
    ofOut << "Rep_d2H_evapI = 0" << endl;
    ofOut << "Rep_d2H_evapI_sum = 0" << endl;
    ofOut << "Rep_d2H_evapT = 0" << endl;
    ofOut << "Rep_d2H_evapT_sum = 0" << endl ;
    ofOut << "Rep_d2H_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_d2H_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_d2H_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_d2H_SrftoChn = 0" << endl ;
    ofOut << "Rep_d2H_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_d2H_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_d2H_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_d2H_soil2_TightlyBound = 0" << endl << endl ;

    ofOut << "Rep_d18O_precip = 0" << endl;
    ofOut << "Rep_d18O_irrig = 0" << endl;
    ofOut << "Rep_d18O_air = 0" << endl;
    ofOut << "Rep_d18O_canopy = 0" << endl;
    ofOut << "Rep_d18O_canopy_sum = 0" << endl;
    ofOut << "Rep_d18O_snowpack = 0" << endl;
    ofOut << "Rep_d18O_snowmelt = 0" << endl;
    ofOut << "Rep_d18O_ponding = 0" << endl;
    ofOut << "Rep_d18O_channel = 0" << endl;
    ofOut << "Rep_d18O_infilt = 0" << endl;
    ofOut << "Rep_d18O_soil1 = 0" << endl;
    ofOut << "Rep_d18O_soil2 = 0" << endl;
    ofOut << "Rep_d18O_soilUp = 0" << endl;
    ofOut << "Rep_d18O_soil3 = 0" << endl;
    ofOut << "Rep_d18O_soilAv = 0" << endl;
    ofOut << "Rep_d18O_groundwater = 0" << endl;
    ofOut << "Rep_d18O_watertable = 0" << endl;
    ofOut << "Rep_d18O_evapS = 0" << endl;
    ofOut << "Rep_d18O_evapS_sum = 0" << endl;
    ofOut << "Rep_d18O_evapI = 0" << endl;
    ofOut << "Rep_d18O_evapI_sum = 0" << endl;
    ofOut << "Rep_d18O_evapT = 0" << endl;
    ofOut << "Rep_d18O_evapT_sum = 0" << endl ;
    ofOut << "Rep_d18O_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_d18O_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_d18O_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_d18O_SrftoChn = 0" << endl ;
    ofOut << "Rep_d18O_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_d18O_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_d18O_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_d18O_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Rep_cCl_precip = 0" << endl;
    ofOut << "Rep_cCl_irrig = 0" << endl;
    ofOut << "Rep_cCl_canopy = 0" << endl;
    ofOut << "Rep_cCl_canopy_sum = 0" << endl;
    ofOut << "Rep_cCl_snowpack = 0" << endl;
    ofOut << "Rep_cCl_snowmelt = 0" << endl;
    ofOut << "Rep_cCl_ponding = 0" << endl;
    ofOut << "Rep_cCl_channel = 0" << endl;
    ofOut << "Rep_cCl_infilt = 0" << endl;
    ofOut << "Rep_cCl_soil1 = 0" << endl;
    ofOut << "Rep_cCl_soil2 = 0" << endl;
    ofOut << "Rep_cCl_soilUp = 0" << endl;
    ofOut << "Rep_cCl_soil3 = 0" << endl;
    ofOut << "Rep_cCl_soilAv = 0" << endl;
    ofOut << "Rep_cCl_groundwater = 0" << endl;
    ofOut << "Rep_cCl_watertable = 0" << endl;
    ofOut << "Rep_cCl_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_cCl_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_cCl_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_cCl_SrftoChn = 0" << endl ;
    ofOut << "Rep_cCl_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_cCl_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_cCl_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_cCl_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Rep_Age_canopy = 0" << endl;
    ofOut << "Rep_Age_canopy_sum = 0" << endl;
    ofOut << "Rep_Age_snowpack = 0" << endl;
    ofOut << "Rep_Age_snowmelt = 0" << endl;
    ofOut << "Rep_Age_ponding = 0" << endl;
    ofOut << "Rep_Age_channel = 0" << endl;
    ofOut << "Rep_Age_infilt = 0" << endl;
    ofOut << "Rep_Age_soil1 = 0" << endl;
    ofOut << "Rep_Age_soil2 = 0" << endl;
    ofOut << "Rep_Age_soilUp = 0" << endl;
    ofOut << "Rep_Age_soil3 = 0" << endl;
    ofOut << "Rep_Age_soilAv = 0" << endl;
    ofOut << "Rep_Age_groundwater = 0" << endl;
    ofOut << "Rep_Age_watertable = 0" << endl;
    ofOut << "Rep_Age_evapS = 0" << endl;
    ofOut << "Rep_Age_evapS_sum = 0" << endl;
    ofOut << "Rep_Age_evapI = 0" << endl;
    ofOut << "Rep_Age_evapI_sum = 0" << endl;
    ofOut << "Rep_Age_evapT = 0" << endl;
    ofOut << "Rep_Age_evapT_sum = 0" << endl ;
    ofOut << "Rep_Age_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_Age_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_Age_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_Age_SrftoChn = 0" << endl ;
    ofOut << "Rep_Age_Recharge = 0" << endl ;
    ofOut << "Rep_Age_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_Age_soil2_MobileWater = 0" << endl ;
    //ofOut << "Rep_Age_soilUp_MobileWater = 0" << endl ;
    ofOut << "Rep_Age_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_Age_soil2_TightlyBound = 0" << endl << endl ;
    //ofOut << "Rep_Age_soilUp_TightlyBound = 0" << endl << endl;

    ofOut << "Rep_fMelt_ponding = 0" << endl;
    ofOut << "Rep_fMelt_channel = 0" << endl;
    ofOut << "Rep_fMelt_infilt = 0" << endl;
    ofOut << "Rep_fMelt_soil1 = 0" << endl;
    ofOut << "Rep_fMelt_soil2 = 0" << endl;
    ofOut << "Rep_fMelt_soilUp = 0" << endl;
    ofOut << "Rep_fMelt_soil3 = 0" << endl;
    ofOut << "Rep_fMelt_soilAv = 0" << endl;
    ofOut << "Rep_fMelt_groundwater = 0" << endl;
    ofOut << "Rep_fMelt_watertable = 0" << endl;
    ofOut << "Rep_fMelt_evapS = 0" << endl;
    ofOut << "Rep_fMelt_evapS_sum = 0" << endl;
    ofOut << "Rep_fMelt_evapT = 0" << endl;
    ofOut << "Rep_fMelt_evapT_sum = 0" << endl ;
    ofOut << "Rep_fMelt_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fMelt_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fMelt_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_fMelt_SrftoChn = 0" << endl ;
    ofOut << "Rep_fMelt_Recharge = 0" << endl ;
    ofOut << "Rep_fMelt_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_fMelt_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_fMelt_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_fMelt_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Rep_fGWlat_ponding = 0" << endl;
    ofOut << "Rep_fGWlat_channel = 0" << endl;
    ofOut << "Rep_fGWlat_infilt = 0" << endl;
    ofOut << "Rep_fGWlat_soil1 = 0" << endl;
    ofOut << "Rep_fGWlat_soil2 = 0" << endl;
    ofOut << "Rep_fGWlat_soilUp = 0" << endl;
    ofOut << "Rep_fGWlat_soil3 = 0" << endl;
    ofOut << "Rep_fGWlat_soilAv = 0" << endl;
    ofOut << "Rep_fGWlat_groundwater = 0" << endl;
    ofOut << "Rep_fGWlat_watertable = 0" << endl;
    ofOut << "Rep_fGWlat_evapS = 0" << endl;
    ofOut << "Rep_fGWlat_evapS_sum = 0" << endl;
    ofOut << "Rep_fGWlat_evapT = 0" << endl;
    ofOut << "Rep_fGWlat_evapT_sum = 0" << endl ;
    ofOut << "Rep_fGWlat_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWlat_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWlat_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_fGWlat_SrftoChn = 0" << endl ;
    ofOut << "Rep_fGWlat_Recharge = 0" << endl ;
    ofOut << "Rep_fGWlat_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_fGWlat_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Rep_fGWlat1_ponding = 0" << endl;
    ofOut << "Rep_fGWlat1_channel = 0" << endl;
    ofOut << "Rep_fGWlat1_infilt = 0" << endl;
    ofOut << "Rep_fGWlat1_soil1 = 0" << endl;
    ofOut << "Rep_fGWlat1_soil2 = 0" << endl;
    ofOut << "Rep_fGWlat1_soilUp = 0" << endl;
    ofOut << "Rep_fGWlat1_soil3 = 0" << endl;
    ofOut << "Rep_fGWlat1_soilAv = 0" << endl;
    ofOut << "Rep_fGWlat1_groundwater = 0" << endl;
    ofOut << "Rep_fGWlat1_watertable = 0" << endl;
    ofOut << "Rep_fGWlat1_evapS = 0" << endl;
    ofOut << "Rep_fGWlat1_evapS_sum = 0" << endl;
    ofOut << "Rep_fGWlat1_evapT = 0" << endl;
    ofOut << "Rep_fGWlat1_evapT_sum = 0" << endl ;
    ofOut << "Rep_fGWlat1_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWlat1_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWlat1_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_fGWlat1_SrftoChn = 0" << endl ;
    ofOut << "Rep_fGWlat1_Recharge = 0" << endl ;
    ofOut << "Rep_fGWlat1_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat1_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat1_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_fGWlat1_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Rep_fGWlat2_ponding = 0" << endl;
    ofOut << "Rep_fGWlat2_channel = 0" << endl;
    ofOut << "Rep_fGWlat2_infilt = 0" << endl;
    ofOut << "Rep_fGWlat2_soil1 = 0" << endl;
    ofOut << "Rep_fGWlat2_soil2 = 0" << endl;
    ofOut << "Rep_fGWlat2_soilUp = 0" << endl;
    ofOut << "Rep_fGWlat2_soil3 = 0" << endl;
    ofOut << "Rep_fGWlat2_soilAv = 0" << endl;
    ofOut << "Rep_fGWlat2_groundwater = 0" << endl;
    ofOut << "Rep_fGWlat2_watertable = 0" << endl;
    ofOut << "Rep_fGWlat2_evapS = 0" << endl;
    ofOut << "Rep_fGWlat2_evapS_sum = 0" << endl;
    ofOut << "Rep_fGWlat2_evapT = 0" << endl;
    ofOut << "Rep_fGWlat2_evapT_sum = 0" << endl ;
    ofOut << "Rep_fGWlat2_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWlat2_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWlat2_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_fGWlat2_SrftoChn = 0" << endl ;
    ofOut << "Rep_fGWlat2_Recharge = 0" << endl ;
    ofOut << "Rep_fGWlat2_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat2_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat2_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_fGWlat2_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Rep_fGWlat3_ponding = 0" << endl;
    ofOut << "Rep_fGWlat3_channel = 0" << endl;
    ofOut << "Rep_fGWlat3_infilt = 0" << endl;
    ofOut << "Rep_fGWlat3_soil1 = 0" << endl;
    ofOut << "Rep_fGWlat3_soil2 = 0" << endl;
    ofOut << "Rep_fGWlat3_soilUp = 0" << endl;
    ofOut << "Rep_fGWlat3_soil3 = 0" << endl;
    ofOut << "Rep_fGWlat3_soilAv = 0" << endl;
    ofOut << "Rep_fGWlat3_groundwater = 0" << endl;
    ofOut << "Rep_fGWlat3_watertable = 0" << endl;
    ofOut << "Rep_fGWlat3_evapS = 0" << endl;
    ofOut << "Rep_fGWlat3_evapS_sum = 0" << endl;
    ofOut << "Rep_fGWlat3_evapT = 0" << endl;
    ofOut << "Rep_fGWlat3_evapT_sum = 0" << endl ;
    ofOut << "Rep_fGWlat3_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWlat3_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWlat3_GWseepageL3toChn = 0" << endl ;
    ofOut << "Rep_fGWlat3_SrftoChn = 0" << endl ;
    ofOut << "Rep_fGWlat3_Recharge = 0" << endl ;
    ofOut << "Rep_fGWlat3_soil1_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat3_soil2_MobileWater = 0" << endl ;
    ofOut << "Rep_fGWlat3_soil1_TightlyBound = 0" << endl ;
    ofOut << "Rep_fGWlat3_soil2_TightlyBound = 0" << endl << endl;

    //ofOut << "Rep_fGWseep_ponding = 0" << endl;
    ofOut << "Rep_fGWseep_channel = 0" << endl;
    ofOut << "Rep_fGWseep_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWseep_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWseep_GWseepageL3toChn = 0" << endl << endl ;

    ofOut << "Rep_fGWseep1_channel = 0" << endl;
    ofOut << "Rep_fGWseep1_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWseep1_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWseep1_GWseepageL3toChn = 0" << endl << endl ;

    ofOut << "Rep_fGWseep2_channel = 0" << endl;
    ofOut << "Rep_fGWseep2_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWseep2_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWseep2_GWseepageL3toChn = 0" << endl << endl ;

    ofOut << "Rep_fGWseep3_channel = 0" << endl;
    ofOut << "Rep_fGWseep3_GWseepageL1toChn = 0" << endl ;
    ofOut << "Rep_fGWseep3_GWseepageL2toChn = 0" << endl ;
    ofOut << "Rep_fGWseep3_GWseepageL3toChn = 0" << endl << endl;

    ofOut << "#   " << endl;
    ofOut << "#Report time series section " << endl;
    ofOut << "#(locations specified in TS_mask map, see main config file)" << endl;
    ofOut << "#   " << endl << endl;

    ofOut << "# -- Report time series" << endl << endl;
    ofOut << "# If two-pore domain activated  " << endl ;
    ofOut << "Ts_Moisture_MobileWater_L1 = 0" << endl;
    ofOut << "Ts_Moisture_MobileWater_L2 = 0" << endl;
    ofOut << "Ts_Frac_MobileWater_L1 = 0" << endl;
    ofOut << "Ts_Frac_MobileWater_L2 = 0" << endl;
    ofOut << "Ts_Frac_MobileWater_Up = 0" << endl << endl;

    ofOut << "Ts_d2H_precip = 0" << endl;
    ofOut << "Ts_d2H_irrig = 0" << endl;
    ofOut << "Ts_d2H_air = 0" << endl;
    ofOut << "Ts_d2H_canopy = 0" << endl;
    ofOut << "Ts_d2H_canopy_sum = 0" << endl;
    ofOut << "Ts_d2H_snowpack = 0" << endl;
    ofOut << "Ts_d2H_snowmelt = 0" << endl;
    ofOut << "Ts_d2H_ponding = 0" << endl;
    ofOut << "Ts_d2H_channel = 1" << endl;
    ofOut << "Ts_d2H_infilt = 0" << endl;
    ofOut << "Ts_d2H_soil1 = 1" << endl;
    ofOut << "Ts_d2H_soil2 = 1" << endl;
    ofOut << "Ts_d2H_soilUp = 0" << endl;
    ofOut << "Ts_d2H_soil3 = 0" << endl;
    ofOut << "Ts_d2H_soilAv = 0" << endl;
    ofOut << "Ts_d2H_groundwater = 1" << endl;
    ofOut << "Ts_d2H_watertable = 1" << endl;
    ofOut << "Ts_d2H_evapS = 0" << endl;
    ofOut << "Ts_d2H_evapS_sum = 1" << endl;
    ofOut << "Ts_d2H_evapI = 0" << endl;
    ofOut << "Ts_d2H_evapI_sum = 0" << endl;
    ofOut << "Ts_d2H_evapT = 0" << endl;
    ofOut << "Ts_d2H_evapT_sum = 1" << endl ;
    ofOut << "Ts_d2H_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_d2H_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_d2H_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_d2H_SrftoChn = 0" << endl ;
    ofOut << "Ts_d2H_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_d2H_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_d2H_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_d2H_soil2_TightlyBound = 0" << endl << endl ;

    ofOut << "Ts_d18O_precip = 0" << endl;
    ofOut << "Ts_d18O_irrig = 0" << endl;
    ofOut << "Ts_d18O_air = 0" << endl;
    ofOut << "Ts_d18O_canopy = 0" << endl;
    ofOut << "Ts_d18O_canopy_sum = 0" << endl;
    ofOut << "Ts_d18O_snowpack = 0" << endl;
    ofOut << "Ts_d18O_snowmelt = 0" << endl;
    ofOut << "Ts_d18O_ponding = 0" << endl;
    ofOut << "Ts_d18O_channel = 1" << endl;
    ofOut << "Ts_d18O_infilt = 0" << endl;
    ofOut << "Ts_d18O_soil1 = 1" << endl;
    ofOut << "Ts_d18O_soil2 = 1" << endl;
    ofOut << "Ts_d18O_soilUp = 0" << endl;
    ofOut << "Ts_d18O_soil3 = 0" << endl;
    ofOut << "Ts_d18O_soilAv = 0" << endl;
    ofOut << "Ts_d18O_groundwater = 1" << endl;
    ofOut << "Ts_d18O_watertable = 1" << endl;
    ofOut << "Ts_d18O_evapS = 0" << endl;
    ofOut << "Ts_d18O_evapS_sum = 1" << endl;
    ofOut << "Ts_d18O_evapI = 0" << endl;
    ofOut << "Ts_d18O_evapI_sum = 1" << endl;
    ofOut << "Ts_d18O_evapT = 0" << endl;
    ofOut << "Ts_d18O_evapT_sum = 1" << endl ;
    ofOut << "Ts_d18O_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_d18O_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_d18O_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_d18O_SrftoChn = 0" << endl ;
    ofOut << "Ts_d18O_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_d18O_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_d18O_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_d18O_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Ts_cCl_precip = 0" << endl;
    ofOut << "Ts_cCl_irrig = 0" << endl;
    ofOut << "Ts_cCl_canopy = 0" << endl;
    ofOut << "Ts_cCl_canopy_sum = 0" << endl;
    ofOut << "Ts_cCl_snowpack = 0" << endl;
    ofOut << "Ts_cCl_snowmelt = 0" << endl;
    ofOut << "Ts_cCl_ponding = 0" << endl;
    ofOut << "Ts_cCl_channel = 1" << endl;
    ofOut << "Ts_cCl_infilt = 0" << endl;
    ofOut << "Ts_cCl_soil1 = 1" << endl;
    ofOut << "Ts_cCl_soil2 = 1" << endl;
    ofOut << "Ts_cCl_soilUp = 0" << endl;
    ofOut << "Ts_cCl_soil3 = 0" << endl;
    ofOut << "Ts_cCl_soilAv = 0" << endl;
    ofOut << "Ts_cCl_groundwater = 1" << endl;
    ofOut << "Ts_cCl_watertable = 1" << endl;
    ofOut << "Ts_cCl_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_cCl_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_cCl_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_cCl_SrftoChn = 0" << endl ;
    ofOut << "Ts_cCl_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_cCl_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_cCl_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_cCl_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Ts_Age_canopy = 0" << endl;
    ofOut << "Ts_Age_canopy_sum = 0" << endl;
    ofOut << "Ts_Age_snowpack = 0" << endl;
    ofOut << "Ts_Age_snowmelt = 0" << endl;
    ofOut << "Ts_Age_ponding = 0" << endl;
    ofOut << "Ts_Age_channel = 1" << endl;
    ofOut << "Ts_Age_infilt = 0" << endl;
    ofOut << "Ts_Age_soil1 = 1" << endl;
    ofOut << "Ts_Age_soil2 = 1" << endl;
    ofOut << "Ts_Age_soilUp = 0" << endl;
    ofOut << "Ts_Age_soil3 = 0" << endl;
    ofOut << "Ts_Age_soilAv = 0" << endl;
    ofOut << "Ts_Age_groundwater = 1" << endl;
    ofOut << "Ts_Age_watertable = 1" << endl;
    ofOut << "Ts_Age_evapS = 0" << endl;
    ofOut << "Ts_Age_evapS_sum = 1" << endl;
    ofOut << "Ts_Age_evapI = 0" << endl;
    ofOut << "Ts_Age_evapI_sum = 1" << endl;
    ofOut << "Ts_Age_evapT = 0" << endl;
    ofOut << "Ts_Age_evapT_sum = 1" << endl ;
    ofOut << "Ts_Age_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_Age_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_Age_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_Age_SrftoChn = 0" << endl ;
    ofOut << "Ts_Age_Recharge = 0" << endl ;
    ofOut << "Ts_Age_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_Age_soil2_MobileWater = 0" << endl ;
    //ofOut << "Ts_Age_soilUp_MobileWater = 0" << endl ;
    ofOut << "Ts_Age_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_Age_soil2_TightlyBound = 0" << endl << endl ;
    //ofOut << "Ts_Age_soilUp_TightlyBound = 0" << endl << endl;

    ofOut << "Ts_fMelt_ponding = 0" << endl;
    ofOut << "Ts_fMelt_channel = 1" << endl;
    ofOut << "Ts_fMelt_infilt = 0" << endl;
    ofOut << "Ts_fMelt_soil1 = 1" << endl;
    ofOut << "Ts_fMelt_soil2 = 1" << endl;
    ofOut << "Ts_fMelt_soilUp = 0" << endl;
    ofOut << "Ts_fMelt_soil3 = 0" << endl;
    ofOut << "Ts_fMelt_soilAv = 0" << endl;
    ofOut << "Ts_fMelt_groundwater = 1" << endl;
    ofOut << "Ts_fMelt_watertable = 1" << endl;
    ofOut << "Ts_fMelt_evapS = 0" << endl;
    ofOut << "Ts_fMelt_evapS_sum = 1" << endl;
    ofOut << "Ts_fMelt_evapT = 0" << endl;
    ofOut << "Ts_fMelt_evapT_sum = 1" << endl ;
    ofOut << "Ts_fMelt_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fMelt_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fMelt_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_fMelt_SrftoChn = 0" << endl ;
    ofOut << "Ts_fMelt_Recharge = 0" << endl ;
    ofOut << "Ts_fMelt_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_fMelt_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_fMelt_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_fMelt_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Ts_fGWlat_ponding = 0" << endl;
    ofOut << "Ts_fGWlat_channel = 1" << endl;
    ofOut << "Ts_fGWlat_infilt = 0" << endl;
    ofOut << "Ts_fGWlat_soil1 = 1" << endl;
    ofOut << "Ts_fGWlat_soil2 = 1" << endl;
    ofOut << "Ts_fGWlat_soilUp = 0" << endl;
    ofOut << "Ts_fGWlat_soil3 = 0" << endl;
    ofOut << "Ts_fGWlat_soilAv = 0" << endl;
    ofOut << "Ts_fGWlat_groundwater = 1" << endl;
    ofOut << "Ts_fGWlat_watertable = 1" << endl;
    ofOut << "Ts_fGWlat_evapS = 0" << endl;
    ofOut << "Ts_fGWlat_evapS_sum = 1" << endl;
    ofOut << "Ts_fGWlat_evapT = 0" << endl;
    ofOut << "Ts_fGWlat_evapT_sum = 1" << endl ;
    ofOut << "Ts_fGWlat_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWlat_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWlat_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_fGWlat_SrftoChn = 0" << endl ;
    ofOut << "Ts_fGWlat_Recharge = 0" << endl ;
    ofOut << "Ts_fGWlat_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_fGWlat_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Ts_fGWlat1_ponding = 0" << endl;
    ofOut << "Ts_fGWlat1_channel = 1" << endl;
    ofOut << "Ts_fGWlat1_infilt = 0" << endl;
    ofOut << "Ts_fGWlat1_soil1 = 1" << endl;
    ofOut << "Ts_fGWlat1_soil2 = 1" << endl;
    ofOut << "Ts_fGWlat1_soilUp = 0" << endl;
    ofOut << "Ts_fGWlat1_soil3 = 0" << endl;
    ofOut << "Ts_fGWlat1_soilAv = 0" << endl;
    ofOut << "Ts_fGWlat1_groundwater = 1" << endl;
    ofOut << "Ts_fGWlat1_watertable = 1" << endl;
    ofOut << "Ts_fGWlat1_evapS = 0" << endl;
    ofOut << "Ts_fGWlat1_evapS_sum = 1" << endl;
    ofOut << "Ts_fGWlat1_evapT = 0" << endl;
    ofOut << "Ts_fGWlat1_evapT_sum = 1" << endl ;
    ofOut << "Ts_fGWlat1_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWlat1_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWlat1_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_fGWlat1_SrftoChn = 0" << endl ;
    ofOut << "Ts_fGWlat1_Recharge = 0" << endl ;
    ofOut << "Ts_fGWlat1_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat1_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat1_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_fGWlat1_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Ts_fGWlat2_ponding = 0" << endl;
    ofOut << "Ts_fGWlat2_channel = 1" << endl;
    ofOut << "Ts_fGWlat2_infilt = 0" << endl;
    ofOut << "Ts_fGWlat2_soil1 = 1" << endl;
    ofOut << "Ts_fGWlat2_soil2 = 1" << endl;
    ofOut << "Ts_fGWlat2_soilUp = 0" << endl;
    ofOut << "Ts_fGWlat2_soil3 = 0" << endl;
    ofOut << "Ts_fGWlat2_soilAv = 0" << endl;
    ofOut << "Ts_fGWlat2_groundwater = 1" << endl;
    ofOut << "Ts_fGWlat2_watertable = 1" << endl;
    ofOut << "Ts_fGWlat2_evapS = 0" << endl;
    ofOut << "Ts_fGWlat2_evapS_sum = 1" << endl;
    ofOut << "Ts_fGWlat2_evapT = 0" << endl;
    ofOut << "Ts_fGWlat2_evapT_sum = 1" << endl ;
    ofOut << "Ts_fGWlat2_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWlat2_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWlat2_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_fGWlat2_SrftoChn = 0" << endl ;
    ofOut << "Ts_fGWlat2_Recharge = 0" << endl ;
    ofOut << "Ts_fGWlat2_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat2_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat2_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_fGWlat2_soil2_TightlyBound = 0" << endl << endl;

    ofOut << "Ts_fGWlat3_ponding = 0" << endl;
    ofOut << "Ts_fGWlat3_channel = 1" << endl;
    ofOut << "Ts_fGWlat3_infilt = 0" << endl;
    ofOut << "Ts_fGWlat3_soil1 = 1" << endl;
    ofOut << "Ts_fGWlat3_soil2 = 1" << endl;
    ofOut << "Ts_fGWlat3_soilUp = 0" << endl;
    ofOut << "Ts_fGWlat3_soil3 = 0" << endl;
    ofOut << "Ts_fGWlat3_soilAv = 0" << endl;
    ofOut << "Ts_fGWlat3_groundwater = 1" << endl;
    ofOut << "Ts_fGWlat3_watertable = 1" << endl;
    ofOut << "Ts_fGWlat3_evapS = 0" << endl;
    ofOut << "Ts_fGWlat3_evapS_sum = 1" << endl;
    ofOut << "Ts_fGWlat3_evapT = 0" << endl;
    ofOut << "Ts_fGWlat3_evapT_sum = 1" << endl ;
    ofOut << "Ts_fGWlat3_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWlat3_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWlat3_GWseepageL3toChn = 0" << endl ;
    ofOut << "Ts_fGWlat3_SrftoChn = 0" << endl ;
    ofOut << "Ts_fGWlat3_Recharge = 0" << endl ;
    ofOut << "Ts_fGWlat3_soil1_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat3_soil2_MobileWater = 0" << endl ;
    ofOut << "Ts_fGWlat3_soil1_TightlyBound = 0" << endl ;
    ofOut << "Ts_fGWlat3_soil2_TightlyBound = 0" << endl << endl;

    //ofOut << "Ts_fGWseep_ponding = 0" << endl;
    ofOut << "Ts_fGWseep_channel = 1" << endl;
    ofOut << "Ts_fGWseep_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWseep_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWseep_GWseepageL3toChn = 0" << endl << endl ;

    ofOut << "Ts_fGWseep1_channel = 1" << endl;
    ofOut << "Ts_fGWseep1_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWseep1_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWseep1_GWseepageL3toChn = 0" << endl << endl ;

    ofOut << "Ts_fGWseep2_channel = 1" << endl;
    ofOut << "Ts_fGWseep2_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWseep2_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWseep2_GWseepageL3toChn = 0" << endl << endl ;

    ofOut << "Ts_fGWseep3_channel = 0" << endl;
    ofOut << "Ts_fGWseep3_GWseepageL1toChn = 0" << endl ;
    ofOut << "Ts_fGWseep3_GWseepageL2toChn = 0" << endl ;
    ofOut << "Ts_fGWseep3_GWseepageL3toChn = 0" << endl << endl;

   if (ofOut)
	   ofOut.close();
}
catch(const std::exception &e){
	cout << "Failure writing configuration template file with  " << e.what() << endl;
	exit(EXIT_FAILURE);
}
}
