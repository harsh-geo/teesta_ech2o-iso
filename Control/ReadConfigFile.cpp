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
 * initConf.cpp
 *
 *  Created on: Oct 13, 2009
 *      Author: Marco Maneta
 *
 *      Reads the configuration file (default name 'config.ini')
 *      and places the file names and control data in the Control object
 */
#include <stdexcept>   // for exception, runtime_error, out_of_range
#include <iostream>
#include <sys/stat.h>
#include <stdlib.h>
#include "ConfigFile.h"
#include "InitConf.h"
using namespace std;

int Control::ReadConfigFile(string confilename /*= "config.ini"*/)
{

  struct stat info; //needed to check the status of the folders

  try{
    ConfigFile Config(confilename);

    Config.readInto(path_BasinFolder, "Maps_Folder");
    //check for slash \ at the end of the path string and if there is none appends it
    if(path_BasinFolder.at(path_BasinFolder.length()-1) != '/')
      path_BasinFolder.append("/");
    if(stat(path_BasinFolder.c_str(), &info)!=0)
      throw std::runtime_error(string("Folder not found: ") + path_BasinFolder);

    Config.readInto(path_ClimMapsFolder, "Clim_Maps_Folder");
    if(path_ClimMapsFolder.at(path_ClimMapsFolder.length()-1) != '/')
      path_ClimMapsFolder.append("/");
    if(stat(path_ClimMapsFolder.c_str(), &info)!=0)
      throw std::runtime_error(string("Folder not found: ") + path_ClimMapsFolder);

    Config.readInto(path_ResultsFolder, "Output_Folder");
    if(path_ResultsFolder.at(path_ResultsFolder.length()-1) != '/')
      path_ResultsFolder.append("/");
    if(stat(path_ResultsFolder.c_str(), &info)!=0)
      throw std::runtime_error(string("Folder not found: ") + path_ResultsFolder);

    sw_reinfilt = Config.read<bool>("Reinfiltration");
    sw_channel = Config.read<bool>("Channel");
    sw_channel_infilt = Config.read<bool>("Channel_Infiltration");
    sw_lat_exit = Config.read<bool>("Lateral_Exit");

    toggle_fRWU = Config.read<bool>("Uptake_Profile_opt");
    sw_dyn_RWU = Config.read<bool>("Root_Uptake_Redistribution");

    toggle_Ksat = Config.read<int>("Hydraulic_Conductivity_profile");
    toggle_Poros = Config.read<int>("Porosity_profile");
    sw_zPTF = Config.read<bool>("Pedotransfer_Parameters_profile");

    // Vegetation dynamics
    toggle_veg_dyn = Config.read<int>("Vegetation_dynamics");
    if(toggle_veg_dyn == 2)
      Config.readInto(fn_LAI_timeseries, "TimeSeries_LAI");

    Config.readInto(MapOutputType, "Map_Output_Format");
    if(MapOutputType.compare("pcraster") and MapOutputType.compare("netcdf"))
      cout << "WARNING: output map format option should be 'netcdf' or 'pcraster'" << endl ;

    Config.readInto(TsOutputType, "Ts_Output_Format");
    if(TsOutputType.compare("pcraster") and TsOutputType.compare("netcdf"))
      cout << "WARNING: output time series format option should be 'netcdf' or 'pcraster'" << endl ;

    // Tracking
    sw_trck = Config.read<bool>("Tracking");
    // If there is water tracking, another config file will be read
    if(sw_trck){
      Config.readInto(fn_tracking, "TrackingConfig");
      ReadConfigTrck(fn_tracking, MapOutputType, TsOutputType);
      cout <<"+ Water tracking is activated: "<< fn_tracking << " read ok... " << "\n";
    }

    //toggle_soil_water_profile = Config.read<int>("Soil_water_profile_opt");
    toggle_ra = Config.read<int>("Aerodyn_resist_opt");
    toggle_rs = Config.read<int>("Soil_resistance_opt");

    starttime = Config.read<float>("Simul_start");
    endtime = Config.read<float>("Simul_end");
    dt = Config.read<float>("Simul_tstep");
    BC_dt = Config.read<float>("Clim_input_tstep");

    report_times = Config.read<float>("Report_interval");
    if(report_times < dt){
      cout << "WARNING: Report time step less than simulation time step. Changing report time step to simulation time step" << endl;
      report_times = dt;
    }

    reportMap_times = Config.read<float>("ReportMap_interval");
    if(reportMap_times < dt){
      cout << "WARNING: ReportMap time step less than simulation time step. Changing reportMap time step to simulation time step" << endl;
      reportMap_times = dt;
    }

    reportMap_start = Config.read<float>("ReportMap_starttime");

    Config.readInto(MapType, "MapTypes" );
    Config.readInto(ForestStateVarsInputType, "Species_State_Variable_Input_Method");

    NumSpecs = Config.read<int>("Number_of_Species");

    Config.readInto(fn_dem, "DEM");
    Config.readInto(fn_climzones, "ClimateZones");
    Config.readInto(fn_patches, "ForestPatches");

    Config.readInto(fn_soildepth, "Soil_depth");
    Config.readInto(fn_depth_layer1, "Depth_soil_layer_1");
    Config.readInto(fn_depth_layer2, "Depth_soil_layer_2");
    //Config.readInto(fn_root_fraction_lay1, "Fraction_roots_soil_layer_1");
    //Config.readInto(fn_root_fraction_lay2, "Fraction_roots_soil_layer_2");
    //Config.readInto(fn_Kroot, "Root_profile_coeff");

    Config.readInto(fn_Ksat0, "Horiz_Hydraulic_Conductivity");
    if(toggle_Ksat==1)
      Config.readInto(fn_kKsat, "Horiz_Hydraulic_Conductivity_Profile_Coeff");
    if(toggle_Ksat==2){
      Config.readInto(fn_KsatL2, "Horiz_Hydraulic_Conductivity_Layer2");
      Config.readInto(fn_KsatL3, "Horiz_Hydraulic_Conductivity_Layer3");
    }
    Config.readInto(fn_kvkh, "Vert_Horz_Anis_ratio");
    if(toggle_Ksat==1 or toggle_Ksat==2){
      Config.readInto(fn_kvkhL2, "Vert_Horz_Anis_ratio_Layer2");
      Config.readInto(fn_kvkhL3, "Vert_Horz_Anis_ratio_Layer3");
    }
    Config.readInto(fn_randrough, "Terrain_Random_Roughness");
    Config.readInto(fn_slope, "Slope");
    Config.readInto(fn_poros0, "Porosity");
    Config.readInto(fn_theta_r, "Residual_soil_moisture");
    if(toggle_Poros == 1)
      Config.readInto(fn_kporos, "Porosity_Profile_Coeff");
    if(toggle_Poros == 2){
      Config.readInto(fn_porosL2, "Porosity_Layer2");
      Config.readInto(fn_porosL3, "Porosity_Layer3");
      //Config.readInto(fn_theta_rL2, "Residual_soil_moisture_Layer2");
      //Config.readInto(fn_theta_rL3, "Residual_soil_moisture_Layer3");
    }
    Config.readInto(fn_psi_ae, "Air_entry_pressure");
    Config.readInto(fn_BClambda, "Brooks_Corey_lambda");
    if(sw_zPTF){
        Config.readInto(fn_psi_aeL2, "Air_entry_pressure_Layer2");
        Config.readInto(fn_psi_aeL3, "Air_entry_pressure_Layer3");
        Config.readInto(fn_BClambdaL2, "Brooks_Corey_lambda_Layer2");
        Config.readInto(fn_BClambdaL3, "Brooks_Corey_lambda_Layer3");
        Config.readInto(fn_theta_rL2, "Residual_soil_moisture_Layer2");
        Config.readInto(fn_theta_rL3, "Residual_soil_moisture_Layer3");
    }

    Config.readInto(fn_paramWc, "Veget_water_use_param1");
    Config.readInto(fn_paramWp, "Veget_water_use_param2");
    Config.readInto(fn_snowCf, "Snow_Melt_Coeff");

    snow_rain_temp = Config.read<float>("Snow_rain_temp_threshold");
    Config.readInto(fn_isohyet, "Isohyet_map");
    Config.readInto(fn_Ldown, "IncomingLongWave");
    Config.readInto(fn_Sdown, "IncomingShortWave");
    Config.readInto(fn_temp, "AirTemperature");
    Config.readInto(fn_maxTemp, "MaxAirTemp");
    Config.readInto(fn_minTemp, "MinAirTemp");
    Config.readInto(fn_precip, "Precipitation");
    Config.readInto(fn_rel_humid, "RelativeHumidity");
    Config.readInto(fn_wind_speed, "WindSpeed");

    Config.readInto(fn_ldd, "local_drain_direc");
    Config.readInto(fn_chwidth, "channel_width");
    if(sw_channel){
      Config.readInto(fn_chgw1param, "channel_gw_transfer_param_Layer1");
      Config.readInto(fn_chgw2param, "channel_gw_transfer_param_Layer2");
      Config.readInto(fn_chgw3param, "channel_gw_transfer_param_Layer3");
      Config.readInto(fn_chmanningn, "mannings_n");
    }

    /*Basin state variables section*/
    Config.readInto(fn_swe, "snow_water_equivalent");
    Config.readInto(fn_albedo, "Albedo");
    Config.readInto(fn_emiss, "Surface_emissivity");
    Config.readInto(fn_soilheatcap, "Dry_Soil_Heat_Capacity");
    Config.readInto(fn_soilthermcond, "Dry_Soil_Therm_Cond");
    Config.readInto(fn_dampdepth, "Damping_depth");
    Config.readInto(fn_tempdamp, "Temp_at_damp_depth");

    // INitial state
    Config.readInto(fn_streamflow, "Streamflow");
    Config.readInto(fn_soilmoist, "Soil_moisture_1");
    Config.readInto(fn_soilmoist2, "Soil_moisture_2");
    Config.readInto(fn_soilmoist3, "Soil_moisture_3");
    Config.readInto(fn_bedrock_leak, "Soil_bedrock_leakance");

    Config.readInto(fn_soiltemp, "Soil_temperature");

    Config.readInto(fn_paramtable, "Species_Parameters");

    if(!ForestStateVarsInputType.compare("tables")){
      Config.readInto(fn_proptable, "Species_Proportion_Table");
      Config.readInto(fn_LAItable, "Species_LAI_Table");
      Config.readInto(fn_AGEtable, "Species_AGE_Table");
      Config.readInto(fn_BasalAreatable, "Species_BasalArea_Table");
      Config.readInto(fn_Heighttable, "Species_Height_table");
      Config.readInto(fn_RootMasstable, "Species_RootMass_table");
      Config.readInto(fn_StemDenstable, "Species_StemDensity_Table");
    }

    // Netcdf output map and time series
    if(!MapOutputType.compare("netcdf")){
      Config.readInto(fn_outMaps_clim, "outMaps_Climate");
      Config.readInto(fn_outMaps_hydroS, "outMaps_Hydro_Storage");
      Config.readInto(fn_outMaps_hydroQ, "outMaps_Hydro_Fluxes");
      Config.readInto(fn_outMaps_hydroQacc, "outMaps_Cumulated_Hydro_Fluxes");
      Config.readInto(fn_outMaps_energy, "outMaps_Energy_Balance");
      Config.readInto(fn_outMaps_vegetation, "outMaps_Vegetation_State");
    }
    if(!TsOutputType.compare("netcdf"))
      Config.readInto(fn_outTs_base, "outTimeSeries_base");

    // Set t_step (could not do it before reading config file with dt !)
    current_t_step = current_ts_count * dt;

    Rep_VegSummary = Config.read<bool>("Report_Vegetation_Summary");
    Rep_Long_Rad_Down = Config.read<bool>("Report_Long_Rad_Down");
    Rep_Short_Rad_Down = Config.read<bool>("Report_Short_Rad_Down");
    Rep_Precip = Config.read<bool>("Report_Precip");
    Rep_Rel_Humidity = Config.read<bool>("Report_Rel_Humidity");
    Rep_Wind_Speed = Config.read<bool>("Report_Wind_Speed");
    Rep_AvgAir_Temperature = Config.read<bool>("Report_AvgAir_Temperature");
    Rep_MinAir_Temperature = Config.read<bool>("Report_MinAir_Temperature");
    Rep_MaxAir_Temperature = Config.read<bool>("Report_MaxAir_Temperature");
    Rep_SWE = Config.read<bool>("Report_SWE");
    Rep_Melt = Config.read<bool>("Report_Snowmelt");
    Rep_Infilt_Cap = Config.read<bool>("Report_Infilt_Cap");
    Rep_Streamflow = Config.read<bool>("Report_Streamflow");
    Rep_Saturation_Area = Config.read<bool>("Report_Saturation_Area");
    Rep_Ponding_Storage = Config.read<bool>("Report_Ponding");
    Rep_Channel_Storage = Config.read<bool>("Report_Channel_Storage");
    Rep_Soil_Water_Content_Average = Config.read<bool>("Report_Soil_Water_Content_Average");
    Rep_Soil_Water_Content_12 = Config.read<bool>("Report_Soil_Water_Content_Up");
    Rep_Soil_Water_Content_L1 = Config.read<bool>("Report_Soil_Water_Content_L1");
    Rep_Soil_Water_Content_L2 = Config.read<bool>("Report_Soil_Water_Content_L2");
    Rep_Soil_Water_Content_L3 = Config.read<bool>("Report_Soil_Water_Content_L3");
    Rep_WaterTableDepth = Config.read<bool>("Report_WaterTableDepth");
    Rep_WaterTableDepth2 = Config.read<bool>("Report_WaterTableDepth_perched");
    // Time-constant outputs: only reported once
    Rep_RootZone_in_L1 = Config.read<bool>("Report_RootZone_in_L1");
    Rep_RootZone_in_L2 = Config.read<bool>("Report_RootZone_in_L2");
    Rep_RootZone_in_L3 = Config.read<bool>("Report_RootZone_in_L3");
    Rep_Field_Capacity_L1 = Config.read<bool>("Report_Field_Capacity_L1");
    Rep_Field_Capacity_L2 = Config.read<bool>("Report_Field_Capacity_L2");
    Rep_Field_Capacity_L3 = Config.read<bool>("Report_Field_Capacity_L3");
    //
    Rep_Soil_Sat_Deficit = Config.read<bool>("Report_Soil_Sat_Deficit");
    Rep_Groundwater = Config.read<bool>("Report_Ground_Water");
    Rep_Total_ET = Config.read<bool>("Report_Total_ET");
    Rep_Net_Rad_srf = Config.read<bool>("Report_Surface_Net_Rad");
    Rep_Net_Rad_veg = Config.read<bool>("Report_Vegetation_Net_Rad");
    Rep_Net_Rad_tot = Config.read<bool>("Report_Total_Net_Rad");
    Rep_Latent_Heat_srf = Config.read<bool>("Report_Surface_Latent_Heat");
    Rep_Latent_Heat_veg = Config.read<bool>("Report_Vegetation_Latent_Heat");
    Rep_Latent_Heat_tot = Config.read<bool>("Report_Total_Latent_Heat");
    Rep_Sens_Heat_srf = Config.read<bool>("Report_Surface_Sens_Heat");
    Rep_Sens_Heat_veg = Config.read<bool>("Report_Vegetation_Sens_Heat");
    Rep_Sens_Heat_tot = Config.read<bool>("Report_Total_Sens_Heat");
    Rep_Grnd_Heat = Config.read<bool>("Report_Grnd_Heat");
    Rep_Snow_Heat = Config.read<bool>("Report_Snow_Heat");
    Rep_Soil_Temperature = Config.read<bool>("Report_Soil_Temperature");
    Rep_Skin_Temperature = Config.read<bool>("Report_Skin_Temperature");

    Rep_Transpiration_sum = Config.read<bool>("Report_Transpiration_sum");
    Rep_Transpi_sum_L1 = Config.read<bool>("Report_Transpiration_Layer1");
    Rep_Transpi_sum_L2 = Config.read<bool>("Report_Transpiration_Layer2");
    Rep_Transpi_sum_L3 = Config.read<bool>("Report_Transpiration_Layer3");
    Rep_Einterception_sum = Config.read<bool>("Report_Einterception_sum");
    Rep_Esoil_sum = Config.read<bool>("Report_Esoil_sum");
    Rep_Canopy_Water_Stor_sum = Config.read<bool>("Report_Canopy_Water_Stor_sum");

    Rep_GPP_sum = Config.read<bool>("Report_GPP_sum");
    Rep_NPP_sum = Config.read<bool>("Report_NPP_sum");
    Rep_RootAlloc_sum = Config.read<bool>("Report_Root_Allocation_sum");
    Rep_StemAlloc_sum = Config.read<bool>("Report_Stem_Allocation_sum");
    Rep_LeafAlloc_sum = Config.read<bool>("Report_Leaf_Allocation_sum");
    Rep_RootMass_sum = Config.read<bool>("Report_Root_Biomass_sum");
    Rep_StemMass_sum = Config.read<bool>("Report_Stem_Biomass_sum");
    Rep_LeafMass_sum = Config.read<bool>("Report_Leaf_Biomass_sum");
    Rep_RootDecay_sum = Config.read<bool>("Report_Root_Decay_sum");
    Rep_LeafFall_sum = Config.read<bool>("Report_Leaf_Fall_sum");

    Rep_Veget_frac = Config.read<bool>("Report_Veget_frac");
    Rep_Stem_Density = Config.read<bool>("Report_Stem_Density");
    Rep_RootFrac1Species = Config.read<bool>("Report_RootFracL1_species");
    Rep_RootFrac2Species = Config.read<bool>("Report_RootFracL2_species");
    Rep_Leaf_Area_Index = Config.read<bool>("Report_Leaf_Area_Index");
    Rep_Stand_Age = Config.read<bool>("Report_Stand_Age");
    Rep_Canopy_Conductance = Config.read<bool>("Report_Canopy_Conductance");
    Rep_GPP = Config.read<bool>("Report_GPP");
    Rep_NPP = Config.read<bool>("Report_NPP");
    Rep_Basal_Area = Config.read<bool>("Report_Basal_Area");
    Rep_Tree_Height = Config.read<bool>("Report_Tree_Height");
    Rep_Root_Mass = Config.read<bool>("Report_Root_Mass");
    Rep_Canopy_Temp = Config.read<bool>("Report_Canopy_Temp");
    Rep_Canopy_NetR = Config.read<bool>("Report_Canopy_NetR");
    Rep_Canopy_LE_E = Config.read<bool>("Report_Canopy_LE_E");
    Rep_Canopy_LE_T = Config.read<bool>("Report_Canopy_LE_T");
    Rep_Canopy_Sens_Heat = Config.read<bool>("Report_Canopy_Sens_Heat");
    Rep_Canopy_Water_Stor = Config.read<bool>("Report_Canopy_Water_Stor");
    Rep_ETspecies = Config.read<bool>("Report_species_ET");
    Rep_Transpiration = Config.read<bool>("Report_Transpiration");
    Rep_Einterception = Config.read<bool>("Report_Einterception");
    Rep_Esoil = Config.read<bool>("Report_Esoil");

    // Internal fluxes
    Rep_GW1toChn = Config.read<bool>("Report_GWseepage_Layer1_to_Channel");
    Rep_GW2toChn = Config.read<bool>("Report_GWseepage_Layer2_to_Channel");
    Rep_GW3toChn = Config.read<bool>("Report_GWseepage_Layer3_to_Channel");
    Rep_SrftoChn = Config.read<bool>("Report_Surface_to_Channel");
    Rep_Throughfall = Config.read<bool>("Report_Throughfall");
    Rep_Infilt = Config.read<bool>("Report_Infiltration");
    Rep_Exfilt = Config.read<bool>("Report_Return_Flow_Surface");
    Rep_PercolL2 = Config.read<bool>("Report_Percolation_to_Layer2");
    Rep_ReturnL1 = Config.read<bool>("Report_Return_Flow_to_Layer1");
    Rep_PercolL3 = Config.read<bool>("Report_Percolation_to_Layer3");
    Rep_Recharge = Config.read<bool>("Report_Groundwater_Recharge");
    Rep_Leakage = Config.read<bool>("Report_Leakage_Out_of_System");
    Rep_ReturnL2 = Config.read<bool>("Report_Return_Flow_to_Layer2");
    Rep_LattoSrf = Config.read<bool>("Report_Overland_Inflow");
    Rep_LattoChn = Config.read<bool>("Report_Stream_Inflow");
    Rep_LattoGW1 = Config.read<bool>("Report_Groundwater_Inflow_Layer1");
    Rep_LattoGW2 = Config.read<bool>("Report_Groundwater_Inflow_Layer2");
    Rep_LattoGW3 = Config.read<bool>("Report_Groundwater_Inflow_Layer3");
    Rep_ChntoLat = Config.read<bool>("Report_Stream_Outflow");
    Rep_SrftoLat = Config.read<bool>("Report_Overland_Outflow");
    Rep_GW1toLat = Config.read<bool>("Report_Groundwater_Outflow_Layer1");
    Rep_GW2toLat = Config.read<bool>("Report_Groundwater_Outflow_Layer2");
    Rep_GW3toLat = Config.read<bool>("Report_Groundwater_Outflow_Layer3");
    // Cumulative
    Rep_Infiltacc = Config.read<bool>("Report_Infiltration_acc");
    Rep_Exfiltacc = Config.read<bool>("Report_Return_Flow_Surface_acc");
    Rep_PercolL2acc = Config.read<bool>("Report_Percolation_to_Layer2_acc");
    Rep_ReturnL1acc = Config.read<bool>("Report_Return_Flow_to_Layer1_acc");
    Rep_PercolL3acc = Config.read<bool>("Report_Percolation_to_Layer3_acc");
    Rep_Rechargeacc = Config.read<bool>("Report_Groundwater_Recharge_acc");
    Rep_Leakageacc = Config.read<bool>("Report_Leakage_Out_of_System_acc");
    Rep_ReturnL2acc = Config.read<bool>("Report_Return_Flow_to_Layer2_acc");
    Rep_EvaporationIacc = Config.read<bool>("Report_E_Interception_acc");
    Rep_EvaporationSacc = Config.read<bool>("Report_Soil_Evaporation_acc");
    Rep_EvaporationTacc = Config.read<bool>("Report_Transpiration_acc");
    Rep_TranspiL1acc = Config.read<bool>("Report_Transpiration_Layer1_acc");
    Rep_TranspiL2acc = Config.read<bool>("Report_Transpiration_Layer2_acc");
    Rep_TranspiL3acc = Config.read<bool>("Report_Transpiration_Layer3_acc");
    Rep_LattoSrfacc = Config.read<bool>("Report_Overland_Inflow_acc");
    Rep_LattoChnacc = Config.read<bool>("Report_Stream_Inflow_acc");
    Rep_LattoGW1acc = Config.read<bool>("Report_Groundwater_Inflow_Layer1_acc");
    Rep_LattoGW2acc = Config.read<bool>("Report_Groundwater_Inflow_Layer2_acc");
    Rep_LattoGW3acc = Config.read<bool>("Report_Groundwater_Inflow_Layer3_acc");
    Rep_ChntoLatacc = Config.read<bool>("Report_Stream_Outflow_acc");
    Rep_SrftoLatacc = Config.read<bool>("Report_Overland_Outflow_acc");
    Rep_GW1toLatacc = Config.read<bool>("Report_Groundwater_Outflow_Layer1_acc");
    Rep_GW2toLatacc = Config.read<bool>("Report_Groundwater_Outflow_Layer2_acc");
    Rep_GW3toLatacc = Config.read<bool>("Report_Groundwater_Outflow_Layer3_acc");
    Rep_GW1toChnacc = Config.read<bool>("Report_GWseepage_Layer1_to_Channel_acc");
    Rep_GW2toChnacc = Config.read<bool>("Report_GWseepage_Layer2_to_Channel_acc");
    Rep_GW3toChnacc = Config.read<bool>("Report_GWseepage_Layer3_to_Channel_acc");
    Rep_SrftoChnacc = Config.read<bool>("Report_Surface_to_Channel_acc");

    Config.readInto(fn_rep_mask, "TS_mask");

    RepTs_OutletDischarge = Config.read<bool>("Ts_OutletDischarge");
    RepTs_Long_Rad_Down = Config.read<bool>("Ts_Long_Rad_Down");
    RepTs_Short_Rad_Down = Config.read<bool>("Ts_Short_Rad_Down");
    RepTs_Precip = Config.read<bool>("Ts_Precip");
    RepTs_Rel_Humidity = Config.read<bool>("Ts_Rel_Humidity");
    RepTs_Wind_Speed = Config.read<bool>("Ts_Wind_Speed");
    RepTs_AvgAir_Temperature = Config.read<bool>("Ts_AvgAir_Temperature");
    RepTs_MinAir_Temperature = Config.read<bool>("Ts_MinAir_Temperature");
    RepTs_MaxAir_Temperature = Config.read<bool>("Ts_MaxAir_Temperature");
    RepTs_SWE = Config.read<bool>("Ts_SWE");
    RepTs_Melt = Config.read<bool>("Ts_Snowmelt");
    RepTs_Infilt_Cap = Config.read<bool>("Ts_Infilt_Cap");
    RepTs_Streamflow = Config.read<bool>("Ts_Streamflow");
    RepTs_Ponding_Storage = Config.read<bool>("Ts_Ponding");
    RepTs_Channel_Storage = Config.read<bool>("Ts_Channel_Storage");
    RepTs_Soil_Water_Content_Average = Config.read<bool>("Ts_Soil_Water_Content_Average");
    RepTs_Soil_Water_Content_12 = Config.read<bool>("Ts_Soil_Water_Content_Up");
    RepTs_Soil_Water_Content_L1 = Config.read<bool>("Ts_Soil_Water_Content_L1");
    RepTs_Soil_Water_Content_L2 = Config.read<bool>("Ts_Soil_Water_Content_L2");
    RepTs_Soil_Water_Content_L3 = Config.read<bool>("Ts_Soil_Water_Content_L3");
    RepTs_WaterTableDepth = Config.read<bool>("Ts_WaterTableDepth");
    RepTs_WaterTableDepth2 = Config.read<bool>("Ts_WaterTableDepth_perched");
    RepTs_Field_Capacity_L1 = Config.read<bool>("Ts_Field_Capacity_L1");
    RepTs_Field_Capacity_L2 = Config.read<bool>("Ts_Field_Capacity_L2");
    RepTs_Field_Capacity_L3 = Config.read<bool>("Ts_Field_Capacity_L3");
    RepTs_Soil_Sat_Deficit = Config.read<bool>("Ts_Soil_Sat_Deficit");
    RepTs_Groundwater = Config.read<bool>("Ts_Ground_Water");

    RepTs_Net_Rad_srf = Config.read<bool>("Ts_Surface_Net_Rad");
    RepTs_Net_Rad_veg = Config.read<bool>("Ts_Vegetation_Net_Rad");
    RepTs_Net_Rad_tot = Config.read<bool>("Ts_Total_Net_Rad");
    RepTs_Latent_Heat_srf = Config.read<bool>("Ts_Surface_Latent_Heat");
    RepTs_Latent_Heat_veg = Config.read<bool>("Ts_Vegetation_Latent_Heat");
    RepTs_Latent_Heat_tot = Config.read<bool>("Ts_Total_Latent_Heat");
    RepTs_Sens_Heat_srf = Config.read<bool>("Ts_Surface_Sens_Heat");
    RepTs_Sens_Heat_veg = Config.read<bool>("Ts_Vegetation_Sens_Heat");
    RepTs_Sens_Heat_tot = Config.read<bool>("Ts_Total_Sens_Heat");
    RepTs_Grnd_Heat = Config.read<bool>("Ts_Grnd_Heat");
    RepTs_Snow_Heat = Config.read<bool>("Ts_Snow_Heat");
    RepTs_Soil_Temperature = Config.read<bool>("Ts_Soil_Temperature");
    RepTs_Skin_Temperature = Config.read<bool>("Ts_Skin_Temperature");

    RepTs_Total_ET = Config.read<bool>("Ts_Total_ET");
    RepTs_Transpiration_sum = Config.read<bool>("Ts_Transpiration_sum");
    RepTs_Transpi_sum_L1 = Config.read<bool>("Ts_Transpiration_Layer1");
    RepTs_Transpi_sum_L2 = Config.read<bool>("Ts_Transpiration_Layer2");
    RepTs_Transpi_sum_L3 = Config.read<bool>("Ts_Transpiration_Layer3");
    RepTs_Einterception_sum = Config.read<bool>("Ts_Einterception_sum");
    RepTs_Esoil_sum = Config.read<bool>("Ts_Esoil_sum");
    RepTs_Canopy_Water_Stor_sum = Config.read<bool>("Ts_Canopy_Water_Stor_sum");

    RepTs_GPP_sum = Config.read<bool>("Ts_GPP_sum");
    RepTs_NPP_sum = Config.read<bool>("Ts_NPP_sum");
    RepTs_RootAlloc_sum = Config.read<bool>("Ts_Root_Allocation_sum");
    RepTs_StemAlloc_sum = Config.read<bool>("Ts_Stem_Allocation_sum");
    RepTs_LeafAlloc_sum = Config.read<bool>("Ts_Leaf_Allocation_sum");
    RepTs_RootMass_sum = Config.read<bool>("Ts_Root_Biomass_sum");
    RepTs_StemMass_sum = Config.read<bool>("Ts_Stem_Biomass_sum");
    RepTs_LeafMass_sum = Config.read<bool>("Ts_Leaf_Biomass_sum");
    RepTs_RootDecay_sum = Config.read<bool>("Ts_Root_Decay_sum");
    RepTs_LeafFall_sum = Config.read<bool>("Ts_Leaf_Fall_sum");

    RepTs_Veget_frac = Config.read<bool>("Ts_Veget_frac");
    RepTs_Stem_Density = Config.read<bool>("Ts_Stem_Density");
    RepTs_RootFrac1Species = Config.read<bool>("Ts_RootFracL1_species");
    RepTs_RootFrac2Species = Config.read<bool>("Ts_RootFracL2_species");
    RepTs_Leaf_Area_Index = Config.read<bool>("Ts_Leaf_Area_Index");
    RepTs_Canopy_Conductance = Config.read<bool>("Ts_Canopy_Conductance");
    RepTs_GPP = Config.read<bool>("Ts_GPP");
    RepTs_NPP = Config.read<bool>("Ts_NPP");
    RepTs_Basal_Area = Config.read<bool>("Ts_Basal_Area");
    RepTs_Tree_Height = Config.read<bool>("Ts_Tree_Height");
    RepTs_Root_Mass = Config.read<bool>("Ts_Root_Mass");
    RepTs_Canopy_Temp = Config.read<bool>("Ts_Canopy_Temp");
    RepTs_Canopy_NetR = Config.read<bool>("Ts_Canopy_NetR");
    RepTs_Canopy_LE_E = Config.read<bool>("Ts_Canopy_LE_E");
    RepTs_Canopy_LE_T = Config.read<bool>("Ts_Canopy_LE_T");
    RepTs_Canopy_Sens_Heat = Config.read<bool>("Ts_Canopy_Sens_Heat");
    RepTs_Canopy_Water_Stor = Config.read<bool>("Ts_Canopy_Water_Stor");
    RepTs_ETspecies = Config.read<bool>("Ts_species_ET");
    RepTs_Transpiration = Config.read<bool>("Ts_Transpiration");
    RepTs_Einterception = Config.read<bool>("Ts_Einterception");
    RepTs_Esoil = Config.read<bool>("Ts_Esoil");

    // Internal vertical fluxes
    RepTs_GW1toChn = Config.read<bool>("Ts_GWseepage_Layer1_to_Channel");
    RepTs_GW2toChn = Config.read<bool>("Ts_GWseepage_Layer2_to_Channel");
    RepTs_GW3toChn = Config.read<bool>("Ts_GWseepage_Layer3_to_Channel");
    RepTs_SrftoChn = Config.read<bool>("Ts_Surface_to_Channel");
    RepTs_Throughfall = Config.read<bool>("Ts_Throughfall");
    RepTs_Infilt = Config.read<bool>("Ts_Infiltration");
    RepTs_Exfilt = Config.read<bool>("Ts_Return_Flow_Surface");
    RepTs_PercolL2 = Config.read<bool>("Ts_Percolation_to_Layer2");
    RepTs_ReturnL1 = Config.read<bool>("Ts_Return_Flow_to_Layer1");
    RepTs_PercolL3 = Config.read<bool>("Ts_Percolation_to_Layer3");
    RepTs_Recharge = Config.read<bool>("Ts_Groundwater_Recharge");
    RepTs_ReturnL2 = Config.read<bool>("Ts_Return_Flow_to_Layer2");
    RepTs_Leakage = Config.read<bool>("Ts_Leakage_Out_of_System");
    // Lateral fluxes
    RepTs_LattoSrf = Config.read<bool>("Ts_Overland_Inflow");
    RepTs_LattoChn = Config.read<bool>("Ts_Stream_Inflow");
    RepTs_LattoGW1 = Config.read<bool>("Ts_Groundwater_Inflow_Layer1");
    RepTs_LattoGW2 = Config.read<bool>("Ts_Groundwater_Inflow_Layer2");
    RepTs_LattoGW3 = Config.read<bool>("Ts_Groundwater_Inflow_Layer3");
    RepTs_ChntoLat = Config.read<bool>("Ts_Stream_Outflow");
    RepTs_SrftoLat = Config.read<bool>("Ts_Overland_Outflow");
    RepTs_GW1toLat = Config.read<bool>("Ts_Groundwater_Outflow_Layer1");
    RepTs_GW2toLat = Config.read<bool>("Ts_Groundwater_Outflow_Layer2");
    RepTs_GW3toLat = Config.read<bool>("Ts_Groundwater_Outflow_Layer3");

  }
  catch(ConfigFile::file_not_found &fn){
    cout << "File " << fn.filename << " not found\n";
    exit(EXIT_SUCCESS);
  }
  catch(ConfigFile::key_not_found &fn){
    cout << "Key " << fn.key << " not found\n";
    exit(EXIT_SUCCESS);
  }
  catch(std::exception &e){
    cout << e.what();
    exit(EXIT_SUCCESS);
  }




  return 1;
}
