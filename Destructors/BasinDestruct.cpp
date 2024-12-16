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
 * BasinDestruct.cpp
 *
 *  Created on: Oct 13, 2009
 *      Author: Marco Maneta
 */

#include "Basin.h"

Basin::~Basin(){

  if(_DEM)
    delete _DEM;
  if(_ldd)
    delete _ldd;
  if(_snow)
    delete _snow;
  if(_netrad_srf)
    delete _netrad_srf;
  if(_netrad_veg)
    delete _netrad_veg;
  if(_netrad_tot)
    delete _netrad_tot;
  if(_latheat_srf)
    delete _latheat_srf;
  if(_latheat_veg)
    delete _latheat_veg;
  if(_latheat_tot)
    delete _latheat_tot;
  if(_sensheat_srf)
    delete _sensheat_srf;
  if(_sensheat_veg)
    delete _sensheat_veg;
  if(_sensheat_tot)
    delete _sensheat_tot;
  if(_grndheat)
    delete _grndheat;
  if(_snwheat)
    delete _snwheat;
  if(_Temp_s)
    delete _Temp_s;
  if(_Temp_s_old)
    delete _Temp_s_old;
  if(_albedo)
    delete _albedo;
  if(_emiss_surf)
    delete _emiss_surf;
  if(_soil_dry_heatcap)
    delete _soil_dry_heatcap;
  if(_soil_dry_thermcond)
    delete _soil_dry_thermcond;
  if(_dampdepth)
    delete _dampdepth;
  if(_Temp_d)
    delete _Temp_d;
  if(_ponding)
    delete _ponding;
  if(_Schannel)
    delete _Schannel;
  if(_Ksat0)
    delete _Ksat0;
  if(_kKsat)
    delete _kKsat;
  if(_KsatL1)
    delete _KsatL1;
  if(_KsatL2)
    delete _KsatL2;
  if(_KsatL3)
    delete _KsatL3;
  if(_KvKsL1)
    delete _KvKsL1;
  if(_KvKsL2)
    delete _KvKsL2;
  if(_KvKsL3)
    delete _KvKsL3;
  if(_random_roughness)
    delete _random_roughness;
  if(_slope)
    delete _slope;
  if(_porosity0)
    delete _porosity0;
  if(_kporos)
    delete _kporos;
  if(_porosityL1)
    delete _porosityL1;
  if(_porosityL2)
    delete _porosityL2;
  if(_porosityL3)
    delete _porosityL3;
  if(_psi_aeL1)
    delete _psi_aeL1;
  if(_psi_aeL2)
    delete _psi_aeL2;
  if(_psi_aeL3)
    delete _psi_aeL3;
  if(_BClambdaL1)
    delete _BClambdaL1;
  if(_BClambdaL2)
    delete _BClambdaL2;
  if(_BClambdaL3)
    delete _BClambdaL3;
  if(_theta_rL1)
    delete _theta_rL1;
  if(_theta_rL2)
    delete _theta_rL2;
  if(_theta_rL3)
    delete _theta_rL3;
  if(_infilt_cap)
    delete _infilt_cap;
  if(_soilmoist1)
    delete _soilmoist1;
  if(_porerelhum1)
    delete _porerelhum1;
  if(_soildepth)
    delete _soildepth;
  if(_depth_layer1)
    delete _depth_layer1;
  if(_depth_layer2)
    delete _depth_layer2;
  //if(_rootfrac1)
  //	delete _rootfrac1;
  //if(_rootfrac2)
  //      delete _rootfrac2;
  //if(_Kroot)
  //	delete _Kroot;

  if(_Zroot95)
    delete _Zroot95;
  if(_ProotzoneL1)
    delete _ProotzoneL1;
  if(_ProotzoneL2)
    delete _ProotzoneL2;
  if(_ProotzoneL3)
    delete _ProotzoneL3;
  if(_fieldcapL1)
    delete _fieldcapL1;
  if(_fieldcapL2)
    delete _fieldcapL2;
  if(_fieldcapL3)
    delete _fieldcapL3;
  if(_paramWc)
    delete _paramWc;
  if(_paramWp)
    delete _paramWp;
  if(_meltCoeff)
    delete _meltCoeff;
  if(_Evaporation)
    delete _Evaporation;
  if(_SoilWaterDepth)
    delete _SoilWaterDepth;
  if(_SoilWaterDepthL1)
    delete _SoilWaterDepthL1;
  if(_SoilWaterDepthL2)
    delete _SoilWaterDepthL2;
  if(_SoilWaterDepthL3)
    delete _SoilWaterDepthL3;
  if(_WaterTableDepth)
    delete _WaterTableDepth;
  if(_WaterTableDepth_p)
    delete _WaterTableDepth_p;
  if(_WaterTableDepth_L1)
    delete _WaterTableDepth_L1;
  if(_WaterTableDepth_L2)
    delete _WaterTableDepth_L2;
  if(_WaterTableDepth_L3)
    delete _WaterTableDepth_L3;
  // if(_WaterTableDepth_int)
  // 	delete _WaterTableDepth_int;
  // if(_WaterTableDepth2_int)
  // 	delete _WaterTableDepth2_int;
  if(_SoilSatDeficit)
    delete _SoilSatDeficit;
  if(_CanopyStorage)
    delete _CanopyStorage;
  if(_Disch_old)
    delete _Disch_old;
  if(_Disch_upstreamBC)
    delete _Disch_upstreamBC;
  if(_catcharea)
    delete _catcharea;
  if(_GravityWater)
    delete _GravityWater;
  if(_GrndWater2)
    delete _GrndWater2;

  if(_GrndWater)
    delete _GrndWater;
        if(_GW1upstreamBC)
	delete _GW1upstreamBC;
      if(_GW2upstreamBC)
	delete _GW2upstreamBC;
      if(_GW3upstreamBC)
	delete _GW3upstreamBC;

  if(_channelwidth)
	 delete _channelwidth;
  if(_chGW1param)
	 delete _chGW1param;
  if(_chGW2param)
	 delete _chGW2param;
  if(_chGW3param)
	 delete _chGW3param;
  if(_Manningn)
	 delete _Manningn;

      if(_soilmoist_av)
	delete _soilmoist_av;
      if(_soilmoist_12)
	delete _soilmoist_12;
      if(_soilmoist2)
	delete _soilmoist2;
      if(_soilmoist3)
	delete _soilmoist3;
      if(_bedrock_leak)
	delete _bedrock_leak;
      if(_IsSaturated)
	delete _IsSaturated;
    if(_IsSnow)
  delete _IsSnow;
      if(_EvaporationS_all)
	delete _EvaporationS_all;
      if(_EvaporationI_all)
	delete _EvaporationI_all;
      if(_Transpiration_all)
	delete _Transpiration_all;

  if(_GPP_all)
    delete _GPP_all;
  if(_NPP_all)
    delete _NPP_all;
  if(_RootAlloc_all)
    delete _RootAlloc_all;
  if(_StemAlloc_all)
    delete _StemAlloc_all;
  if(_LeafAlloc_all)
    delete _LeafAlloc_all;
  if(_RootMass_all)
    delete _RootMass_all;
  if(_StemMass_all)
    delete _StemMass_all;
  if(_LeafMass_all)
    delete _LeafMass_all;
  if(_RootDecay_all)
    delete _RootDecay_all;
  if(_LeafFall_all)
    delete _LeafFall_all;

      if(fForest)
	delete fForest;

      // if(_ponding_old)
      // 	delete _ponding_old;
      if(_FluxCnptoSrf)
	delete _FluxCnptoSrf;
      if(_FluxCnptoSnow)
	delete _FluxCnptoSnow;
      if(_FluxSnowmelt)
	delete _FluxSnowmelt;
      if(_FluxThroughfall)
  delete _FluxThroughfall;
      if(_FluxInfilt)
	delete _FluxInfilt;
      if(_FluxExfilt)
	delete _FluxExfilt;
      if(_FluxPercolL2)
	delete _FluxPercolL2;
      if(_FluxL2toL1)
	delete _FluxL2toL1;
      if(_FluxPercolL3)
	delete _FluxPercolL3;
      if(_FluxRecharge)
	delete _FluxRecharge;
      if(_Leakage)
	delete _Leakage;
      if(_FluxL3toL2)
	delete _FluxL3toL2;
      if(_FluxTranspiL1)
	delete _FluxTranspiL1;
      if(_FluxTranspiL2)
	delete _FluxTranspiL2;
      if(_FluxTranspiL3)
	delete _FluxTranspiL3;
      if(_FluxLattoSrf)
	delete _FluxLattoSrf;
      if(_FluxLattoGW1)
	delete _FluxLattoGW1;
      if(_FluxLattoGW2)
	delete _FluxLattoGW2;
      if(_FluxLattoGW3)
	delete _FluxLattoGW3;
      if(_FluxLattoChn)
	delete _FluxLattoChn;
      if(_FluxChntoLat)
	delete _FluxChntoLat;
      if(_FluxSrftoLat)
	delete _FluxSrftoLat;
      if(_FluxGW1toLat)
	delete _FluxGW1toLat;
      if(_FluxGW2toLat)
	delete _FluxGW2toLat;
      if(_FluxGW3toLat)
	delete _FluxGW3toLat;
      if(_FluxGW1toChn)
	delete _FluxGW1toChn;
      if(_FluxGW2toChn)
	delete _FluxGW2toChn;
      if(_FluxGW3toChn)
	delete _FluxGW3toChn;
      if(_FluxSrftoChn)
	delete _FluxSrftoChn;

    if(_AccInfilt)
	delete _AccInfilt;
      if(_AccExfilt)
	delete _AccExfilt;
      if(_AccPercolL2)
	delete _AccPercolL2;
      if(_AccL2toL1)
	delete _AccL2toL1;
      if(_AccPercolL3)
	delete _AccPercolL3;
      if(_AccRecharge)
	delete _AccRecharge;
      if(_AccLeakage)
	delete _AccLeakage;
      if(_AccL3toL2)
	delete _AccL3toL2;
      if(_AccEvaporationI)
	delete _AccEvaporationI;
      if(_AccEvaporationS)
  delete _AccEvaporationS;
      if(_AccEvaporationT)
  delete _AccEvaporationT;
      if(_AccTranspiL1)
	delete _AccTranspiL1;
      if(_AccTranspiL2)
	delete _AccTranspiL2;
      if(_AccTranspiL3)
	delete _AccTranspiL3;
      if(_AccLattoGW1)
	delete _AccLattoGW1;
      if(_AccLattoGW2)
	delete _AccLattoGW2;
      if(_AccLattoGW3)
	delete _AccLattoGW3;
      if(_AccLattoSrf)
	delete _AccLattoSrf;
      if(_AccLattoChn)
	delete _AccLattoChn;
      if(_AccChntoLat)
	delete _AccChntoLat;
      if(_AccSrftoLat)
	delete _AccSrftoLat;
      if(_AccGW1toLat)
	delete _AccGW1toLat;
      if(_AccGW2toLat)
	delete _AccGW2toLat;
      if(_AccGW3toLat)
	delete _AccGW3toLat;
      if(_AccGW1toChn)
	delete _AccGW1toChn;
      if(_AccGW2toChn)
	delete _AccGW2toChn;
      if(_AccGW3toChn)
	delete _AccGW3toChn;
  if(_AccSrftoChn)
    delete _AccSrftoChn;

  // Tracking
  if(_psi_MW)
    delete _psi_MW;
  if(_moist_MW1)
    delete _moist_MW1;
  if(_moist_MW2)
    delete _moist_MW2;
  if(_fracMW1)
    delete _fracMW1;
  if(_fracMW2)
    delete _fracMW2;
  if(_fracMW12)
    delete _fracMW12;
  if(_FluxSrftoL1)
    delete _FluxSrftoL1;
  if(_FluxL1toL2)
    delete _FluxL1toL2;
  if(_FluxL2toL3)
    delete _FluxL2toL3;

}
