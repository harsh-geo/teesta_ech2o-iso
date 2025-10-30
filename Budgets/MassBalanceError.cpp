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
 * MassBalanceError.cpp
 *
 *  Created on: Mar 18, 2010
 *      Author: Marco Maneta
 */

#include "Budget.h"

void Budget::MassBalanceError(const Control *ctrl, const Tracking *trck)
{
  double inputs = 0.0;
  double outputs = 0.0;
  double ds = 0.0;
  double inputs_trc = 0.0;
  double outputs_trc = 0.0;
  double ds_trc = 0.0;

  inputs = precipitation + initsnowpack + initponding + initchannel +
    initL1 + initL2 + initL3 ; //+ initGW;
  if(ctrl->sw_irrig)
    inputs += irrigation ;

  outputs = evaporationS + evaporationI + transpiration +
    ovlndflow + gw1trflow + gw2trflow +gw3trflow +leakage;
  ds = canopy + snowpack + ponding + channel +
    soilL1 + soilL2 + soilL3 ; //+ grndwater;

  if(inputs>0)
    MBErr = 100/inputs*(inputs-outputs - ds);
  else
    MBErr = 0;

  //cout << MBErr << " " << inputs << endl;
  //cout << "In: " << inputs << ", Out: " << outputs << ", dS:" << ds << endl ;

  // Vegetation state and Fluxes
  if(ctrl->Rep_VegSummary){

    inputs = root_alloc + stem_alloc + leaf_alloc +
        init_root + init_stem + init_leaf ;
    outputs = root_decay + leaf_fall ;
    ds = root_mass + stem_mass + leaf_mass ;

    if(inputs > 0)
      MBErr_veg = 100/inputs*(inputs-outputs - ds);
    else
      MBErr_veg = 0;
  }

  // Tracking -------------
  if(ctrl->sw_trck){

    MBErr_trc.clear() ;

    for (unsigned int k = 0; k < trck->getNumTracers(); k++){

      // If age tracer: Ageing initial storage and "past" fluxes
      if(trck->getTracerList()[k] == "Age"){
        precipitation_trc[k] += precipitation * ctrl->dt / 86400;
        if(ctrl->sw_irrig)
          irrigation_trc[k] += irrigation * ctrl->dt / 86400;
        initsnowpack_trc[k] += initsnowpack * ctrl->dt / 86400 ;
        initponding_trc[k] += initponding * ctrl->dt / 86400;
        initchannel_trc[k] += initchannel * ctrl->dt / 86400;
        initL1_trc[k] += initL1 * ctrl->dt / 86400 ;
        initL2_trc[k] += initL2 * ctrl->dt / 86400 ;
        initL3_trc[k] += initL3 * ctrl->dt / 86400 ;
        evaporationS_trc[k] += evaporationS * ctrl->dt / 86400 ;
        evaporationI_trc[k] += evaporationI * ctrl->dt / 86400 ; 
        transpiration_trc[k] += transpiration * ctrl->dt / 86400 ;
        ovlndflow_trc[k] += ovlndflow * ctrl->dt / 86400 ;
        gw1trflow_trc[k] += gw1trflow * ctrl->dt / 86400 ; 
        gw2trflow_trc[k] += gw2trflow * ctrl->dt / 86400 ;
        gw3trflow_trc[k] += gw3trflow * ctrl->dt / 86400 ;
        leakage_trc[k] += leakage * ctrl->dt / 86400 ;;
      }

      inputs_trc = precipitation_trc[k] + initsnowpack_trc[k] + initponding_trc[k] +
        initchannel_trc[k] + initL1_trc[k] + initL2_trc[k] + initL3_trc[k] ; //+ initGW_trc[k];
      if(ctrl->sw_irrig)
        inputs_trc += irrigation_trc[k] ;

      outputs_trc = evaporationS_trc[k] + evaporationI_trc[k] + transpiration_trc[k] +
        ovlndflow_trc[k] + gw1trflow_trc[k] + gw2trflow_trc[k] + gw3trflow_trc[k] + leakage_trc[k];

      ds_trc = canopy_trc[k] + snowpack_trc[k] + ponding_trc[k] + channel_trc[k] +
        soilL1_trc[k] + soilL2_trc[k] + soilL3_trc[k] ; //+ grndwater_trc[k];

      if(inputs>0)
        MBErr_trc.push_back(100/inputs_trc*(inputs_trc - outputs_trc - ds_trc));
      else
        MBErr_trc.push_back(0);

    }
    //cout << MBErr_trc[k] << " " << inputs << endl;

  }
}
