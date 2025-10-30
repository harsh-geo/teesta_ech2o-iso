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
 * IncrementAge.cpp
 *
 *  Created on: Nov 15, 2016
 *      Author: Sylvain Kuppel
 */

#include "Tracking.h"

int Tracking::IncrementAge(Basin &bsn, Control &ctrl, int k){

  UINT4 r, c, s;
  REAL8 dt = ctrl.dt / 86400 ; // units: days
  UINT4 nsp = bsn.getNumSpecies();

  /*REAL8 output1, output2;
    output1 = _Agesoil1->mini();
    output2 = _Agesoil1->maxi();
    cout << "[" << output1 << "," << output2 << "] -->";
  */

#pragma omp parallel default(shared) private(r,c, s)
  {

#pragma omp for

    for (unsigned int j = 0; j < bsn.getSortedGrid().cells.size(); j++) {

      r = bsn.getSortedGrid().cells[j].row;
      c = bsn.getSortedGrid().cells[j].col;

      // Check if this is the "aging" domain  (i.e. control volume for transit/residence times tracking)
      if(_AgeDomain->matrix[r][c] != _AgeDomain->nodata) {

	_tracers[k]._canopy_sum->matrix[r][c] += dt; // Canopy interception storage
	for (s = 0; s < nsp - 1; s++)
	  bsn.setcanopyTracers(s, k, r, c, bsn.getcanopyTracers(s, k)->matrix[r][c] + dt);

	_tracers[k]._snowpack->matrix[r][c] = bsn.getSnowWaterEquiv()->matrix[r][c] > RNDOFFERR ?
	  _tracers[k]._snowpack->matrix[r][c] + dt : 0.0 ; // Snowpack
	_tracers[k]._ponding->matrix[r][c] = bsn.getPondingWater()->matrix[r][c] > RNDOFFERR ?
	  _tracers[k]._ponding->matrix[r][c] + dt : 0.0 ;// Ponding
	_tracers[k]._channel->matrix[r][c] = bsn.getChannelWater()->matrix[r][c] > RNDOFFERR ?
	    _tracers[k]._channel->matrix[r][c] + dt : 0.0 ;// Channel
	//_tracers[k]._groundwater->matrix[r][c] = bsn.getGrndWater()->matrix[r][c] > RNDOFFERR ?
	//  _tracers[k]._groundwater->matrix[r][c] + dt : 0.0; // Groundwater

	if(ctrl.sw_TPD){
	  _tracers[k]._soilTB1->matrix[r][c] += dt; // Mobile water layer 1
	  _tracers[k]._soilMW1->matrix[r][c] += dt; // Mobile water layer 1
	  _tracers[k]._soilTB2->matrix[r][c] += dt; // Tightly-bound layer 2
	  _tracers[k]._soilMW2->matrix[r][c] += dt; // Mobile water layer 2
	}
	_tracers[k]._soilL1->matrix[r][c] += dt; // Vadose layer 1
	_tracers[k]._soilL2->matrix[r][c] += dt; // Vadose layer 2
	_tracers[k]._soilL3->matrix[r][c] += dt; // Vadose layer 3

	// The outputs as well, for mass balance consistency (notably)
	_tracers[k]._evapS_sum->matrix[r][c] += dt;
	_tracers[k]._evapI_sum->matrix[r][c] += dt;
	_tracers[k]._evapT_sum->matrix[r][c] += dt;
	_tracers[k]._leakage->matrix[r][c] += dt;
	_tracers[k]._GW1toChn->matrix[r][c] += dt;
	_tracers[k]._GW2toChn->matrix[r][c] += dt;
	_tracers[k]._GW3toChn->matrix[r][c] += dt;
	_tracers[k]._snowmelt->matrix[r][c] += dt;
	_tracers[k]._infilt->matrix[r][c] += dt;
	_tracers[k]._recharge->matrix[r][c] += dt;

	for (s = 0; s < nsp - 1; s++){
	  bsn.setevapSTracers(s, k, r, c, bsn.getevapSTracers(s, k)->matrix[r][c] + dt);
	  bsn.setevapITracers(s, k, r, c, bsn.getevapITracers(s, k)->matrix[r][c] + dt);
	  bsn.setevapTTracers(s, k, r, c, bsn.getevapTTracers(s, k)->matrix[r][c] + dt);
	}
      }
    }
  }
#pragma omp for
    for (UINT4 i = 0; i < _tracers[k]._OvlndOutput.cells.size(); i++){ //b->getSortedGrid().cells.size();; i++){

      r = _tracers[k]._OvlndOutput.cells[i].row;
      c = _tracers[k]._OvlndOutput.cells[i].col;
      // Check if this is the "aging" domain  (i.e. control volume for transit/residence times tracking)
      if(_AgeDomain->matrix[r][c] != _AgeDomain->nodata){
          _tracers[k]._OvlndOutput.cells[i].val += dt ;
          _tracers[k]._Gw1trOutput.cells[i].val += dt ;
          _tracers[k]._Gw2trOutput.cells[i].val += dt ;
          _tracers[k]._Gw3trOutput.cells[i].val += dt ;
      }
  }
  /*
    output1 = _Agesoil1->mini();
    output2 = _Agesoil1->maxi();
    cout << "[" << output1 << "," << output2 << "]" << endl;
  */

  return EXIT_SUCCESS;
}
