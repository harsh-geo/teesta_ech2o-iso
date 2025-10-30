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
* FCdownstream.cpp
*
*  Created on: Apr 24, 2018
*      Author: Sylvain Kuppel
*/

#include "Basin.h"

void Tracking::FCdownstream(Basin &bsn, Control &ctrl,

	// double &Qk1, double &dtdx, double &dx,
	int r, int c, int rr, int cc)
	{
		for (unsigned int k = 0; k < _Ntrc; k++){

			// Lateral groundwater signature routing in L1
			if(bsn.getFluxGW1toLat()->matrix[r][c] * ctrl.dt > RNDOFFERR){
				if(_TracerList[k] == "fGWlat1" || _TracerList[k] == "fGWlat") // this tracer tags lateral GW flow in L1
					_tracers[k]._FLattoGW1->matrix[rr][cc] += \
					bsn.getFluxGW1toLat()->matrix[r][c] * ctrl.dt * 1 ;
				else
					_tracers[k]._FLattoGW1->matrix[rr][cc] += \
						bsn.getFluxGW1toLat()->matrix[r][c] * ctrl.dt * _tracers[k]._soilL1->matrix[r][c];
			}

			// Lateral groundwater signature routing in L2
			if(bsn.getFluxGW2toLat()->matrix[r][c] * ctrl.dt > RNDOFFERR){
					if(_TracerList[k] == "fGWlat2" || _TracerList[k] == "fGWlat") // this tracer tags lateral GW flow in L2
						_tracers[k]._FLattoGW2->matrix[rr][cc] += bsn.getFluxGW2toLat()->matrix[r][c] * ctrl.dt * 1 ;
					else
						_tracers[k]._FLattoGW2->matrix[rr][cc] += \
							bsn.getFluxGW2toLat()->matrix[r][c] * ctrl.dt * _tracers[k]._soilL2->matrix[r][c];
			}

			// Lateral groundwater signature routing in L3
			if(bsn.getFluxGW3toLat()->matrix[r][c] * ctrl.dt > RNDOFFERR){
					if(_TracerList[k] == "fGWlat3" || _TracerList[k] == "fGWlat") // this tracer tags lateral GW flow in L3
						_tracers[k]._FLattoGW3->matrix[rr][cc] += bsn.getFluxGW3toLat()->matrix[r][c] * ctrl.dt * 1 ;
					else
						_tracers[k]._FLattoGW3->matrix[rr][cc] += \
							bsn.getFluxGW3toLat()->matrix[r][c] * ctrl.dt * _tracers[k]._soilL3->matrix[r][c];
			}

			// Lateral channel signature routing
			if(bsn.getFluxChntoLat()->matrix[r][c] * ctrl.dt > RNDOFFERR)
			_tracers[k]._FLattoChn->matrix[rr][cc] += \
			bsn.getFluxChntoLat()->matrix[r][c] * ctrl.dt * _tracers[k]._channel->matrix[r][c];

			// Lateral runoff signature routing
			if(bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt > RNDOFFERR)
			_tracers[k]._FLattoSrf->matrix[rr][cc] += \
			bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt * _tracers[k]._ponding->matrix[r][c];
		}

	}
