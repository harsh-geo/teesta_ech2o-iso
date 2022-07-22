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
  // Lateral groundwater signature routing
  if(bsn.getFluxGWtoLat()->matrix[r][c] * ctrl.dt > RNDOFFERR){
    if(ctrl.sw_2H)
      _Fd2HLattoGW->matrix[rr][cc] += bsn.getFluxGWtoLat()->matrix[r][c] * ctrl.dt *  _d2Hsoil3->matrix[r][c];
    if(ctrl.sw_18O)
      _Fd18OLattoGW->matrix[rr][cc] += bsn.getFluxGWtoLat()->matrix[r][c] * ctrl.dt * _d18Osoil3->matrix[r][c];
    if(ctrl.sw_Cl)
      _FcClLattoGW->matrix[rr][cc] += bsn.getFluxGWtoLat()->matrix[r][c] * ctrl.dt * _cClsoil3->matrix[r][c];
    if(ctrl.sw_Age)
      _FAgeLattoGW->matrix[rr][cc] += bsn.getFluxGWtoLat()->matrix[r][c] * ctrl.dt * _Agesoil3->matrix[r][c];
  }

  // Lateral channel signature routing
  if(bsn.getFluxChntoLat()->matrix[r][c] * ctrl.dt > RNDOFFERR){
    if(ctrl.sw_2H)
      _Fd2HLattoChn->matrix[rr][cc] += bsn.getFluxChntoLat()->matrix[r][c] * ctrl.dt *  _d2Hchannel->matrix[r][c];
    if(ctrl.sw_18O)
      _Fd18OLattoChn->matrix[rr][cc] += bsn.getFluxChntoLat()->matrix[r][c] * ctrl.dt * _d18Ochannel->matrix[r][c];
    if(ctrl.sw_Cl)
      _FcClLattoChn->matrix[rr][cc] += bsn.getFluxChntoLat()->matrix[r][c] * ctrl.dt * _cClchannel->matrix[r][c];
    if(ctrl.sw_Age)
      _FAgeLattoChn->matrix[rr][cc] += bsn.getFluxChntoLat()->matrix[r][c] * ctrl.dt * _Agechannel->matrix[r][c];
  }

    // Lateral runoff signature routing
  if(bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt > RNDOFFERR){
    if(ctrl.sw_2H)
      _Fd2HLattoSrf->matrix[rr][cc] += bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt *  _d2Hponding->matrix[r][c];
    if(ctrl.sw_18O)
      _Fd18OLattoSrf->matrix[rr][cc] += bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt * _d18Oponding->matrix[r][c];
    if(ctrl.sw_Cl)
      _FcClLattoSrf->matrix[rr][cc] += bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt * _cClponding->matrix[r][c];
    if(ctrl.sw_Age)
      _FAgeLattoSrf->matrix[rr][cc] += bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt * _Ageponding->matrix[r][c];
  }

}
