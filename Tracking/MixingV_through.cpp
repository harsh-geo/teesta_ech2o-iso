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
 * MixingV_through.cpp
 *
 *  Created on: Jun 21, 2017
 *      Author: Sylvain Kuppel
 */

#include "Basin.h"

void Tracking::MixingV_through(Atmosphere &atm, Basin &bsn, Control &ctrl,
			    double &rain, double &irrig, double &p, int r, int c) //time step
{

  double dt = ctrl.dt;
  double pond_old = bsn.getPondingWater()->matrix[r][c];
  double C_in = 0 ;

  // This assumes that throughfall is the same as the same-day water
  // (= excess from storage capacity), i.e., there is no spill-over
  // from previously stored intercepted water

  // loop on _tracers --------------------------------------------
  for (unsigned int k = 0; k < _Ntrc; k++){

    // Initialize (before melt, and surface processes)	
    _tracers[k]._snowmelt->matrix[r][c] = sqrt(-1) ;
    _tracers[k]._infilt->matrix[r][c] = sqrt(-1) ;
    _tracers[k]._GW1toChn->matrix[r][c] = sqrt(-1) ;
    _tracers[k]._GW2toChn->matrix[r][c] = sqrt(-1) ;
    _tracers[k]._GW3toChn->matrix[r][c] = sqrt(-1) ;
    _tracers[k]._SrftoChn->matrix[r][c] = sqrt(-1) ;
    _tracers[k]._recharge->matrix[r][c] = sqrt(-1) ;
    
    
    C_in = 0.0 ;

    if(_TracerList[k] == "2H"){ // Deuterium
      if(ctrl.sw_irrig)
        C_in = (rain*atm.getd2Hprecip()->matrix[r][c] + \
		irrig*atm.getd2Hirrig()->matrix[r][c])/(rain+irrig) ;
      else
	C_in = atm.getd2Hprecip()->matrix[r][c] ;
    }
    if(_TracerList[k] == "18O") { // Oxygen 18
      if(ctrl.sw_irrig)
        C_in = (rain*atm.getd18Oprecip()->matrix[r][c] + \
		irrig*atm.getd18Oirrig()->matrix[r][c])/(rain+irrig) ;
      else
        C_in = atm.getd18Oprecip()->matrix[r][c] ;
    }
    if(_TracerList[k] == "Cl") { // Chloride
      if(ctrl.sw_irrig)
        C_in = (rain*atm.getcClprecip()->matrix[r][c] + \
		irrig*atm.getcClirrig()->matrix[r][c])/(rain+irrig) ;
      else
        C_in = atm.getcClprecip()->matrix[r][c] ;
    }

    _tracers[k]._ponding->matrix[r][c] = pond_old > RNDOFFERR ?
      InputMix(pond_old, _tracers[k]._ponding->matrix[r][c],
	       (rain+irrig)*p*dt, C_in) : C_in ;

  } // end loop trcers

}
