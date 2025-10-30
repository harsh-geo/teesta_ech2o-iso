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
 * MixingV_snow.cpp
 *
 *  Created on: Jun 21, 2017
 *      Author: Sylvain Kuppel
 */

#include "Basin.h"

void Tracking::MixingV_snow(Atmosphere &atm, Basin &bsn, Control &ctrl,
			    double &h, double &dh, int r, int c) //time step
{

  double h_eff; // Effective snowpack (before snowfall) used for mixing
  double dh_eff; // Effective snowfall-to-snowpack used for mixing
  double snow_in = bsn.getFluxCnptoSnow()->matrix[r][c]*ctrl.dt ;
  double C_melt = 0 ;
  double C_pack = 0;

  h_eff = h - snow_in + dh ;

  /*if(r==153 and c==127){
    cout << endl ;
    cout << _TracerList[0] << " " << _TracerList[1] << endl ;
    cout << "d2Hpack_t = " << _tracers[0]._snowpack->matrix[r][c] << ", Agepack_t = " << _tracers[1]._snowpack->matrix[r][c] << endl ;
    cout << "d2Hmelt_t = " << _tracers[0]._snowmelt->matrix[r][c] << ", Agemelt_t = " << _tracers[1]._snowmelt->matrix[r][c] << endl ;
    cout << "h = " << h << ", dh = " << dh << ", snow_in = " << snow_in << ", h_eff = " << h_eff << endl ;
  }*/

  // loop on _tracers --------------------------------------------
  for (unsigned int k = 0; k < _Ntrc; k++){

    // - in snowpack (snowfall in + snowmelt out),
    // considering that snowmelt "flushes" the most recent snowfall first, without mixing

    //  No initial snow - no need to mix
    if(h_eff < RNDOFFERR){

      if(_TracerList[k] == "2H"){
	C_melt = dh > RNDOFFERR ? atm.getd2Hprecip()->matrix[r][c] : sqrt(-1);
	if(snow_in > RNDOFFERR)
	  C_pack = atm.getd2Hprecip()->matrix[r][c] ;
      } else if(_TracerList[k] == "18O"){
	C_melt = dh > RNDOFFERR ? atm.getd18Oprecip()->matrix[r][c] : sqrt(-1);
	if(snow_in > RNDOFFERR)
	  C_pack = atm.getd18Oprecip()->matrix[r][c];
      } else if(_TracerList[k] == "Cl"){
	C_melt = dh > RNDOFFERR ? atm.getcClprecip()->matrix[r][c] : sqrt(-1);
	if(snow_in > RNDOFFERR)
	  C_pack = atm.getcClprecip()->matrix[r][c];
      } else if(_TracerList[k] == "fMelt"){ // Melt-specific fraction tracer
	C_melt = dh > RNDOFFERR ? 1.0 : sqrt(-1) ;
      	if(snow_in > RNDOFFERR)
	  C_pack = 0.0 ;
      } else { // Age or other fraction tracers
	C_melt = dh > RNDOFFERR ? 0.0 : sqrt(-1) ;
      	if(snow_in > RNDOFFERR)
	  C_pack = 0.0 ;
      }

      _tracers[k]._snowpack->matrix[r][c] = C_pack ;
      _tracers[k]._snowmelt->matrix[r][c] = C_melt ;

      // Case where there was initially a snowpack
      // if there is more snowfall than snowmelt:
      // --> snowpack mixed, snowmelt has snowfall signature
    } else if (h > RNDOFFERR and snow_in > dh){

      dh_eff = snow_in - dh;
      C_pack = _tracers[k]._snowpack->matrix[r][c] ;

      if(_TracerList[k] == "2H"){
      	// Snowpack: last (same timestep) in, first melt
      	C_pack = InputMix(h_eff, C_pack, dh_eff, atm.getd2Hprecip()->matrix[r][c]);
      	// Snowmelt (if occurring): snowfall (=rain) signature
      	C_melt = dh > RNDOFFERR ? atm.getd2Hprecip()->matrix[r][c] : sqrt(-1);
      } else if(_TracerList[k] == "18O"){
      	// Snowpack: last (same timestep) in, first melt
      	C_pack = InputMix(h_eff, C_pack, dh_eff, atm.getd18Oprecip()->matrix[r][c]);
      	// Snowmelt (if occurring): snowfall (=rain) signature
      	C_melt = dh > RNDOFFERR ? atm.getd18Oprecip()->matrix[r][c] : sqrt(-1);
      } else if(_TracerList[k] == "Cl"){
      	// Snowpack: last (same timestep) in, first melt
      	C_pack = InputMix(h_eff, C_pack, dh_eff, atm.getcClprecip()->matrix[r][c]);
      	// Snowmelt (if occurring): snowfall (=rain) signature
      	C_melt = dh > RNDOFFERR ? atm.getcClprecip()->matrix[r][c] : sqrt(-1);
      } else if(_TracerList[k] == "fMelt"){
      	// Snowpack: last (same timestep) in, first melt
      	C_pack = InputMix(h_eff, C_pack, dh_eff, 0.0);
      	// Snowmelt (if occurring): age 0
      	C_melt = dh > RNDOFFERR ? 1.0 : sqrt(-1);
      } else { // age, or other fraction tracers
      	// Snowpack: last (same timestep) in, first melt
      	C_pack = InputMix(h_eff, C_pack, dh_eff, 0.0);
      	// Snowmelt (if occurring): age 0
      	C_melt = dh > RNDOFFERR ? 0.0 : sqrt(-1);
      }

      _tracers[k]._snowpack->matrix[r][c] = C_pack ;
      _tracers[k]._snowmelt->matrix[r][c] = C_melt ;

    } else { // snow_in < dh

      // Case where there is more snowmelt than snowfall:
      // --> no mixing in snowpack, snowmelt has mixed signature
      dh_eff = dh - snow_in;
      C_pack = _tracers[k]._snowpack->matrix[r][c] ;

      // Snowpack: no change (all recent snow has melted)
      // Snowmelt: mix of snowpack and throughfall
      if(_TracerList[k] == "2H")
      	C_melt = InputMix(dh_eff, C_pack, snow_in, atm.getd2Hprecip()->matrix[r][c]);
      else if(_TracerList[k] == "18O")
      	C_melt = InputMix(dh_eff, C_pack, snow_in, atm.getd18Oprecip()->matrix[r][c]);
      else if(_TracerList[k] == "Cl")
      	C_melt = InputMix(dh_eff, C_pack, snow_in, atm.getcClprecip()->matrix[r][c]);
      else if(_TracerList[k] == "fMelt")
      	C_melt = 1.0 ;
      else
	       C_melt = InputMix(dh_eff, C_pack, snow_in, 0.0);

      _tracers[k]._snowmelt->matrix[r][c] = C_melt ;

    }

    // If no snowpack, nan values for tracers
    if(h < RNDOFFERR)
      _tracers[k]._snowpack->matrix[r][c] = sqrt(-1);

  } // end loop tracers

  /*if(r==153 and c==127){
    cout << "d2Hpack_t+1 = " << _tracers[0]._snowpack->matrix[r][c] << ", Agepack_t+1 = " << _tracers[1]._snowpack->matrix[r][c] << endl ;
    cout << "d2Hmelt_t+1 = " << _tracers[0]._snowmelt->matrix[r][c] << ", Agemelt_t+1 = " << _tracers[1]._snowmelt->matrix[r][c] << endl ;
  }*/

}
