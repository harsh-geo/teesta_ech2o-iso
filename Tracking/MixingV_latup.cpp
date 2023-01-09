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
 * MixingV_latup.cpp
 *
 *  Created on: Apr 25, 2018
 *      Author: Sylvain Kuppel
 */

#include "Basin.h"

void Tracking::MixingV_latup(Basin &bsn, Control &ctrl,
			     double &d1, double &d2, double &d3, //double &fc,
			     double &Qk1, double &dtdx, double &dx, int r, int c)
{
  int mixmod = ctrl.toggle_mix;

  // Soil state before routing
  double Spond_old = bsn.getPondingWater()->matrix[r][c];
  double Schan_old = bsn.getChannelWater()->matrix[r][c];
  double theta1_old = bsn.getSoilMoist1()->matrix[r][c];
  double theta2_old = bsn.getSoilMoist2()->matrix[r][c];
  double theta3_old = bsn.getSoilMoist3()->matrix[r][c];

  // Vertical fluxes
  double L1toSrf = bsn.getFluxExfilt()->matrix[r][c] * ctrl.dt;
  double L2toL1 = bsn.getFluxL2toL1()->matrix[r][c] * ctrl.dt;
  double L3toL2 = bsn.getFluxL3toL2()->matrix[r][c] * ctrl.dt;
  double GW1toChn = bsn.getFluxGW1toChn()->matrix[r][c] * ctrl.dt;
	double GW2toChn = bsn.getFluxGW2toChn()->matrix[r][c] * ctrl.dt;
	double GW3toChn = bsn.getFluxGW3toChn()->matrix[r][c] * ctrl.dt;
  double SrftoChn = bsn.getFluxSrftoChn()->matrix[r][c] * ctrl.dt;
  // Lateral out
	double GW1toLat = bsn.getFluxGW1toLat()->matrix[r][c] * ctrl.dt;
	double GW2toLat = bsn.getFluxGW2toLat()->matrix[r][c] * ctrl.dt;
  double GW3toLat = bsn.getFluxGW3toLat()->matrix[r][c] * ctrl.dt;
  double ChntoLat = Qk1*dtdx/dx;
  double SrftoLat = bsn.getFluxSrftoLat()->matrix[r][c] * ctrl.dt;
  // Lateral in
	double LattoGW1 = bsn.getFluxLattoGW1()->matrix[r][c] * ctrl.dt;
	double LattoGW2 = bsn.getFluxLattoGW2()->matrix[r][c] * ctrl.dt;
  double LattoGW3 = bsn.getFluxLattoGW3()->matrix[r][c] * ctrl.dt;
  double LattoChn = bsn.getFluxLattoChn()->matrix[r][c] * ctrl.dt;
  //double LattoSrf = bsn.getFluxLattoSrf()->matrix[r][c];

  // For GW and surface (pond+channel), equivalent lateral inputs values
  //double FinSrf = L1toSrf + GWtoChn + LattoChn;
  //double FinSrf2 = L1toSrf + SnowtoSrf + LattoSrf;
  double FinChn = SrftoChn + GW1toChn + GW2toChn + GW3toChn + LattoChn;
  double C_in = 0;
	double C_GW1toChn = 0 ;
	double C_GW2toChn = 0 ;
	double C_GW3toChn = 0 ;

  // Two-pore stuff
  double theta_MW1 = 0;
  double theta_MW2 = 0;
  //double theta_r = 0;
  //double porosity = 0;
  double L3toTB2 = 0;
  double L3toMW2 = 0;
  double MW2toTB1 = 0;
  double MW2toMW1 = 0;
  //double MW1toSrf = 0;

  double d_old = 0;

  if(ctrl.sw_TPD){
    //theta_r = bsn.getSoilMoistR()->matrix[r][c];
    theta_MW1 = bsn.getMoistureMW1()->matrix[r][c];
    theta_MW2 = bsn.getMoistureMW2()->matrix[r][c];
    // Return flow to L2: weighted between TB2 (if there's deficit there) and MW2
    L3toTB2 = std::min<double>(L3toL2,//*(theta_MW-theta_r)/(porosity-theta_r),
				std::max<double>(0,d2*(theta_MW2-theta2_old)));
    L3toMW2 = std::max<double>(0, L3toL2 - L3toTB2);
    // Return flow to L1: : weighted between TB1 (if there's deficit there) and MW1
    MW2toTB1 = std::min<double>(L2toL1,//*(theta_MW-theta_r)/(porosity-theta_r),
				std::max<double>(0,d1*(theta_MW1-theta1_old)));
    MW2toMW1 = std::max<double>(0,L2toL1 - MW2toTB1);
    // Return flow to surface: : only from mobile water in L1
    // MW1toSrf = L1toSrf;
  }

	// loop on _tracers --------------------------------------------
	for (unsigned int k = 0; k < _Ntrc; k++){

  	// Layer 3 ----------------------------------------------------------------

  	if(LattoGW3 > RNDOFFERR){
      C_in = _tracers[k]._FLattoGW3->matrix[r][c] / LattoGW3 ;
      _tracers[k]._soilL3->matrix[r][c] = InOutMix(theta3_old*d3,
					_tracers[k]._soilL3->matrix[r][c],
					 LattoGW3, C_in, L3toL2+GW3toLat+GW3toChn, mixmod);
      //_d2Hgroundwater->matrix[r][c] = _tracers[k]._soilL3->matrix[r][c];
    }


  	// One-pore option in L1 and L2 -------------------------------------------
  	if(!ctrl.sw_TPD){

			// Layer 2
			if(L3toL2 > RNDOFFERR or LattoGW2 > RNDOFFERR){
				C_in = (_tracers[k]._FLattoGW2->matrix[r][c] +
					L3toL2*_tracers[k]._soilL3->matrix[r][c]) / (LattoGW2+L3toL2) ;
				_tracers[k]._soilL2->matrix[r][c] = InOutMix(theta2_old*d2,
						_tracers[k]._soilL2->matrix[r][c],
						LattoGW2+L3toL2, C_in, L2toL1+GW2toLat+GW2toChn, mixmod);
			}
			// Layer 1
			if (L2toL1 > RNDOFFERR or LattoGW1 > RNDOFFERR) {
				C_in = (_tracers[k]._FLattoGW1->matrix[r][c] +
					L2toL1*_tracers[k]._soilL2->matrix[r][c]) / (LattoGW1+L2toL1) ;
				_tracers[k]._soilL1->matrix[r][c] = InOutMix(theta1_old*d1,
					_tracers[k]._soilL1->matrix[r][c],
						 LattoGW1+L2toL1, C_in, L1toSrf+GW1toLat+GW1toChn, mixmod);
			}
		}

		// If two-pore domain activated
		if(ctrl.sw_TPD){

			// Layer 2
			if(L3toL2 > RNDOFFERR or LattoGW2 > RNDOFFERR){
				// Tightly-bound
				_tracers[k]._soilTB2->matrix[r][c] = InputMix(std::min<double>(theta2_old,theta_MW2)*d2,
					_tracers[k]._soilTB2->matrix[r][c],	L3toTB2, _tracers[k]._soilL3->matrix[r][c]);
        // Mobile water
        _tracers[k]._soilMW2->matrix[r][c] = std::max<double>(0,theta2_old-theta_MW2) > RNDOFFERR ?
				InOutMix(std::max<double>(0,theta2_old-theta_MW2)*d2, _tracers[k]._soilMW2->matrix[r][c],
		 			L3toMW2, _tracers[k]._soilL3->matrix[r][c], L2toL1, mixmod) : _tracers[k]._soilL3->matrix[r][c] ;
			}
			// Layer 1: return flow only from MW2
  		if(L2toL1 > RNDOFFERR or LattoGW1 > RNDOFFERR){
    		// Tightly-bound
        d_old = _tracers[k]._soilTB1->matrix[r][c];
      	_tracers[k]._soilTB1->matrix[r][c] = InputMix(std::min<double>(theta1_old,theta_MW1)*d1,
						_tracers[k]._soilTB1->matrix[r][c],
						MW2toTB1, _tracers[k]._soilMW2->matrix[r][c]);

      	if((_TracerList[k] == "2H" or _TracerList[k] == "18O") &&
					abs(_tracers[k]._soilTB1->matrix[r][c])>100)
					cout << r << " " << c << " " << _TracerList[k] <<
	  			"| dTB1_new:" << _tracers[k]._soilTB1->matrix[r][c] << "| dTB1_old:" << d_old <<
	  			"| dMW2:" << _tracers[k]._soilMW2->matrix[r][c] << "| MW2toTB1:" << MW2toTB1 << endl;

    		// Mobile water
      	d_old = _tracers[k]._soilMW1->matrix[r][c];
      	_tracers[k]._soilMW1->matrix[r][c] = std::max<double>(0,theta1_old-theta_MW1) > RNDOFFERR ?
					InOutMix(std::max<double>(0,theta1_old-theta_MW1)*d1,
						_tracers[k]._soilMW1->matrix[r][c],
		 			MW2toMW1, _tracers[k]._soilMW2->matrix[r][c], L1toSrf, mixmod) :
					_tracers[k]._soilMW2->matrix[r][c] ;

      	if((_TracerList[k] == "2H" or _TracerList[k] == "18O") &&
					abs(_tracers[k]._soilMW1->matrix[r][c])>100 ) //or (r==80 && c==119))
						cout << r << " " << c << " " << _TracerList[k] <<
	  			"| dMW1_new:" << _tracers[k]._soilMW1->matrix[r][c] << "| dMW1_old:" << d_old <<
	  			"| dMW2:" << _tracers[k]._soilMW2->matrix[r][c] <<
	  			"| MW2toMW1:" << MW2toMW1 << "| MW1toSrf:" << L1toSrf << endl;
    	}
  	}

  	// Surface --------------------------------------------------------------------------------

  	// All cells: ponding signature updated with return flow (outputs are runoff and ponding->channel).
  	// Channel cells: channel signature updated with ponding->channel, input discharge, and L3 seepage
  	// (output is output discharge).
  	// If ponding or channel storage initially null, the propagated signature is that of inputs

  	// === Ponding
  	if(L1toSrf > RNDOFFERR) {
    	// One-pore option
    	if(!ctrl.sw_TPD){
				C_in = _tracers[k]._soilL1->matrix[r][c] ; //L1toSrf > RNDOFFERR ? _tracers[k]._soilL1->matrix[r][c] : -1000 ;
				_tracers[k]._ponding->matrix[r][c] = Spond_old > RNDOFFERR ?
				 InOutMix(Spond_old, _tracers[k]._ponding->matrix[r][c], L1toSrf, C_in,
						 SrftoChn+SrftoLat, mixmod): C_in;

				// Two-pore domain: return flow only from MW1
			} else {
				// For ponding water, the only input left is return flow
        C_in = _tracers[k]._soilMW1->matrix[r][c] ;//L1toSrf > RNDOFFERR ? _tracers[k]._soilMW1->matrix[r][c] : -1000 ;
        // d_old = _tracers[k]._ponding->matrix[r][c];
        _tracers[k]._ponding->matrix[r][c] = Spond_old > RNDOFFERR ?
           InOutMix(Spond_old, _tracers[k]._ponding->matrix[r][c], L1toSrf, C_in,
               SrftoChn+SrftoLat, mixmod): C_in ;

        /* if(abs(_tracers[k]._ponding->matrix[r][c])>100 or abs(d_old)>100 )
        //if(bsn.getChannelWidth()->matrix[r][c] > 0)
        cout << r << " " << c << "| d2H-MixingRouting2 " << "| Spond_old:" << Spond_old <<
        "| L1toSrf:" << L1toSrf << "| GWtoChn:" << GWtoChn << "| LattoChn:" << LattoChn <<
        "| ChntoLat:" << ChntoLat << "| SrftoLat:" << SrftoLat << "| pond_new:" << pond_new <<
        "| dSrf_new:" << _tracers[k]._surface->matrix[r][c] << "|dSrf_old:" << d_old <<
        "| d2Hchn_lat:" << _FCd2HLattoChn->matrix[r][c]/LattoChn  <<
        "|d2Hgw_tmp:" << d2Hgw_tmp <<
        "|C_in:" << C_in << "| ischannel(>0):" << bsn.getChannelWidth()->matrix[r][c] <<
        "| mixmod: " << mixmod << endl; */
      }

		} // end ponding update

  	// === Channel
		if(FinChn > RNDOFFERR && ctrl.sw_channel && bsn.getChannelWidth()->matrix[r][c] > 0) {

    	// Inputs: ponding (SrftoChn) + lateral channel in + seepage
    	// Outputs : lateral outflow

			// signature of seepage : use 1 for specific artificial "fraction" tracers
			C_GW1toChn = _TracerList[k] == "fGWseep1" or _TracerList[k] == "fGWseep" ?
				1 : _tracers[k]._soilL1->matrix[r][c] ;
			C_GW2toChn = _TracerList[k] == "fGWseep2" or _TracerList[k] == "fGWseep" ?
				1 : _tracers[k]._soilL2->matrix[r][c] ;
			C_GW3toChn = _TracerList[k] == "fGWseep3" or _TracerList[k] == "fGWseep" ?
				1 : _tracers[k]._soilL3->matrix[r][c] ;

    	C_in = (SrftoChn * _tracers[k]._ponding->matrix[r][c] +
				GW1toChn*C_GW1toChn +	GW2toChn*C_GW2toChn + GW3toChn*C_GW3toChn +
            _tracers[k]._FLattoChn->matrix[r][c]) / FinChn ;

      _tracers[k]._channel->matrix[r][c] = Schan_old > RNDOFFERR ?
          InOutMix(Schan_old, _tracers[k]._channel->matrix[r][c], FinChn, C_in,
              ChntoLat, mixmod): C_in;

      _tracers[k]._GW1toChn->matrix[r][c] = GW1toChn > RNDOFFERR ? C_GW1toChn : sqrt(-1);
			_tracers[k]._GW2toChn->matrix[r][c] = GW2toChn > RNDOFFERR ? C_GW2toChn : sqrt(-1);
			_tracers[k]._GW3toChn->matrix[r][c] = GW3toChn > RNDOFFERR ? C_GW3toChn : sqrt(-1);
     	_tracers[k]._SrftoChn->matrix[r][c] = SrftoChn > RNDOFFERR ?
				_tracers[k]._ponding->matrix[r][c] : sqrt(-1);

		} // end update channel

  	// -------------------------------------------------------------------------
	} // end loop on tracers

}
