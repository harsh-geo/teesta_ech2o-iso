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
 * MixingV_down.cpp
 *
 *  Created on: Jun 21, 2017
 *      Author: Sylvain Kuppel
 */

#include "Basin.h"

void Tracking::MixingV_down(Basin &bsn, Control &ctrl,
			    double &d1, double &d2, double &d3, // double &fc,
			    REAL8 fSchan,
			    int r, int c,
			    int step) // 0 for SolveSurface, 1 for LateralRouting
{

  double theta1_old = bsn.getSoilMoist1()->matrix[r][c];
  double theta2_old = bsn.getSoilMoist2()->matrix[r][c];
  double theta3_old = bsn.getSoilMoist3()->matrix[r][c];

  double LattoSrf = 0;
  double SnowtoSrf = 0;
  double FinSrf = 0;
  double pond_old = 0;
  vector<double> Trc_srf(_Ntrc) ;
	double Trc_in = 0 ;

  double Inftot = bsn.getFluxInfilt()->matrix[r][c] * ctrl.dt;
  double SrftoL1 = bsn.getFluxSrftoL1()->matrix[r][c] * ctrl.dt;
  double L1toL2 = bsn.getFluxL1toL2()->matrix[r][c] * ctrl.dt;
  double L2toL3 = bsn.getFluxL2toL3()->matrix[r][c] * ctrl.dt;
  double Leak = step == 0 ? bsn.getFluxLeakage()->matrix[r][c] * ctrl.dt : 0;

  int mixmod = ctrl.toggle_mix;

  double theta_MW1 = 0;
  double theta_MW2 = 0;
  //double theta_r = 0;
  //double porosity = 0;
  double SrftoTB1 = 0;
  double SrftoMW1 = 0;
  double MW1toTB2 = 0;
  double MW1toMW2 = 0;


	if(ctrl.sw_TPD){
    //theta_r = bsn.getSoilMoistR()->matrix[r][c];
    theta_MW1 = bsn.getMoistureMW1()->matrix[r][c];
    theta_MW2 = bsn.getMoistureMW2()->matrix[r][c];
    //porosity = bsn.getPorosity()->matrix[r][c];
    // Routing to tightly-bound domain: fraction from relative volume of "inactive"-pore domain,
    // limited by the "available space" in tightly-bound domain max(0,d1*(theta_MW-theta1_old))
    SrftoTB1 = std::min<double>(SrftoL1,//*(theta_MW-theta_r)/(porosity-theta_r),
      std::max<double>(0,d1*(theta_MW1-theta1_old)));
    // Remainder directly goes to mobile water
    SrftoMW1 = std::max<double>(0,SrftoL1-SrftoTB1);
    // L2: Percolation only from mobile water in L1
    MW1toTB2 = std::min<double>(L1toL2,//*(theta_MW-theta_r)/(porosity-theta_r),
      std::max<double>(0,d2*(theta_MW2-theta2_old)));
    MW1toMW2 = std::max<double>(0,L1toL2-MW1toTB2);
    // L3: Percolation only from mobile water water in L2 (MW2toL3 = L2toL3).
  }

	// if(SrftoL1>0)
	// 	cout << r << " " << c << " step = " << step << " : SrftoL1 = " << SrftoL1 <<
	// 		", channel width = " << bsn.getChannelWidth()->matrix[r][c] << endl ;

  //double d_old = 0;
	for (unsigned int k = 0; k < _Ntrc ; k++){

		if(step==0){
			// reinitialize
    	_tracers[k]._snowmelt->matrix[r][c] = sqrt(-1) ;
    	_tracers[k]._infilt->matrix[r][c] = sqrt(-1) ;
      _tracers[k]._GW1toChn->matrix[r][c] = sqrt(-1) ;
			_tracers[k]._GW2toChn->matrix[r][c] = sqrt(-1) ;
			_tracers[k]._GW3toChn->matrix[r][c] = sqrt(-1) ;
      _tracers[k]._SrftoChn->matrix[r][c] = sqrt(-1) ;
      _tracers[k]._recharge->matrix[r][c] = sqrt(-1) ;
    }

		

	}

	// === Surface --------------------------------------------------

	if(step == 1){ // if reinfiltrating after lateral flow

  	// Fluxes in
  	SnowtoSrf = bsn.getFluxSnowmelt()->matrix[r][c] * ctrl.dt;
  	LattoSrf = bsn.getFluxLattoSrf()->matrix[r][c] * ctrl.dt;
  	FinSrf = SnowtoSrf + LattoSrf;

    if(FinSrf > RNDOFFERR) {

      pond_old = bsn.getPondingWater()->matrix[r][c] - FinSrf;

      for (unsigned int k = 0; k < _Ntrc ; k++){

				//d_old = _d2Hponding->matrix[r][c];
        Trc_in = 0 ; // add component only if flux > 0 (to avoid nan propagation)

        if(LattoSrf > RNDOFFERR)
          Trc_in += _tracers[k]._FLattoSrf->matrix[r][c] / FinSrf ;
        if(SnowtoSrf > RNDOFFERR)
        	Trc_in += SnowtoSrf*_tracers[k]._snowmelt->matrix[r][c] / FinSrf;

        _tracers[k]._ponding->matrix[r][c] = pond_old > RNDOFFERR ?
				    InOutMix(pond_old, _tracers[k]._ponding->matrix[r][c],
							FinSrf, Trc_in, SrftoL1, mixmod) : Trc_in ;

				/*if(abs(_d2Hponding->matrix[r][c])>100)
	  		cout << r << " " << c << "| d2H-MixingRouting1 " <<
	  		"| dSrf_new:" << _d2Hponding->matrix[r][c] << "|dSrf_old:" << d_old <<
	  		"|d2Hin:" << d2Hin << endl;*/

			}
    }
  } 
  	
  // Signature used for infiltration (local and reported):
  for (unsigned int k = 0; k < _Ntrc ; k++){
  
  	// Signature of surface water to be used for infitlration: 
  	// ponding, except if channel and channel infiltration allowed
  	if (step == 0 && ctrl.sw_channel_infilt &&
	    ctrl.sw_channel && bsn.getChannelWidth()->matrix[r][c] > 0)
  	  Trc_srf[k] = fSchan * _tracers[k]._channel->matrix[r][c] + \
				(1-fSchan)*_tracers[k]._ponding->matrix[r][c];
  	else
    	Trc_srf[k] = _tracers[k]._ponding->matrix[r][c];

  	// Infiltration signature: surface value initially
  	if(step == 0 && SrftoL1 > RNDOFFERR)
     	_tracers[k]._infilt->matrix[r][c] = Trc_srf[k] ;
    // Reinfiltration mixing if needed
  	if(step == 1 && SrftoL1 > RNDOFFERR){
    	// Reinfiltration signal mixes with previous infiltration
    	if(Inftot > SrftoL1)
     		_tracers[k]._infilt->matrix[r][c] = InputMix(Inftot - SrftoL1,
         	_tracers[k]._infilt->matrix[r][c], SrftoL1, Trc_srf[k]) ;
     	else // reinfiltration only (no previous infiltration here)
       	_tracers[k]._infilt->matrix[r][c] = Trc_srf[k] ;
    }
  }

  // === Only if initial infitlration or reinfilt + non-channel
  if(step == 0 || (step==1 && ctrl.sw_reinfilt)) { //&&
   //!(ctrl.sw_channel && bsn.getChannelWidth()->matrix[r][c] > 0))){

		 // Loop on tracer types
		for (unsigned int k = 0; k < _Ntrc ; k++){

			// One pore mode (soil-averaged) --------------------------------------
			if (!ctrl.sw_TPD){

				// Layer 1
				if(SrftoL1>RNDOFFERR){

					// cout << _TracerList[k] << ", C_ponding = " <<
					// 		_tracers[k]._ponding->matrix[r][c] << ", C_infilttot = " <<
					// 		_tracers[k]._infilt->matrix[r][c] << ", C_infilt = " <<
					// 		_tracers[k]._infilt->matrix[r][c] << ", C_L1 = " <<
					// 		_tracers[k]._soilL1->matrix[r][c] << ", CL1new = " ;

					_tracers[k]._soilL1->matrix[r][c] = \
				 		InOutMix(theta1_old*d1, _tracers[k]._soilL1->matrix[r][c],
					 		SrftoL1, Trc_srf[k], L1toL2, mixmod);

					// cout << _tracers[k]._soilL1->matrix[r][c] << endl ;

				}


				// Layer 2
				if (L1toL2 > RNDOFFERR)
					_tracers[k]._soilL2->matrix[r][c] = \
						InOutMix(theta2_old*d2, _tracers[k]._soilL2->matrix[r][c],
			 				L1toL2, _tracers[k]._soilL1->matrix[r][c], L2toL3, mixmod);

				// Layer 3
				if (L2toL3>RNDOFFERR){
			 		_tracers[k]._soilL3->matrix[r][c] = \
						InOutMix(theta3_old*d3, _tracers[k]._soilL3->matrix[r][c],
					 		L2toL3, _tracers[k]._soilL2->matrix[r][c], Leak, mixmod);

					// Recharge...to be updated (it's not only L2 to L3)?
					if(step == 0 || (step == 1 && bsn.getFluxRecharge()->matrix[r][c]*ctrl.dt - L2toL3 < RNDOFFERR))
						_tracers[k]._recharge->matrix[r][c] = _tracers[k]._soilL2->matrix[r][c] ;
					else
			  		_tracers[k]._recharge->matrix[r][c] = \
							InputMix(std::max<double>(0.0,bsn.getFluxRecharge()->matrix[r][c]*ctrl.dt - L2toL3),
			 				_tracers[k]._recharge->matrix[r][c], L2toL3, _tracers[k]._soilL2->matrix[r][c]);
				}

			} else {

				// Two-pore domain ------------------------------------------------

				// Layer 1
				if(SrftoL1>RNDOFFERR){

      		//d_old = _d2H_TB1->matrix[r][c];
	       	_tracers[k]._soilTB1->matrix[r][c] = \
				 		InputMix(std::min<double>(theta1_old,theta_MW1)*d1,
	         	_tracers[k]._soilTB1->matrix[r][c], SrftoTB1, Trc_srf[k]);

					 /*	if(abs(_d2H_TB1->matrix[r][c])>300)
		  	 		cout << r << " " << c << "| d2H " <<
		    		"| dTB1_new:" << _d2H_TB1->matrix[r][c] << "| dTB1_old:" << d_old <<
		    		"| dSrf:" << d2Hsurf << "| SrftoTB1:" << SrftoTB1 << endl;*/

					//d_old = _d2H_MW1->matrix[r][c];
	       	if(SrftoMW1 > RNDOFFERR)
	         	_tracers[k]._soilMW1->matrix[r][c] = \
							std::max<double>(0,theta1_old-theta_MW1) > RNDOFFERR ?
	         		InOutMix(std::max<double>(0,theta1_old-theta_MW1)*d1,
								_tracers[k]._soilMW1->matrix[r][c], SrftoMW1, Trc_srf[k],
									L1toL2, mixmod) : Trc_srf[k] ;

					/*	if(abs(_d2H_MW1->matrix[r][c])>300) // or (r==40 && c==92))
		  		cout << r << " " << c << "| d2H " <<
		    	"| dMW1_new:" << _d2H_MW1->matrix[r][c] << "| dMW1_old:" << d_old <<
		    	"| dSrf:" << d2Hsurf << "| SrftoMW1:" << SrftoMW1 << "| MW1toL2:" << L1toL2 << endl;
	      	}*/
	    	}

				// Layer 2
   			if(L1toL2 > RNDOFFERR){
		 			_tracers[k]._soilTB2->matrix[r][c] = \
		 				InputMix(std::min<double>(theta2_old,theta_MW2)*d2,
       			_tracers[k]._soilTB2->matrix[r][c], MW1toTB2, _tracers[k]._soilMW1->matrix[r][c]);

		 			if(MW1toMW2 > RNDOFFERR)
       			_tracers[k]._soilMW2->matrix[r][c] = \
			 				std::max<double>(0,theta2_old-theta_MW2) > RNDOFFERR ?
       					InOutMix(std::max<double>(0,theta2_old-theta_MW2)*d2, _tracers[k]._soilMW2->matrix[r][c],
         				MW1toMW2, _tracers[k]._soilMW1->matrix[r][c],
									L2toL3, mixmod) : _tracers[k]._soilMW1->matrix[r][c] ;

   			}

				// Layer 3
				if(L2toL3>RNDOFFERR){
					_tracers[k]._soilL3->matrix[r][c] = \
						InOutMix(theta3_old*d3, _tracers[k]._soilL3->matrix[r][c],
    					L2toL3, _tracers[k]._soilMW2->matrix[r][c], Leak, mixmod);

    			if(step == 0 || (step == 1 && bsn.getFluxRecharge()->matrix[r][c]*ctrl.dt - L2toL3 < RNDOFFERR))
      			_tracers[k]._recharge->matrix[r][c] = _tracers[k]._soilMW2->matrix[r][c] ;
    			else
      			_tracers[k]._recharge->matrix[r][c] = \
							InputMix(std::max<double>(0.0,bsn.getFluxRecharge()->matrix[r][c]*ctrl.dt - L2toL3),
        			_tracers[k]._recharge->matrix[r][c], L2toL3, _tracers[k]._soilMW2->matrix[r][c]);

 				}

			} // end if/else ctrl.sw_TPD

  		// -- Leakage : only if first infiltration (in SolveSurfaceFluxes)
			if(step == 0 && Leak > RNDOFFERR){
    		_tracers[k]._leakage->matrix[r][c] = _tracers[k]._soilL3->matrix[r][c];
				/*
				if(ctrl.sw_2H)
				//_d2Hleakage->matrix[r][c] = _d2Hgroundwater->matrix[r][c];
				_d2Hleakage->matrix[r][c] = _d2Hsoil3->matrix[r][c];
				if(ctrl.sw_18O)
				_d18Oleakage->matrix[r][c] = _d18Ogroundwater->matrix[r][c];
				if(ctrl.sw_Cl)
				_cClleakage->matrix[r][c] = _cClgroundwater->matrix[r][c];
				if(ctrl.sw_Age)
				_Ageleakage->matrix[r][c] = _Agegroundwater->matrix[r][c];
				*/
			}

		} // end loop on _tracers

	} // end if step == 0 or reinfilt outside channel cell

}
