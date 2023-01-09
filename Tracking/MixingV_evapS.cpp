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
 * MixingV_evapS.cpp
 *
 *  Created on: Jun 21, 2017
 *      Author: Sylvain Kuppel
 */

#include "Basin.h"

void Tracking::MixingV_evapS(Atmosphere &atm, Basin &bsn, Control &ctrl,
			     double &d1, double &theta_new,
			     double Ts, double &etp, double &beta,
			     vector<double> &Trc_evap, int r, int c)
{
  // p-weighted soil evap
  double evapS   = etp * ctrl.dt; // etp > RNDOFFERR ? etp * ctrl.dt : 0.0 ;
  //vegetation-summed Es (until this point)
  double etotS   = bsn.getEvaporationS_all()->matrix[r][c] * ctrl.dt;
  //double SrftoL1 = bsn.getFluxSrftoL1()->matrix[r][c];

  // useful effective volume
  double V_new = theta_new*d1;
  double V_old = V_new + evapS;
  double V_TBnew = 0;
  double V_MWnew = 0;
  double V_TBold = 0;
  double V_MWold = 0;
  double evapS_TB = 0;
  double evapS_MW = 0;

  double d_new, d_evap; // for 2H and 18O
  double d_TBevap, d_MWevap ; // for 2H and 18O

  double theta_MW1 = 0;
  //double poros = 0;

  double C_old = 0;

	int iso = -1 ; // isotopes type (2H or 18O)

	// loop on _tracers --------------------------------------------
	for (unsigned int k = 0; k < _Ntrc; k++){

		// One-pore option: L1-averaged values
		if(!ctrl.sw_TPD) {

			// Fraction (2H and 18O)
			// Safeguard with minimum E value to avoid diverging d_evap values
			if(_TracerList[k] == "2H" or _TracerList[k] == "18O"){

				if(ctrl.sw_frac and V_new/V_old <0.999) {

					if(_TracerList[k] == "2H")
						iso = 0 ;
					if(_TracerList[k] == "18O")
						iso = 1 ;

					Frac_Esoil(atm, bsn, ctrl, V_old, V_new, beta,
			 			_tracers[k]._soilL1->matrix[r][c], d_new, d_evap, Ts, r, c, iso);
					Trc_evap.push_back(d_evap) ;
					_tracers[k]._soilL1->matrix[r][c] = d_new;

				} else {
					// If no fractionation or negligible E, only update E
					Trc_evap.push_back(evapS > RNDOFFERR ? _tracers[k]._soilL1->matrix[r][c] : sqrt(-1));
				}

			} else if(_TracerList[k] == "Cl"){
				// Chloride : evapoconcentration, only update L1
				Trc_evap.push_back(0) ;
				_tracers[k]._soilL1->matrix[r][c] = \
					_tracers[k]._soilL1->matrix[r][c] / (1 - evapS / V_old);

			} else {
				// Other tracers: evap signature = soilL1
				Trc_evap.push_back(evapS > RNDOFFERR ? _tracers[k]._soilL1->matrix[r][c] : sqrt(-1));
			}

		} // end !ctrl.sw_TPD

		// Two-pore domain ----------------------------------------------------------------------------
  	if(ctrl.sw_TPD){

    	theta_MW1 = bsn.getMoistureMW1()->matrix[r][c];
    	//poros = bsn.getPorosityL1()->matrix[r][c];
    	V_TBold = min<double>(V_old, theta_MW1*d1);
    	V_MWold = max<double>(0, V_old - V_TBold);
    	//evapS_MW = min<double>(evapS*(poros - theta_MW1)/(poros - bsn.getSoilMoistR()->matrix[r][c]),
    	//			   V_MWold);
    	// Evaporation takes from both domains proportionnally to their content (and not of
    	// relative pore volume, as before)
    	evapS_MW = evapS * V_MWold / V_old;
    	evapS_TB = evapS - evapS_MW;
    	V_MWnew = V_MWold - evapS_MW;
    	V_TBnew = V_TBold - evapS_TB;

			// Fraction (2H and 18O)
			// Safeguard with minimum E value to avoid diverging d_evap values
    	if(ctrl.sw_frac && V_new/V_old <0.999 &&
					(_TracerList[k] == "2H" or _TracerList[k] == "18O")) {

				if(_TracerList[k] == "2H")
					iso = 0 ;
				if(_TracerList[k] == "18O")
					iso = 1 ;

				Frac_Esoil(atm, bsn, ctrl, V_TBold, V_TBnew, beta,
					_tracers[k]._soilTB1->matrix[r][c], d_new, d_TBevap, Ts, r, c, iso);

				if(abs(d_new)>100)
					cout << r << " " << c << " " << _TracerList[k] <<
					"| dTB1_new:" << d_new << "| dTB1_old:" << _tracers[k]._soilTB1->matrix[r][c] <<
					"| VTBold:" << V_TBold << "| VTBnew:" << V_TBnew << "| evapS_TB: " << evapS_TB << endl;

				_tracers[k]._soilTB1->matrix[r][c] = d_new;

				 // Mobile water
				 if(V_MWold > RNDOFFERR){
				   Frac_Esoil(atm, bsn, ctrl, V_MWold, V_MWnew, beta,
				      _tracers[k]._soilMW1->matrix[r][c], d_new, d_MWevap, Ts, r, c, iso);

				  if(abs(d_new)>100)
				      cout << r << " " << c << " " << _TracerList[k] <<
					"| dMW1_new:" << d_new << "| dMW1_old:" << _tracers[k]._soilMW1->matrix[r][c] <<
					"| VMWold:" << V_MWold << "| VMWnew:" << V_MWnew <<  "| evapS_MW: " << evapS_MW << endl;

					_tracers[k]._soilMW1->matrix[r][c] = d_new;

				  }

					Trc_evap.push_back((d_TBevap*evapS_TB+d_MWevap*evapS_MW)/evapS);


			} else if(_TracerList[k] == "2H" or _TracerList[k] == "18O") {
				// If no fractionation or negligible E, only update E
				Trc_evap.push_back(evapS > RNDOFFERR ?
					(evapS_TB*_tracers[k]._soilTB1->matrix[r][c] +
						evapS_MW*_tracers[k]._soilMW1->matrix[r][c]) / evapS : sqrt(-1));
			}

			// Chloride : evapoconcentration, only update L1
			if(_TracerList[k] == "Cl"){
				Trc_evap.push_back(0) ;
				_tracers[k]._soilTB1->matrix[r][c] = \
					_tracers[k]._soilTB1->matrix[r][c] / (1 - evapS_TB / V_TBold);
				if(V_MWold > RNDOFFERR)
					_tracers[k]._soilMW1->matrix[r][c] = \
						_tracers[k]._soilMW1->matrix[r][c] / (1 - evapS_MW / V_MWold);
			}

			// Other tracers: evap signature = soilMW
			if(_TracerList[k] != "2H" && _TracerList[k] != "18O" && _TracerList[k] != "Cl"){
					Trc_evap.push_back(evapS > RNDOFFERR ?
						(evapS_TB*_tracers[k]._soilTB1->matrix[r][c] +
							evapS_MW*_tracers[k]._soilMW1->matrix[r][c]) / evapS : sqrt(-1));
			}

		} // end ctrl.sw_TPD

    // --------------------------------------------------------------------------------

  	// Finally, update summed evap values (soil values already done)
  	if(evapS > RNDOFFERR){

    	_tracers[k]._evapS_sum->matrix[r][c] = InputMix(etotS,
				_tracers[k]._evapS_sum->matrix[r][c], evapS, Trc_evap[k]);

			// Two-pore case: flow from mobile to tightly-bound
    	if(ctrl.sw_TPD){
      	C_old = _tracers[k]._soilTB1->matrix[r][c];
      	_tracers[k]._soilTB1->matrix[r][c] = InputMix(V_TBnew, _tracers[k]._soilTB1->matrix[r][c],
					min<double>(theta_MW1*d1 - V_TBnew, V_MWnew),	_tracers[k]._soilMW1->matrix[r][c]) ;

				if((_TracerList[k] == "2H" or _TracerList[k] == "18O") &&
						abs(_tracers[k]._soilTB1->matrix[r][c])>100)
					cout << r << " " << c << " " << _TracerList[k] <<
	  			"| dTB1_new:" << _tracers[k]._soilTB1->matrix[r][c] << "| dTB1_old:" << C_old <<
	  			"| dMW1:" << _tracers[k]._soilMW1->matrix[r][c] <<
	  			"| VTBold:" << V_TBold << "| VTBnew:" << V_TBnew <<  "| E_TB:" << evapS_TB <<
	  			"| VMWold:" << V_MWold << "| VTBnew:" << V_MWnew <<  "| E_MW:" << evapS_MW <<
	  			"| V_old:" << V_old << "| V_new:" << V_new <<  "| E:" << evapS <<
	  			"| VMW:" << theta_MW1*d1 << "| theta_MW1:" << theta_MW1 <<
	  			"| MWtoTB:" << min<double>(theta_MW1*d1 - V_TBnew, V_MWnew) << endl;
    	}

  	}

		// -----------------------------------------------------------------------------------
  } // end loop on tracers

// -----------------------------------------------------------------------------------
}
