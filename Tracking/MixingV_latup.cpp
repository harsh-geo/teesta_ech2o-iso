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
  double d2Hin = 0;
  double d18Oin = 0;
  double cClin = 0;
  double Agein= 0;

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

  // Layer 3 --------------------------------------------------------------------

  if(LattoGW3 > RNDOFFERR){
    if(ctrl.sw_2H){
      d2Hin = _Fd2HLattoGW3->matrix[r][c] / LattoGW3 ;
      _d2Hsoil3->matrix[r][c] = InOutMix(theta3_old*d3, _d2Hsoil3->matrix[r][c],
					 LattoGW3, d2Hin, L3toL2+GW3toLat+GW3toChn, mixmod);
      //_d2Hgroundwater->matrix[r][c] = _d2Hsoil3->matrix[r][c];
    }
    if(ctrl.sw_18O){
      d18Oin = _Fd18OLattoGW3->matrix[r][c] / LattoGW3 ;
      _d18Osoil3->matrix[r][c] = InOutMix(theta3_old*d3, _d18Osoil3->matrix[r][c],
					  LattoGW3, d18Oin, L3toL2+GW3toLat+GW3toChn, mixmod);
      //_d18Ogroundwater->matrix[r][c] = _d18Osoil3->matrix[r][c];
    }
    if(ctrl.sw_Cl){
      cClin = _FcClLattoGW3->matrix[r][c] / LattoGW3 ;
      _cClsoil3->matrix[r][c] = InOutMix(theta3_old*d3, _cClsoil3->matrix[r][c],
					  LattoGW3, cClin, L3toL2+GW3toLat+GW3toChn, mixmod);
      //_cClgroundwater->matrix[r][c] = _cClsoil3->matrix[r][c];
    }
    if(ctrl.sw_Age){
      Agein = _FAgeLattoGW3->matrix[r][c] / LattoGW3 ;
      _Agesoil3->matrix[r][c] = InOutMix(theta3_old*d3, _Agesoil3->matrix[r][c],
					 LattoGW3, Agein, L3toL2+GW3toLat+GW3toChn, mixmod);
      //_Agegroundwater->matrix[r][c] = _Agesoil3->matrix[r][c];
    }
  }

  // Layer 2 ------------------------------------------------------------------------

  // If two-pore domain activated
  if(ctrl.sw_TPD && (L3toL2 > RNDOFFERR or LattoGW2 > RNDOFFERR)){

    // Tightly-bound
    if(ctrl.sw_2H)
      _d2H_TB2->matrix[r][c] = InputMix(std::min<double>(theta2_old,theta_MW2)*d2,
					_d2H_TB2->matrix[r][c],	L3toTB2, _d2Hsoil3->matrix[r][c]);
    if(ctrl.sw_18O)
      _d18O_TB2->matrix[r][c] = InputMix(std::min<double>(theta2_old,theta_MW2)*d2,
					 _d18O_TB2->matrix[r][c], L3toTB2, _d18Osoil3->matrix[r][c]);
    if(ctrl.sw_Cl)
      _cCl_TB2->matrix[r][c] = InputMix(std::min<double>(theta2_old,theta_MW2)*d2,
					 _cCl_TB2->matrix[r][c], L3toTB2, _cClsoil3->matrix[r][c]);
    if(ctrl.sw_Age)
      _Age_TB2->matrix[r][c] = InputMix(std::min<double>(theta2_old,theta_MW2)*d2,
					_Age_TB2->matrix[r][c],	L3toTB2, _Agesoil3->matrix[r][c]);

    // Mobile water
    if(ctrl.sw_2H)
      _d2H_MW2->matrix[r][c] = std::max<double>(0,theta2_old-theta_MW2) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta2_old-theta_MW2)*d2, _d2H_MW2->matrix[r][c],
		 L3toMW2, _d2Hsoil3->matrix[r][c], L2toL1, mixmod) : _d2Hsoil3->matrix[r][c] ;

    if(ctrl.sw_18O)
      _d18O_MW2->matrix[r][c] = std::max<double>(0,theta2_old-theta_MW2) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta2_old-theta_MW2)*d2, _d18O_MW2->matrix[r][c],
		 L3toMW2, _d18Osoil3->matrix[r][c], L2toL1, mixmod) : _d18Osoil3->matrix[r][c] ;

    if(ctrl.sw_Cl)
      _cCl_MW2->matrix[r][c] = std::max<double>(0,theta2_old-theta_MW2) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta2_old-theta_MW2)*d2, _cCl_MW2->matrix[r][c],
		 L3toMW2, _cClsoil3->matrix[r][c], L2toL1, mixmod) : _cClsoil3->matrix[r][c] ;

    if(ctrl.sw_Age)
      _Age_MW2->matrix[r][c] = std::max<double>(0,theta2_old-theta_MW2) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta2_old-theta_MW2)*d2, _Age_MW2->matrix[r][c],
		 L3toMW2, _Agesoil3->matrix[r][c], L2toL1, mixmod) : _Agesoil3->matrix[r][c] ;

  } else if (L3toL2 > RNDOFFERR or LattoGW2 > RNDOFFERR) {

		// One-pore option

		if(ctrl.sw_2H){
			d2Hin = (_Fd2HLattoGW2->matrix[r][c]+L3toL2*_d2Hsoil3->matrix[r][c]) / (LattoGW2+L3toL2) ;
			_d2Hsoil2->matrix[r][c] = InOutMix(theta2_old*d2, _d2Hsoil2->matrix[r][c],
					 LattoGW2+L3toL2, d2Hin, L2toL1+GW2toLat+GW2toChn, mixmod);
		}
		if(ctrl.sw_18O){
			d18Oin = (_Fd18OLattoGW2->matrix[r][c]+L3toL2*_d18Osoil3->matrix[r][c]) / (LattoGW2+L3toL2) ;
			_d18Osoil2->matrix[r][c] = InOutMix(theta2_old*d2, _d18Osoil2->matrix[r][c],
					 LattoGW2+L3toL2, d18Oin, L2toL1+GW2toLat+GW2toChn, mixmod);
		}
		if(ctrl.sw_Cl){
			cClin = (_FcClLattoGW2->matrix[r][c]+L3toL2*_cClsoil3->matrix[r][c]) / (LattoGW2+L3toL2) ;
			_cClsoil2->matrix[r][c] = InOutMix(theta2_old*d2, _cClsoil2->matrix[r][c],
					 LattoGW2+L3toL2, cClin, L2toL1+GW2toLat+GW2toChn, mixmod);
		}
		if(ctrl.sw_Age){
			Agein = (_FAgeLattoGW2->matrix[r][c]+L3toL2*_Agesoil3->matrix[r][c]) / (LattoGW2+L3toL2) ;
			_Agesoil2->matrix[r][c] = InOutMix(theta2_old*d2, _Agesoil2->matrix[r][c],
					 LattoGW2+L3toL2, Agein, L2toL1+GW2toLat+GW2toChn, mixmod);
		}

  }

  // Layer 1 ------------------------------------------------------------------------

  // If two-pore domain activated: return flow only from MW2
  if(ctrl.sw_TPD && (L2toL1 > RNDOFFERR or LattoGW1 > RNDOFFERR)){
    // Tightly-bound
    if(ctrl.sw_2H){
      d_old = _d2H_TB1->matrix[r][c];
      _d2H_TB1->matrix[r][c] = InputMix(std::min<double>(theta1_old,theta_MW1)*d1,
					_d2H_TB1->matrix[r][c],
					MW2toTB1, _d2H_MW2->matrix[r][c]);

      if(abs(_d2H_TB1->matrix[r][c])>100)
	cout << r << " " << c << "| d2H " <<
	  "| dTB1_new:" << _d2H_TB1->matrix[r][c] << "| dTB1_old:" << d_old <<
	  "| dMW2:" << _d2H_MW2->matrix[r][c] << "| MW2toTB1:" << MW2toTB1 << endl;
    }
    if(ctrl.sw_18O){
      d_old = _d18O_TB1->matrix[r][c];
      _d18O_TB1->matrix[r][c] = InputMix(std::min<double>(theta1_old,theta_MW1)*d1,
					 _d18O_TB1->matrix[r][c],
					 MW2toTB1, _d18O_MW2->matrix[r][c]);

      if(abs(_d18O_TB1->matrix[r][c])>100)
	cout << r << " " << c << "| d18O " <<
	  "| dTB1_new:" << _d18O_TB1->matrix[r][c] << "| dTB1_old:" << d_old <<
	  "| dMW2:" << _d18O_MW2->matrix[r][c] << "| MW2toTB1:" << MW2toTB1 << endl;
    }
    if(ctrl.sw_Cl)
      _cCl_TB1->matrix[r][c] = InputMix(std::min<double>(theta1_old,theta_MW1)*d1,
					_cCl_TB1->matrix[r][c],
					MW2toTB1, _cCl_MW2->matrix[r][c]);
    if(ctrl.sw_Age)
      _Age_TB1->matrix[r][c] = InputMix(std::min<double>(theta1_old,theta_MW1)*d1,
					_Age_TB1->matrix[r][c],
					MW2toTB1, _Age_MW2->matrix[r][c]);

    // Mobile water
    if(ctrl.sw_2H){
      d_old = _d2H_MW1->matrix[r][c];
      _d2H_MW1->matrix[r][c] = std::max<double>(0,theta1_old-theta_MW1) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta1_old-theta_MW1)*d1, _d2H_MW1->matrix[r][c],
		 MW2toMW1, _d2H_MW2->matrix[r][c], L1toSrf, mixmod) : _d2H_MW2->matrix[r][c] ;

      if(abs(_d2H_MW1->matrix[r][c])>100 ) //or (r==80 && c==119))
	cout << r << " " << c << "| d2H " <<
	  "| dMW1_new:" << _d2H_MW1->matrix[r][c] << "| dMW1_old:" << d_old <<
	  "| dMW2:" << _d2H_MW2->matrix[r][c] <<
	  "| MW2toMW1:" << MW2toMW1 << "| MW1toSrf:" << L1toSrf << endl;
    }
    if(ctrl.sw_18O){
      d_old = _d18O_MW1->matrix[r][c];
      _d18O_MW1->matrix[r][c] = std::max<double>(0,theta1_old-theta_MW1) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta1_old-theta_MW1)*d1, _d18O_MW1->matrix[r][c],
		 MW2toMW1, _d18O_MW2->matrix[r][c], L1toSrf, mixmod) : _d18O_MW2->matrix[r][c] ;

      if(abs(_d18O_MW1->matrix[r][c])>100)// or (r==80 && c==119))
	cout << r << " " << c << "| d2H " <<
	  "| dMW1_new:" << _d18O_MW1->matrix[r][c] << "| dMW1_old:" << d_old <<
	  "| dMW2:" << _d18O_MW2->matrix[r][c] <<
	  "| MW2toMW1:" << MW2toMW1 << "| MW1toSrf:" << L1toSrf << endl;
    }

    if(ctrl.sw_Cl)
      _cCl_MW1->matrix[r][c] = std::max<double>(0,theta1_old-theta_MW1) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta1_old-theta_MW1)*d1, _cCl_MW1->matrix[r][c],
		 MW2toMW1, _cCl_MW2->matrix[r][c], L1toSrf, mixmod) : _cCl_MW2->matrix[r][c] ;

    if(ctrl.sw_Age)
      _Age_MW1->matrix[r][c] = std::max<double>(0,theta1_old-theta_MW1) > RNDOFFERR ?
	InOutMix(std::max<double>(0,theta1_old-theta_MW1)*d1, _Age_MW1->matrix[r][c],
		 MW2toMW1, _Age_MW2->matrix[r][c], L1toSrf, mixmod) : _Age_MW2->matrix[r][c] ;

  } else if (L2toL1 > RNDOFFERR or LattoGW1 > RNDOFFERR) {

		// One-pore option

		if(ctrl.sw_2H){
			d2Hin = (_Fd2HLattoGW1->matrix[r][c]+L2toL1*_d2Hsoil2->matrix[r][c]) / (LattoGW1+L2toL1) ;
			_d2Hsoil1->matrix[r][c] = InOutMix(theta1_old*d1, _d2Hsoil1->matrix[r][c],
					 LattoGW1+L2toL1, d2Hin, L1toSrf+GW1toLat+GW1toChn, mixmod);
		}
		if(ctrl.sw_18O){
			d18Oin = (_Fd18OLattoGW1->matrix[r][c]+L2toL1*_d18Osoil2->matrix[r][c]) / (LattoGW1+L2toL1) ;
			_d18Osoil1->matrix[r][c] = InOutMix(theta1_old*d1, _d18Osoil1->matrix[r][c],
					 LattoGW1+L2toL1, d18Oin, L1toSrf+GW1toLat+GW1toChn, mixmod);
		}
		if(ctrl.sw_Cl){
			cClin = (_FcClLattoGW1->matrix[r][c]+L2toL1*_cClsoil2->matrix[r][c]) / (LattoGW1+L2toL1) ;
			_cClsoil1->matrix[r][c] = InOutMix(theta1_old*d1, _cClsoil1->matrix[r][c],
					 LattoGW1+L2toL1, cClin, L1toSrf+GW1toLat+GW1toChn, mixmod);
		}
		if(ctrl.sw_Age){
			Agein = (_FAgeLattoGW1->matrix[r][c]+L2toL1*_Agesoil2->matrix[r][c]) / (LattoGW1+L2toL1) ;
			_Agesoil1->matrix[r][c] = InOutMix(theta1_old*d1, _Agesoil1->matrix[r][c],
					 LattoGW1+L2toL1, Agein, L1toSrf+GW1toLat+GW1toChn, mixmod);
		}
  }

  // Surface --------------------------------------------------------------------------------

  // All cells: ponding signature updated with return flow (outputs are runoff and ponding->channel).
  // Channel cells: channel signature updated with ponding->channel, input discharge, and L3 seepage
  // (output is output discharge).
  // If ponding or channel storage initially null, the propagated signature is that of inputs

  // === Ponding
  if(L1toSrf > RNDOFFERR) {

    // If two-pore domain activated: return flow only from MW1
    if(ctrl.sw_TPD){

      if(ctrl.sw_2H){
        // For ponding water, the only input left is return flow
        d2Hin = _d2H_MW1->matrix[r][c] ;//L1toSrf > RNDOFFERR ? _d2H_MW1->matrix[r][c] : -1000 ;

        // d_old = _d2Hponding->matrix[r][c];
        _d2Hponding->matrix[r][c] = Spond_old > RNDOFFERR ?
           InOutMix(Spond_old, _d2Hponding->matrix[r][c], L1toSrf, d2Hin,
               SrftoChn+SrftoLat, mixmod): d2Hin ;

        /* if(abs(_d2Hponding->matrix[r][c])>100 or abs(d_old)>100 )
        //if(bsn.getChannelWidth()->matrix[r][c] > 0)
        cout << r << " " << c << "| d2H-MixingRouting2 " << "| Spond_old:" << Spond_old <<
        "| L1toSrf:" << L1toSrf << "| GWtoChn:" << GWtoChn << "| LattoChn:" << LattoChn <<
        "| ChntoLat:" << ChntoLat << "| SrftoLat:" << SrftoLat << "| pond_new:" << pond_new <<
        "| dSrf_new:" << _d2Hsurface->matrix[r][c] << "|dSrf_old:" << d_old <<
        "| d2Hchn_lat:" << _FCd2HLattoChn->matrix[r][c]/LattoChn  <<
        "|d2Hgw_tmp:" << d2Hgw_tmp <<
        "|d2Hin:" << d2Hin << "| ischannel(>0):" << bsn.getChannelWidth()->matrix[r][c] <<
        "| mixmod: " << mixmod << endl; */
      }

      if(ctrl.sw_18O){
        // For ponding water, the only input left is return flow
        d18Oin = _d18O_MW1->matrix[r][c] ;//L1toSrf > RNDOFFERR ? _d18O_MW1->matrix[r][c] : -1000 ;

        // d_old = _d18Oponding->matrix[r][c];
        _d18Oponding->matrix[r][c] = Spond_old > RNDOFFERR ?
           InOutMix(Spond_old, _d18Oponding->matrix[r][c], L1toSrf, d18Oin,
               SrftoChn+SrftoLat, mixmod): d18Oin ;

        /* if(abs(_d18Oponding->matrix[r][c])>100 or abs(d_old)>100 )
        //if(bsn.getChannelWidth()->matrix[r][c] > 0)
        cout << r << " " << c << "| d18O-MixingRouting2 " << "| Spond_old:" << Spond_old <<
        "| L1toSrf:" << L1toSrf << "| GWtoChn:" << GWtoChn << "| LattoChn:" << LattoChn <<
        "| ChntoLat:" << ChntoLat << "| SrftoLat:" << SrftoLat << "| pond_new:" << pond_new <<
        "| dSrf_new:" << _d18Osurface->matrix[r][c] << "|dSrf_old:" << d_old <<
        "| d18Ochn_lat:" << _FCd18OLattoChn->matrix[r][c]/LattoChn  <<
        "|d18Ogw_tmp:" << d18Ogw_tmp <<
        "|d18Oin:" << d18Oin << "| ischannel(>0):" << bsn.getChannelWidth()->matrix[r][c] <<
        "| mixmod: " << mixmod << endl; */
      }

      if(ctrl.sw_Cl){
        // For ponding water, the only input left is return flow
        cClin = _cCl_MW1->matrix[r][c] ; //L1toSrf > RNDOFFERR ? _cCl_MW1->matrix[r][c] : 0.0 ;

        _cClponding->matrix[r][c] = Spond_old > RNDOFFERR ?
              InOutMix(Spond_old, _cClponding->matrix[r][c], L1toSrf, cClin,
                  SrftoChn+SrftoLat, mixmod): cClin;
      }

      if(ctrl.sw_Age) {
          // For ponding water, the only input left is return flow
          Agein = _Age_MW1->matrix[r][c] ; //L1toSrf > RNDOFFERR ? _Age_MW1->matrix[r][c] : 0.0 ;

          _Ageponding->matrix[r][c] = Spond_old > RNDOFFERR ?
            InOutMix(Spond_old, _Ageponding->matrix[r][c], L1toSrf, Agein,
                SrftoChn+SrftoLat, mixmod): Agein;
      }

    } else {  // -- If single pore domain

      // For ponding water, the only input left is return flow
      if(ctrl.sw_2H){
        d2Hin = _d2Hsoil1->matrix[r][c] ; //L1toSrf > RNDOFFERR ? _d2Hsoil1->matrix[r][c] : -1000 ;
           _d2Hponding->matrix[r][c] = Spond_old > RNDOFFERR ?
           InOutMix(Spond_old, _d2Hponding->matrix[r][c], L1toSrf, d2Hin,
               SrftoChn+SrftoLat, mixmod): d2Hin;
      }

      if(ctrl.sw_18O){
        d18Oin = _d18Osoil1->matrix[r][c] ; //L1toSrf > RNDOFFERR ? _d18Osoil1->matrix[r][c] : -1000 ;

        _d18Oponding->matrix[r][c] = Spond_old > RNDOFFERR ?
           InOutMix(Spond_old, _d18Oponding->matrix[r][c], L1toSrf, d18Oin,
               SrftoChn+SrftoLat, mixmod): d18Oin;

      }

      if(ctrl.sw_Cl){
        cClin = _cClsoil1->matrix[r][c] ; //L1toSrf > RNDOFFERR ? _cClsoil1->matrix[r][c] : 0.0 ;

        _cClponding->matrix[r][c] = Spond_old > RNDOFFERR ?
            InOutMix(Spond_old, _cClponding->matrix[r][c], L1toSrf, cClin,
                SrftoChn+SrftoLat, mixmod): cClin;
      }

      if(ctrl.sw_Age) {
          // For ponding water, the only input left is return flow
    	    Agein = _Agesoil1->matrix[r][c] ; //L1toSrf > RNDOFFERR ? _Agesoil1->matrix[r][c] : 0.0 ;

    	    _Ageponding->matrix[r][c] = Spond_old > RNDOFFERR ?
            InOutMix(Spond_old, _Ageponding->matrix[r][c], L1toSrf, Agein,
                SrftoChn+SrftoLat, mixmod): Agein;
      }

    } // end else swTPD

  } // end ponding update

  // === Channel

  if(FinChn > RNDOFFERR && ctrl.sw_channel && bsn.getChannelWidth()->matrix[r][c] > 0) {

    // Inputs: ponding (SrftoChn) + lateral channel in + seepage
    // Outputs : lateral outflow
    if(ctrl.sw_2H){

      d2Hin = (SrftoChn * _d2Hponding->matrix[r][c] + GW1toChn * _d2Hsoil1->matrix[r][c] +
				GW2toChn * _d2Hsoil2->matrix[r][c] + GW3toChn * _d2Hsoil3->matrix[r][c] +
            _Fd2HLattoChn->matrix[r][c]) / FinChn ;

      _d2Hchannel->matrix[r][c] = Schan_old > RNDOFFERR ?
          InOutMix(Schan_old, _d2Hchannel->matrix[r][c], FinChn, d2Hin,
              ChntoLat, mixmod): d2Hin;
      _d2HGW1toChn->matrix[r][c] = GW1toChn > RNDOFFERR ? _d2Hsoil1->matrix[r][c] : sqrt(-1);
			_d2HGW2toChn->matrix[r][c] = GW2toChn > RNDOFFERR ? _d2Hsoil2->matrix[r][c] : sqrt(-1);
			_d2HGW3toChn->matrix[r][c] = GW3toChn > RNDOFFERR ? _d2Hsoil3->matrix[r][c] : sqrt(-1);
     	_d2HSrftoChn->matrix[r][c] = SrftoChn > RNDOFFERR ? _d2Hponding->matrix[r][c] : sqrt(-1);
    }

    if(ctrl.sw_18O){

      d18Oin = (SrftoChn * _d18Oponding->matrix[r][c] + GW1toChn * _d18Osoil1->matrix[r][c] +
				GW2toChn * _d18Osoil2->matrix[r][c] + GW3toChn * _d18Osoil3->matrix[r][c] +
            _Fd18OLattoChn->matrix[r][c]) / FinChn ;

      _d18Ochannel->matrix[r][c] = Schan_old > RNDOFFERR ?
          InOutMix(Schan_old, _d18Ochannel->matrix[r][c], FinChn, d18Oin,
              ChntoLat, mixmod): d18Oin;

			_d18OGW1toChn->matrix[r][c] = GW1toChn > RNDOFFERR ? _d18Osoil1->matrix[r][c] : sqrt(-1);
			_d18OGW2toChn->matrix[r][c] = GW2toChn > RNDOFFERR ? _d18Osoil2->matrix[r][c] : sqrt(-1);
			_d18OGW3toChn->matrix[r][c] = GW3toChn > RNDOFFERR ? _d18Osoil3->matrix[r][c] : sqrt(-1);
			_d18OSrftoChn->matrix[r][c] = SrftoChn > RNDOFFERR ? _d18Oponding->matrix[r][c] : sqrt(-1);
    }

    if(ctrl.sw_Cl){

      cClin = (SrftoChn * _cClponding->matrix[r][c] + GW1toChn * _cClsoil1->matrix[r][c] +
				GW2toChn * _cClsoil2->matrix[r][c] + GW3toChn * _cClsoil3->matrix[r][c] +
            _FcClLattoChn->matrix[r][c]) / FinChn ;

      _cClchannel->matrix[r][c] = Schan_old > RNDOFFERR ?
          InOutMix(Schan_old, _cClchannel->matrix[r][c], FinChn, cClin,
              ChntoLat, mixmod): cClin;
			_cClGW1toChn->matrix[r][c] = GW1toChn > RNDOFFERR ? _cClsoil1->matrix[r][c] : sqrt(-1);
			_cClGW2toChn->matrix[r][c] = GW2toChn > RNDOFFERR ? _cClsoil2->matrix[r][c] : sqrt(-1);
			_cClGW3toChn->matrix[r][c] = GW3toChn > RNDOFFERR ? _cClsoil3->matrix[r][c] : sqrt(-1);
     	_cClSrftoChn->matrix[r][c] = SrftoChn > RNDOFFERR ? _cClponding->matrix[r][c] : sqrt(-1);
    }

    if(ctrl.sw_Age) {

      Agein = (SrftoChn * _Ageponding->matrix[r][c] + GW1toChn * _Agesoil1->matrix[r][c] +
				GW2toChn * _Agesoil2->matrix[r][c] + GW3toChn * _Agesoil3->matrix[r][c] +
          _FAgeLattoChn->matrix[r][c]) / FinChn ;

      _Agechannel->matrix[r][c] = Schan_old > RNDOFFERR ?
            InOutMix(Schan_old, _Agechannel->matrix[r][c], FinChn, Agein,
                ChntoLat, mixmod): Agein;
			_AgeGW1toChn->matrix[r][c] = GW1toChn > RNDOFFERR ? _Agesoil1->matrix[r][c] : sqrt(-1);
			_AgeGW2toChn->matrix[r][c] = GW2toChn > RNDOFFERR ? _Agesoil2->matrix[r][c] : sqrt(-1);
			_AgeGW3toChn->matrix[r][c] = GW3toChn > RNDOFFERR ? _Agesoil3->matrix[r][c] : sqrt(-1);
      _AgeSrftoChn->matrix[r][c] = SrftoChn > RNDOFFERR ? _Ageponding->matrix[r][c] : sqrt(-1);
    }

  } // end update channel

  // -------------------------------------------------------------------------------
}
