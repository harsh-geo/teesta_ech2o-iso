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
 * SolveEnergyBalance.cpp
 *
 *  Created on: Jul 9, 2010
 *      Author: Marco.Maneta
 */
#define ARMA_NO_DEBUG //disables armadillo bound checks for speed optimization
#define ARMA_DONT_USE_HDF5
#include <armadillo>
#include "Forest.h"

using namespace arma;

UINT4 Forest::SolveCanopyEnergyBalance(Basin &bas, Atmosphere &atm, Control &ctrl,
				       REAL8 theta_r1, REAL8 theta_r2, REAL8 theta_r3,
				       REAL8 f1, REAL8 f2, REAL8 f3, REAL8 rootdepth,
				       REAL8 psiae, REAL8 bclambda, REAL8 ra,
				       REAL8 &DelCanStor, REAL8 &evap_a,
				       REAL8 &transp_a, REAL8 &transp2_a, REAL8 &transp3_a,
				       REAL8 &LE_a, REAL8 &H_a, REAL8 &netR_a,
				       REAL8 p, UINT4 s, UINT4 r, UINT4 c) {

  //some constants
  //const REAL8 grav = 9.8;
  //const REAL8 Vw = 18e-6; // partial molal volume of water m3 mol-1
  //const REAL8 Rbar = 8.31446; // Universal gas constant in J K-1 mol-1
  //energy balance parameters
  //REAL8 dt = ctrl.dt;
  REAL8 fA, fB, fC; //pooling factors
  //REAL8 temp = 0;
  REAL8 rho_a; //density of air
  REAL8 airRH; //air humidity
  REAL8 airTp; // air temperature
  //REAL8 ea, es; // saturated vapor pressure
  //REAL8 desdTs; // derivative of saturation vapor pressure function with respect to Ts
  REAL8 emissivity; //canopy emissivity
  REAL8 albedo; //canopy albedo
  REAL8 LAI;
  REAL8 BeerK; //Beers-Lambert coefficient
  REAL8 LE, H;
  REAL8 z; //terrain height
  REAL8 gamma; //psychrometric constant
  //REAL8 f1, f2, f3; //root fractions
  //REAL8 f1n ,f2n, f3n;  // "effective" root fraction using 95% rooting depth (rootdepth)

  //REAL8 lambda, lat_heat_vap ; // J.kg-1
  //REAL8 ra_t; //resistance to transpiration ra_t = ra + 1/gc
  REAL8 LET = 0 ; //latent heat of transpiration from each layer
  REAL8 CanStor = 0;
  REAL8 MaxCanStor = 0;

  // Soil relative humidty ~ leaf stoma RH (NoSperry model)
  // used in the calculation of soil vapor pressure for latent heat exchanges
  //REAL8 leafRH;
  // Relative humidity of the leave surface.
  // 1 when leave is saturated with intercepted water, airRH when no water
  REAL8 leavesurfRH;
  //REAL8 dleafRHdT = 0;
  //REAL8 dleafRHdpsi_l = 0;
  //REAL8 dgcdlwp = 0;
  //REAL8 dEdlwp = 0;
  //REAL8 dEdT = 0;
  //REAL8 dLETdlwp =0;
  //REAL8 dLETdT =0;

  // variables for Sperry's model
  REAL8 Sold = 0;  // Soil Saturation at beginning of t
  //REAL8 E = 0; // Temporary calculation of transpiration
  REAL8 maxAv = 0; // MaxAvinator for normalized storage

  REAL8 gc = 0;

  REAL8 lwp_high, lwp_low; //high and low lwp for stomatal model
  //REAL8 dgcdfgspsi = 0;
  //REAL8 dgs_psidpsi = 0;

  REAL8 theta1 = bas.getSoilMoist1()->matrix[r][c];
  REAL8 theta2 = bas.getSoilMoist2()->matrix[r][c];
  REAL8 theta3 = bas.getSoilMoist3()->matrix[r][c];
  //REAL8 theta = 0;
  REAL8 poros1 = bas.getPorosityL1()->matrix[r][c];
  REAL8 poros2 = bas.getPorosityL2()->matrix[r][c];
  REAL8 poros3 = bas.getPorosityL3()->matrix[r][c];
  //
  //REAL8 d = bas.getSoilDepth()->matrix[r][c] ;
  REAL8 d1 = bas.getSoilDepth1()->matrix[r][c] ;
  REAL8 d2 = bas.getSoilDepth2()->matrix[r][c] ;

  // Wilting point for each layer (may differ) and each species
  REAL8 theta_wp, theta_wp2, theta_wp3 ;
  REAL8 RWUmax = 0 ;

  // If depth-dependent pedotransfer functions are used
  REAL8 evap1_a = 0;
  REAL8 evap2_a = 0;
  REAL8 evap3_a = 0;
  // (and if f2 and f3 >0)
  REAL8 LET2 = 0;
  REAL8 LET3 = 0;
  REAL8 LE2 = 0;
  REAL8 LE3 = 0;
  REAL8 H2 = 0;
  REAL8 H3 = 0;
  REAL8 Sold2 = 0;
  REAL8 Sold3 = 0;
  REAL8 gc2 = 0;
  REAL8 gc3 = 0;
  REAL8 bclambda2 = 0;
  REAL8 bclambda3 = 0;
  REAL8 psiae2 = 0;
  REAL8 psiae3 = 0;
  REAL8 maxAv2 = 0;
  REAL8 maxAv3 = 0;

  // temporary outputs from solver subroutine
  REAL8 NR = 0 ;
  REAL8 NR2 = 0 ;
  REAL8 NR3 = 0 ;
  REAL8 Tc = 0 ;
  REAL8 Tc2 = 0 ;
  REAL8 Tc3 = 0 ;
  /* ----------------------------------------- */

  UINT4 nsp = getNumSpecies();

  if (s == nsp - 1) //for bare soil, water reaching the ground is pp times its proportion of the cell
    evap_a = transp_a = LE_a = H_a = netR_a = 0;
  else if (_species[s]._LAI->matrix[r][c] < RNDOFFERR )
    evap_a = transp_a = transp2_a = transp3_a = LE_a = H_a = netR_a = 0;
  else {

    airTp = atm.getTemperature()->matrix[r][c];
    rho_a = AirDensity(airTp); //kgm-3
    
    z = bas.getDEM()->matrix[r][c];
    gamma = PsychrometricConst(101325, z, airTp);
    airRH = atm.getRelativeHumidty()->matrix[r][c];

    //  ea = SatVaporPressure(airTp) * airRH;

    LAI = _species[s]._LAI->matrix[r][c];
    albedo = _species[s].albedo;
    emissivity = _species[s].emissivity;
    BeerK = _species[s].KBeers;

    lwp_low = _species[s].gs_lwp_low;
    lwp_high = _species[s].gs_lwp_high;

    theta_wp = getWiltingPointVWC1(s)->matrix[r][c];
    theta_wp2 = getWiltingPointVWC2(s)->matrix[r][c];
    theta_wp3 = getWiltingPointVWC3(s)->matrix[r][c];

    // Interception storage
    CanStor = getIntercWater(s, r, c);
    MaxCanStor = getMaxCanopyStorage(s, r, c);

    //leafRH = 1; //min<REAL8>(1.0,Calculate_gs_theta(theta, fc, _species[s].WiltingPoint, 2.0));
    //calculates leaf surface relative humidity
    leavesurfRH = airRH + ((1 - airRH) / MaxCanStor) * CanStor;
    //leavesurfRH = CanStor > RNDOFFERR ? 1 : airRH + ((1 - airRH) / MaxCanStor) * CanStor;

    fA =  -4 * emissivity * stefboltz;//pools together net radiation factors
    fB = (-1 / (ra * gamma)) * rho_a * spec_heat_air; // pools together the latent heat factors
    fC = (-1 / (ra)) * rho_a * spec_heat_air; // pools together the sensible heat factors

    evap_a =
      CanStor < MaxCanStor ?
      -CanStor / ctrl.dt * powl((CanStor / MaxCanStor), 0.6) :
      -CanStor / ctrl.dt;

    // ?? (does not seems to be active here, NoSperry approach,
	  // leaf water potential = subsurface water potential)
    // Calculation of conductances necessary for the implementation of Sperry's model
    // to calculate leaf water potential.

    // Soil to root conductance.
    // Adapted from Rodriguez-Iturbe and Porporato (eq 6.4, page 181) for units of hydraulic head
    // ??

    // int k = 0;

    // === System to solve the canopy-level energy balance

    // Classical formulation : the normalized storage terms lumps all
    // layers contribution form the start
    if(ctrl.sw_zPTF == 0){
      // Yet, a weighted average is used, in case porosity changes with depth
      // (e.g. with exponential profile)
      maxAv = f1*(poros1-theta_r1)+f2*(poros2-theta_r2)+f3*(poros3-theta_r3);
      Sold = (f1*(theta1-theta_r1)+f2*(theta2-theta_r2)+f3*(theta3-theta_r3)) / maxAv ;

      // DEBUG
      /*if(Sold>1 or Sold <=0){
	cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold: " << Sold <<
	", Sold_partL1: " << f1*(theta1-theta_r1) <<
	", Sold_partL2: " << f2*(theta2-theta_r2) <<
	", Sold_partL3: " << f3*(theta3-theta_r3) << endl;
	}*/
      // To avoid crash if theta1 = theta_r1 (can happen after soil evap)
      if(Sold<=0 or maxAv < RNDOFFERR)
	Sold = 1e-12;


      // Maximum uptake
      RWUmax = rootdepth *						\
	(f1*std::max<REAL8>(0.0, theta1-std::max<REAL8>(theta_r1, theta_wp))+
	 f2*std::max<REAL8>(0.0, theta2-std::max<REAL8>(theta_r2, theta_wp2))+
	 f3*std::max<REAL8>(0.0, theta3-std::max<REAL8>(theta_r3, theta_wp3)));

      // if(ctrl.current_t_step/86400 == 180)
      //   cout << "[" << r << ", " << c << "," << s << "], RWUmax = " <<
      //     RWUmax*1000*p << " mm/d" << endl;


      // Energy balance system itself
      NoSperryEnergyWaterBalance(bas, atm, ctrl,
				 rootdepth, Sold, maxAv, RWUmax,
				 psiae, bclambda, ra,
				 airTp, airRH, fA, fB, fC,
				 LAI, albedo, emissivity, BeerK,
				 lwp_low, lwp_high, gamma, leavesurfRH,
				 //evap_a, transp_a, lambda, LET, LE, H_a, netR_a, Tc, gc,
				 evap_a, transp_a, LET, LE, H_a, netR_a, Tc, gc,
				 0, p, s, r, c) ;

      //
      LE_a = LET + LE ;
      // Update canopy storage
      DelCanStor -= evap_a * ctrl.dt; // stored for cross-species update

    } else {

      // Energy balance is calculated separately for each layers
      // (allowing for depth-dependent pedotransfer parameters)
      // the resulting quantities are then weight-summed based on
      // root profile fraction
      maxAv = poros1-theta_r1 ;
      Sold = (theta1-theta_r1) / maxAv ;

      RWUmax = rootdepth*std::max<REAL8>(0.0,theta1-std::max<REAL8>(theta_r1,theta_wp));
      //RWUmax = d1*std::max<REAL8>(0.0, theta1-std::max<REAL8>(theta_r1,theta_wp));
      evap1_a = evap_a ;

      // DEBUG
      /*if(Sold>1 or Sold <=0){
	cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold_L1: " << Sold <<
	", th1: " << theta1 << ", poros1: " << poros1 <<
	", th_wp1: " << theta_wp << ", th_r1: " << theta_r1 << endl ;
	}*/
      // To avoid crash if theta1 = theta_r1 (can happen after soil evap)
      if(Sold<=0)
	Sold = 1e-12;


      NoSperryEnergyWaterBalance(bas, atm, ctrl,
				 rootdepth, Sold, maxAv, RWUmax,
				 psiae, bclambda, ra,
				 airTp, airRH, fA, fB, fC,
				 LAI, albedo, emissivity, BeerK,
				 lwp_low, lwp_high, gamma, leavesurfRH,
				 //evap1_a, transp_a, lambda, LET, LE, H, NR, Tc, gc,
				 evap1_a, transp_a, LET, LE, H, NR, Tc, gc,
				 1, p, s, r, c) ;

      if(rootdepth > d1){
	// If there are significant roots in the 2nd layer
	maxAv2 = poros2-theta_r2 ;
	Sold2 = std::min<REAL8>(1.0,std::max<REAL8>(0.0,(theta2 - theta_r2) / maxAv2)) ;

	RWUmax = rootdepth*std::max<REAL8>(0.0,theta2-std::max<REAL8>(theta_r2,theta_wp2));
	//RWUmax = d2*std::max<REAL8>(0.0, theta2-std::max<REAL8>(theta_r2,theta_wp2));
	evap2_a = evap_a ;

	// dEBUG
	/*if(Sold2>1 or Sold2 <=0){
	  cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold_L2: " << Sold2 <<
	  ", th2: " << theta2 << ", poros2: " << poros2 <<
	  ", th_wp2: " << theta_wp2 << ", th_r2: " << theta_r2 << endl ;
	  }*/
	// To avoid crash if theta2 = theta_r2 (unlikely)
	if(Sold2<=0)
    	  Sold2 = 1e-12;


	bclambda2 = bas.getBClambdaL2()->matrix[r][c];
	psiae2 = bas.getPsiAEL2()->matrix[r][c];

	NoSperryEnergyWaterBalance(bas, atm, ctrl,
				   rootdepth, Sold2, maxAv2, RWUmax,
				   psiae2, bclambda2, ra,
				   airTp, airRH, fA, fB, fC,
				   LAI, albedo, emissivity, BeerK,
				   lwp_low, lwp_high, gamma, leavesurfRH,
				   //evap2_a, transp2_a, lambda2, LET2, LE2, H2, NR2, Tc2, gc2,
				   evap2_a, transp2_a, LET2, LE2, H2, NR2, Tc2, gc2,
				   2, p, s, r, c) ;
      }

      if(rootdepth > (d1+d2)){
	// If there are significant roots in the 2nd layer
	maxAv3 = poros3-theta_r3 ;
	Sold3 = std::min<REAL8>(1.0,std::max<REAL8>(0.0,(theta3 - theta_r3) / maxAv3)) ;

	RWUmax = rootdepth*std::max<REAL8>(0.0,theta3-std::max<REAL8>(theta_r3,theta_wp3));
	//RWUmax = d3*std::max<REAL8>(0.0, theta3-std::max<REAL8>(theta_r3,theta_wp3));
	evap3_a = evap_a ;

	//DEBUG
	/*if(Sold3>1 or Sold3 <=0){
	  cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold_L3: " << Sold3 <<
	  ", th3: " << theta3 << ", poros3: " << poros3 <<
	  ", th_wp3: " << theta_wp3 << ", th_r3: " << theta_r3 << endl ;
	  }*/
	// To avoid crash if theta3 = theta_r3
	if(Sold3<=0)
	  Sold3 = 1e-12;

	bclambda3 = bas.getBClambdaL3()->matrix[r][c];
	psiae3 = bas.getPsiAEL3()->matrix[r][c];

	NoSperryEnergyWaterBalance(bas, atm, ctrl,
				   rootdepth, Sold3, maxAv3, RWUmax,
				   psiae3, bclambda3, ra,
				   airTp, airRH, fA, fB, fC,
				   LAI, albedo, emissivity, BeerK,
				   lwp_low, lwp_high, gamma, leavesurfRH,
				   //evap3_a, transp3_a, lambda3, LET3, LE3, H3, NR3, Tc3, gc3,
				   evap3_a, transp3_a, LET3, LE3, H3, NR3, Tc3, gc3,
				   3, p, s, r, c) ;
      }

      // Weighted summed based on effective root fraction
      evap_a = f1*evap1_a + f2*evap2_a + f3*evap3_a;
      // For transpiration, the layered values are passed on to SolveCanopyFluxes
      transp_a = f1*transp_a ;
      transp2_a = f2*transp2_a ;
      transp3_a = f3*transp3_a;
      LE  = f1*LE + f2*LE2 + f3*LE3 ;
      LET = f1*LET + f2*LET2 + f3*LET3 ;
      LE_a = LE + LET ;
      H_a   = f1*H + f2*H2 + f3*H3 ;
      netR_a = f1*NR + f2*NR2 + f3*NR3 ;
      Tc = f1*Tc + f2*Tc2 + f3*Tc3 ;
      gc = f1*gc + f2*gc2 + f3*gc3 ;

      // Evap - Latent heat conversion: weighted average (for lack of
      // a more consistnet solution)
      // lambda = f1*lambda + f2*lambda2 + f3*lambda3;

      // Update canopy storage
      DelCanStor -= evap_a * ctrl.dt; // stored for cross-species update

      _species[s]._Temp_c->matrix[r][c] = Tc ;
      _species[s]._NetR_Can->matrix[r][c] = netR_a ; //Net radiation
      _species[s]._LatHeat_CanE->matrix[r][c] = LE ; // Latent heat of canopy evap
      _species[s]._LatHeat_CanT->matrix[r][c] = LET; // Latent heat of transpiration
      _species[s]._SensHeat_Can->matrix[r][c] = H_a ; //SensHeatCanopy(atm, ra, x[2], r, c);

      _species[s]._Einterception->matrix[r][c] = evap_a;
      _species[s]._Transpiration->matrix[r][c] = transp_a + transp2_a + transp3_a ;
      _species[s]._ET->matrix[r][c] = transp_a + transp2_a + transp3_a + evap_a;
      // then Es is added in surface routines
      _species[s]._WaterStorage->matrix[r][c] -= evap_a * ctrl.dt; //species-level
      _species[s]._CanopyConductance->matrix[r][c] = gc ;

    } // end if sw_zPFT

    // // == Final calculations for all cases

    // // Evaporation rate //swap sign since outgoing evaporation is negative and
    // // we accumulate it as positive. Also checks for negative evap
    // evap_a = std::min<REAL8>(-evap_a, fabs(-LE / (rho_w * lambda)));
    // // Update canopy storage
    // DelCanStor -= evap_a * ctrl.dt; // stored for cross-species update
    // _species[s]._WaterStorage->matrix[r][c] -= evap_a * ctrl.dt; //species-level

    // // If the calculated canopy temperature is lower than air temperature make it air temperature
    // _species[s]._Temp_c->matrix[r][c] = Tc ;

    // // if (x[2] < atm.getTemperature()->matrix[r][c]) {
    // // 	x[2] = atm.getTemperature()->matrix[r][c];
    // // 	_species[s]._Temp_c->matrix[r][c] = x[2];
    // // }
    // _species[s]._NetR_Can->matrix[r][c] = netR_a ; //Net radiation
    // _species[s]._LatHeat_CanE->matrix[r][c] = LE ; // Latent heat of canopy evap
    // _species[s]._LatHeat_CanT->matrix[r][c] = LE_a - LE; // Latent heat of transpiration
    // _species[s]._SensHeat_Can->matrix[r][c] = H_a ; //SensHeatCanopy(atm, ra, x[2], r, c);

    // _species[s]._Einterception->matrix[r][c] = evap_a;
    // _species[s]._Transpiration->matrix[r][c] = transp_a + transp2_a + transp3_a ;
    // _species[s]._ET->matrix[r][c] = transp_a + transp2_a + transp3_a + evap_a;
    // // then Es is added in surface routines

  }

  return EXIT_SUCCESS;
}
