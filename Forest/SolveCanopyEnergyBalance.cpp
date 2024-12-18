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
  const REAL8 grav = 9.8;
  const REAL8 Vw = 18e-6; // partial molal volume of water m3 mol-1
  const REAL8 Rbar = 8.31446; // Universal gas constant in J K-1 mol-1
  //energy balance parameters
  REAL8 dt = ctrl.dt;
  REAL8 fA, fB, fC; //pooling factors
  REAL8 temp = 0;
  REAL8 rho_a; //density of air
  REAL8 airRH; //air humidity
  REAL8 airTp; // air temperature
  REAL8 es, ea; // saturated vapor pressure
  REAL8 desdTs; // derivative of saturation vapor pressure function with respect to Ts
  REAL8 emissivity; //canopy emissivity
  REAL8 albedo; //canopy albedo
  REAL8 LAI;
  REAL8 BeerK; //Beers-Lambert coefficient
  REAL8 LE, H;
  REAL8 z; //terrain height
  REAL8 gamma; //psychrometric constant
  //REAL8 f1, f2, f3; //root fractions
  //REAL8 f1n ,f2n, f3n;  // "effective" root fraction using 95% rooting depth (rootdepth)

  REAL8 lambda, lat_heat_vap ; // J.kg-1
  REAL8 ra_t; //resistance to transpiration ra_t = ra + 1/gc
  REAL8 LET = 0 ; //latent heat of transpiration from each layer
  REAL8 CanStor = 0;
  REAL8 MaxCanStor = 0;

  // Soil relative humidty ~ leaf stoma RH (NoSperry model)
  // used in the calculation of soil vapor pressure for latent heat exchanges
  REAL8 leafRH;
  // Relative humidity of the leave surface.
  // 1 when leave is saturated with intercepted water, airRH when no water
  REAL8 leavesurfRH;
  REAL8 dleafRHdT = 0;
  //REAL8 dleafRHdpsi_l = 0;
  //REAL8 dgcdlwp = 0;
  REAL8 dEdlwp = 0;
  REAL8 dEdT = 0;
  REAL8 dLETdlwp =0;
  REAL8 dLETdT =0;

  // variables for Sperry's model
  REAL8 Sold = 0;  // Soil Saturation at beginning of t
  REAL8 E = 0; // Temporary calculation of transpiration
  REAL8 denom = 0; // Denominator for normalized storage

  REAL8 gc = 0;

  REAL8 lwp_high, lwp_low; //high and low lwp for stomatal model
  REAL8 dgcdfgspsi = 0;
  REAL8 dgs_psidpsi = 0;

  REAL8 theta1 = bas.getSoilMoist1()->matrix[r][c];
  REAL8 theta2 = bas.getSoilMoist2()->matrix[r][c];
  REAL8 theta3 = bas.getSoilMoist3()->matrix[r][c];
  //REAL8 theta = 0;
  REAL8 poros1 = bas.getPorosityL1()->matrix[r][c];
  REAL8 poros2 = bas.getPorosityL2()->matrix[r][c];
  REAL8 poros3 = bas.getPorosityL3()->matrix[r][c];
  //
  REAL8 d = bas.getSoilDepth()->matrix[r][c] ;
  REAL8 d1 = bas.getSoilDepth1()->matrix[r][c] ;
  REAL8 d2 = bas.getSoilDepth2()->matrix[r][c] ;
  REAL8 d3 = d - d1 - d2;

  // Wilting point for each layer (may differ) and each species
  REAL8 theta_wp, theta_wp2, theta_wp3 ;
  REAL8 RWUmax = 0 ;

  // If depth-dependent pedotransfer functions are used
  REAL8 evap1_a = 0;
  REAL8 evap2_a = 0;
  REAL8 evap3_a = 0;
  // (and if f2 and f3 >0)
  //REAL8 lambda2 = lat_heat_vap;
  //REAL8 lambda3 = lat_heat_vap;
  REAL8 LET2 = 0;
  REAL8 LET3 = 0;
  REAL8 LE2 = 0;
  REAL8 LE3 = 0;
  REAL8 H2 = 0;
  REAL8 H3 = 0;
  REAL8 ra_t2 = 0;
  REAL8 ra_t3 = 0;
  REAL8 dE2dlwp2 = 0;
  REAL8 dE3dlwp3 = 0;
  REAL8 dE2dT = 0;
  REAL8 dE3dT = 0;
  REAL8 dLET2dlwp2 =0;
  REAL8 dLET3dlwp3 =0;
  REAL8 dLET2dT =0;
  REAL8 dLET3dT =0;
  REAL8 Sold2 = 0;
  REAL8 Sold3 = 0;
  REAL8 gc2 = 0;
  REAL8 gc3 = 0;
  REAL8 dgcdfgspsi2 = 0;
  REAL8 dgcdfgspsi3 = 0;
  REAL8 dgs_psidpsi2 = 0;
  REAL8 dgs_psidpsi3 = 0;
  REAL8 bclambda2 = 0;
  REAL8 bclambda3 = 0;
  REAL8 psiae2 = 0;
  REAL8 psiae3 = 0;
  REAL8 denom2 = 0;
  REAL8 denom3 = 0;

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
    lat_heat_vap = LatHeatVap(airTp); // J.kg-1
    
    z = bas.getDEM()->matrix[r][c];
    gamma = PsychrometricConst(101325, z, airTp);
    airRH = atm.getRelativeHumidty()->matrix[r][c];

    ea = SatVaporPressure(airTp) * airRH;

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

    leafRH = 1; //min<REAL8>(1.0,Calculate_gs_theta(theta, fc, _species[s].WiltingPoint, 2.0));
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

    // First, get the needed dimensions, as the armadillo
    // vectors and matrices have to be declared outside if statements
    int dimvec = 3; // if aggregated profile or

    // layer-explicit RWU dynamics: adjust equation system size depending on
    // the number of layers involved
    if(ctrl.sw_dyn_RWU){ //rootdepth within d
      if(rootdepth > (d1+d2))
    	dimvec += 4 ; // L1, L2 and L3 with root water uptake
      else if(rootdepth > d1)
    	dimvec += 2 ; // if L1 and L2 with root water uptake
    }

    // Without fully-interactive root water uptake dynamics
    if(ctrl.sw_dyn_RWU == 0){

      // Classical formulation : the normalized storage terms lumps all
      // layers contribution form the start
      if(ctrl.sw_zPTF == 0){
	// Yet, a weighted average is used, in case porosity changes with depth
	// (e.g. with exponential profile)
	denom = f1*(poros1-theta_r1)+f2*(poros2-theta_r2)+f3*(poros3-theta_r3);
	Sold = (f1*(theta1-theta_r1)+f2*(theta2-theta_r2)+f3*(theta3-theta_r3)) / denom ;

    	// DEBUG
    	/*if(Sold>1 or Sold <=0){
    	  cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold: " << Sold <<
    	    ", Sold_partL1: " << f1*(theta1-theta_r1) <<
	    ", Sold_partL2: " << f2*(theta2-theta_r2) <<
	    ", Sold_partL3: " << f3*(theta3-theta_r3) << endl;
	    }*/
    	// To avoid crash if theta1 = theta_r1 (can happen after soil evap)
  if(Sold<=0 or denom < RNDOFFERR)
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
				   rootdepth, Sold, denom, RWUmax,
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
    	denom = poros1-theta_r1 ;
    	Sold = (theta1-theta_r1) / denom ;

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
    				   rootdepth, Sold, denom, RWUmax,
    				   psiae, bclambda, ra,
    				   airTp, airRH, fA, fB, fC,
    				   LAI, albedo, emissivity, BeerK,
    				   lwp_low, lwp_high, gamma, leavesurfRH,
    				   //evap1_a, transp_a, lambda, LET, LE, H, NR, Tc, gc,
    				   evap1_a, transp_a, LET, LE, H, NR, Tc, gc,
    				   1, p, s, r, c) ;

    	if(rootdepth > d1){
    	  // If there are significant roots in the 2nd layer
    	  denom2 = poros2-theta_r2 ;
    	  Sold2 = std::min<REAL8>(1.0,std::max<REAL8>(0.0,(theta2 - theta_r2) / denom2)) ;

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
    				     rootdepth, Sold2, denom2, RWUmax,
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
    	  denom3 = poros3-theta_r3 ;
    	  Sold3 = std::min<REAL8>(1.0,std::max<REAL8>(0.0,(theta3 - theta_r3) / denom3)) ;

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
    				     rootdepth, Sold3, denom3, RWUmax,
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

    } else {

      // Energy balance is solved while simultaneously keeping all layers'
      // terms in the system of equations

      colvec x(dimvec);
      colvec deltax(dimvec);
      colvec F(dimvec);
      mat J = zeros<mat>(dimvec,dimvec);

      /* state variables in all cases (here starting in first if for practical reasons):
       * x[0]: Sold (L1) - (degree of saturation in L1 at time t+1)
       * x[1]: psi (L1) - soil water potential in L1 at time t+1
       * x[2]: Ts - Leaf temperature
       */
      denom = poros1-theta_r1 ;
      Sold = (theta1-theta_r1) / denom ;

      // DEBUG
      /*if(Sold>1 or Sold <=0){
    	cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold_L1: " << Sold <<
    	  ", th1: " << theta1 << ", poros1: " << poros1 <<
    	  ", th_wp1: " << theta_wp << ", th_r1: " << theta_r1 << endl ;
    	  }*/
      // To avoid crash if theta1 = theta_r1 (can happen after soil evap)
      if(Sold<=0)
    	Sold = 1e-12;

      if (f2 < RNDOFFERR and f3 < RNDOFFERR) {
        /***
    	    == If there are roots only in layer 1:
    	    all necessary elelemtns defined already
        ***/
        //provide initial guess  for loop
        x[0] = Sold;
        x[1] = psiae / powl(x[0], bclambda);
        x[2] = airTp;

      } else if(f3 < RNDOFFERR){
        /***
    	    == If there are roots only in 2 upper layers:
    	    additional state variables (5 in total)
    	    * x[3]: SoldL2 - (degree of saturation in L2 at time t+1)
    	    * x[4]: psiL2 - soil water potential in L2 at time t+1
    	    */
        denom2 = poros2-theta_r2 ;
        Sold2 = (theta2-theta_r2) / denom2 ;
        bclambda2 = bas.getBClambdaL2()->matrix[r][c];
        psiae2 = bas.getPsiAEL2()->matrix[r][c];
    	// DEBUG
    	/*if(Sold2>1 or Sold2 <=0){
    	  cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold_L2: " << Sold2 <<
    	    ", th2: " << theta2 << ", poros2: " << poros2 <<
    	    ", th_wp2: " << theta_wp2 << ", th_r2: " << theta_r2 << endl ;
    	    }*/
    	// To avoid crash if theta2 = theta_r2 (unlikely?)
    	if(Sold2<=RNDOFFERR)
    	  Sold2 = 1e-12;

        //provide initial guess  for loop
        x[0] = Sold;
        x[1] = psiae / powl(x[0], bclambda);
        x[2] = airTp;
        x[3] = Sold2;
        x[4] = psiae2 / powl(x[3], bclambda2);

      } else {
        /***
        == If there are roots in all 3 layers:
        * additional state variables (7 in total)
        * x[3]: Sold2 - (degree of saturation in L2 at time t+1)
        * x[4]: psiL2 - soil water potential in L2 at time t+1
        * x[5]: Sold3 - (degree of saturation in L3 at time t+1)
        * x[6]: psiL2 - soil water potential in L3 at time t+1
        */
        denom2 = poros2-theta_r2 ;
        Sold2 = (theta2-theta_r2) / denom2 ;
        denom3 = poros3-theta_r3 ;
        Sold3 = (theta3-theta_r3) / denom3 ;

    	// DEBUG
    	/*if(Sold2>1 or Sold2 <=0){
    	  cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold_L2: " << Sold2 <<
    	    ", th2: " << theta2 << ", poros2: " << poros2 <<
    	    ", th_wp2: " << theta_wp2 << ", th_r2: " << theta_r2 << endl ;
    	}
    	// To avoid crash if theta2 = theta_r2 (unlikely?)
    	if(Sold3>1 or Sold3 <=0){
    	  cout << "WARNING: S>1 or S<=0: [r"<< r << ", c" << c << "], Sold_L3: " << Sold3 <<
    	    ", th3: " << theta3 << ", poros3: " << poros3 <<
    	    ", th_wp3: " << theta_wp3 << ", th_r3: " << theta_r3 << endl ;
    	    }*/
    	// To avoid crash if theta* = theta_r* (unlikely?)
    	if(Sold2<=0)
    	  Sold2 = 1e-12;
    	if(Sold3<=0)
    	  Sold3 = 1e-12;

        bclambda2 = bas.getBClambdaL2()->matrix[r][c];
        bclambda3 = bas.getBClambdaL3()->matrix[r][c];
        psiae2 = bas.getPsiAEL2()->matrix[r][c];
        psiae3 = bas.getPsiAEL3()->matrix[r][c];

        //provide initial guess  for loop
        x[0] = Sold;
        x[1] = psiae / powl(x[0], bclambda);
        x[2] = airTp;
        x[3] = Sold2;
        x[4] = psiae2 / powl(x[3], bclambda2);
        x[5] = Sold3;
        x[6] = psiae3 / powl(x[5], bclambda3);

      }

      // Used to calculate the gc factors other than f_lwp
      // this information is contained in dgcdfgspsi and is used to calculate gc in the solution scheme below
      CalculateCanopyConduct(bas, atm, ctrl, x[1], dgcdfgspsi, s, r, c);
      if(f2 > RNDOFFERR)
			    	CalculateCanopyConduct(bas, atm, ctrl, x[4], dgcdfgspsi2, s, r, c);
      if(f3 > RNDOFFERR)
			    	CalculateCanopyConduct(bas, atm, ctrl, x[6], dgcdfgspsi3, s, r, c);

      // Start the loop
      int k = 0;
      do {

				// MAke sure canopy temperature does not diverge
				//x[2] = std::max<double>(-20.0, x[2]);

    	// Evap - Latent heat conversion: should snow melting be factored in?
    	lambda = x[2] < 0 ? lat_heat_vap + lat_heat_fus : lat_heat_vap;

    	// Vapor pressure at saturation + dependence on canopy temperature
    	es = SatVaporPressure(x[2]);
    	desdTs = es * ((17.3 / (x[2] + 237.3)) - 17.3 * x[2] / (powl(x[2] + 237.3, 2)));
    	// Layer 1 : only use the "L1 pipe" (with fraction root ~ fraction conductance)
    	gc = f1 * dgcdfgspsi * Calculate_gs_lwp(x[1], lwp_high, lwp_low);
    	dgs_psidpsi = (x[1] > lwp_low) || (x[1] < lwp_high) ? 0 : - 1/ (lwp_low - lwp_high);
    	ra_t = ra + (1 / std::max<REAL8>(1e-13, gc));
    	if(x[0]<0)
    	  x[0] = 0.01;
    	// Leaf (stoma) relative humidity : weighted contributions from
    	// soil layer (leafRH~soilRH, NoSperry) if applicable
    	temp = -f1 * x[1] * rho_w * grav * Vw / (Rbar*(x[2]+273.15));
    	// Roots in 2nd layer: weighted contribution to temp factor
    	if(f2 > RNDOFFERR) //
    	  temp += -f2 * x[4] * rho_w * grav * Vw / (Rbar*(x[2]+273.15));
    	// Roots in 3rd layer: weighted contribution to temp factor
    	if(f3 > RNDOFFERR)
    	  temp += -f3 * x[6] * rho_w * grav * Vw / (Rbar*(x[2]+273.15));

    	if (temp > -708.4)
    	  leafRH = std::min<REAL8>(1,expl(temp));
    	else
    	  leafRH = 0;

    	// Sensitivity of leafRH to canopy temperature: weighted contributions from
    	// soil layer (leafRH~soilRH, NoSperry) if applicable
    	dleafRHdT = f1*leafRH*x[1]*rho_w*grav*Vw/(Rbar*(x[2]+273.15)*(x[2]+273.15));
    	// Roots in 2nd layer: weighted contribution to temp factor
    	if(f2 > RNDOFFERR) //
    	  dleafRHdT += f2*leafRH*x[4]*rho_w*grav*Vw/(Rbar*(x[2]+273.15)*(x[2]+273.15));
    	// Roots in 3rd layer: weighted contribution to temp factor
    	if(f3 > RNDOFFERR)
    	  dleafRHdT += f3*leafRH*x[6]*rho_w*grav*Vw/(Rbar*(x[2]+273.15)*(x[2]+273.15));

    	/* dgcdlwp = gc == 1e-13 ? 0 : - dgcdfgspsi * lwp_c * powl(x[1]/lwp_den, lwp_c) / \
    // 	   (x[1] * ( powl(x[1]/lwp_den, lwp_c) + 1) * ( powl(x[1]/lwp_den, lwp_c) + 1)); */

    	// -- Latent heat of evaporation of intercepted water
    	LE = LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c);
    	// -- Latent heat for transpiration
    	LET = LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c); // *f1;
    	// -- Sensible heat
    	H = SensHeatCanopy(atm, ra, x[2], r, c);

    	// Temp Et
    	E = -LET / (rho_w * lambda);
    	E = std::max<REAL8>(0.0,E);

    	// Sensitivity of LET to L1/soil water potential
    	if ((dgcdfgspsi == 0) || (dgs_psidpsi == 0))
    	  dLETdlwp = 0;
    	else
    	  dLETdlwp = - rho_a * spec_heat_air * (ea - es) * dgcdfgspsi * dgs_psidpsi/ \
	    (gc * gc * gamma * ra_t * ra_t); // *f1 ;

	// Sensitivity of LET to canopy temperature
    	dLETdT = - rho_a * spec_heat_air / (ra_t * gamma) * (desdTs*leafRH + es*dleafRHdT); // *f1 ;
    	// Conversion to E sensitivity for convenience
    	dEdlwp = - dLETdlwp / (rho_w * lambda);
    	dEdT = - dLETdT / (rho_w * lambda);

    	// In all cases :
    	//F[0] = (x[0] - Sold) * denom * std::min<REAL8>(d1, rootdepth) / dt - LET/(rho_w * lambda);
    	F[0] = (x[0] - Sold) * denom * d1 / dt + E; // LET/(rho_w * lambda);
    	F[1] = psiae / powl(x[0], bclambda) - x[1];
    	F[2] = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c) + LE + H + LET;

    	// Common jacobian
        // dF[0]/dx[0], dF[0]/dx[1] and dF[0]/dx[2]
        //J(0,0) = denom * std::min<REAL8>(d1, rootdepth) / dt;
    	J(0,0) = denom * d1 / dt;
        J(0,1) = E == 0 ?  0 : dEdlwp;
        J(0,2) = E == 0 ? 0 : dEdT;
        // dF[1]/dx[0] and dF[1]/dx[1]
        J(1,0) = -bclambda * psiae * powl(x[0], -(bclambda + 1));
        J(1,1) = -1;
        // dF[2]/dx[1] and dF[2]/dx[2]
        J(2,1) = dLETdlwp;
        J(2,2) = fA * powl(x[2] + 273.2, 3) + fB * desdTs * leavesurfRH + fC + dLETdT;

        if(f2 > RNDOFFERR){// Roots in 2 upper layers at least

    	  // Conductance etc. calculation for the second layer
    	  gc2 = f2 * dgcdfgspsi2 * Calculate_gs_lwp(x[4], lwp_high, lwp_low);
    	  dgs_psidpsi2 = (x[4] > lwp_low) || (x[4] < lwp_high) ? 0 : - 1/ (lwp_low - lwp_high);
    	  ra_t2 = ra + (1 / std::max<REAL8>(1e-13, gc2));
				if(x[3]<0)
					    x[3] = 0.01;
    	  // Latent heat for L2 water uptake
    	  LET2 = LatHeatCanopy(bas, atm, leafRH, ra_t2, x[2], r, c) ;
    	  // Temp Et
    	  E = -LET2 / (rho_w * lambda);
    	  E = std::max<REAL8>(0.0,E);

    	  // Add 2nd transpiration latent heat component to energy balance
    	  F[2] += LET2 ;
    	  // 4th and 5th equations in the system
    	  //F[3] = (x[3] - Sold) * denom2 * std::min<REAL8>(d2,rootdepth-d1) / dt - LET2/(rho_w * lambda);
    	  F[3] = (x[3] - Sold) * denom2 * d2 / dt + E ; // LET2/(rho_w * lambda);
    	  F[4] = psiae2 / powl(x[3], bclambda2) - x[4];
    	  // Sensitivity of LET2 to water potential in L2
    	  if ((dgcdfgspsi2 == 0) || (dgs_psidpsi2 == 0))
    	    dLET2dlwp2 = 0;
    	  else
    	    dLET2dlwp2 = - rho_a * spec_heat_air * (ea - es) * dgcdfgspsi2 * dgs_psidpsi2/ \
	      (gc2 * gc2 * gamma * ra_t2 * ra_t2) ;

    	  // Sensitivity of LET2 to canopy temperature
    	  dLET2dT = - rho_a * spec_heat_air / (ra_t2 * gamma) * (desdTs*leafRH + es*dleafRHdT) ;
    	  // Conversion to E sensitivity for convenience
    	  dE2dlwp2 = - dLET2dlwp2 / (rho_w * lambda);
    	  dE2dT = - dLET2dT / (rho_w * lambda);

    	  // Jacobian
    	  // Add 2nd transpiration latent heat Tc derivative
    	  J(2,2) += dLET2dT;
    	  // dF[2]/dx[4]
    	  J(2,4) = dLET2dlwp2;
    	  // -dF[3]/dx[2], -dF[3]/dx[3] and dF[3]/dx[4]
    	  J(3,2) = E == 0 ? 0 : dE2dT;
    	  //J(3,3) = denom2 * std::min<REAL8>(d2,rootdepth-d1) / dt;
    	  J(3,3) = denom2 * d2 / dt;
    	  J(3,4) = E == 0 ? 0 : dE2dlwp2;
    	  // -dF[4]/dx[3] and -dF[4]/dx[4]
    	  J(4,3) = -bclambda2 * psiae2 * powl(x[3], -(bclambda2 + 1));
    	  J(4,4) = -1;

    	  if(f3 > RNDOFFERR){// There are roots in all 3 layers:

    	    // Conductance etc. calculation for the third layer
    	    gc3 = f3 * dgcdfgspsi3 * Calculate_gs_lwp(x[6], lwp_high, lwp_low);
    	    dgs_psidpsi3 = (x[6] > lwp_low) || (x[6] < lwp_high) ? 0 : - 1/ (lwp_low - lwp_high);
    	    ra_t3 = ra + (1 / std::max<REAL8>(1e-13, gc3));
    	    if(x[5]<0)
    	      x[5] = 0.01;

    	    // Latent heat from L3 water uptake
    	    LET3 = LatHeatCanopy(bas, atm, leafRH, ra_t3, x[2], r, c);// * f3 ;
    	    // Temp Et
    	    E = -LET3 / (rho_w * lambda);
    	    E = std::max<REAL8>(0.0,E);

    	    // Add 3rd transpiration latent heat component to energy balance
    	    F[2] += LET3;
    	    //F[5] = (x[5] - Sold3) * denom3 * std::min<REAL8>(d3,rootdepth-d1-d2) / dt - LET3/(rho_w * lambda);
    	    F[5] = (x[5] - Sold3) * denom3 * d3 / dt + E; // LET3/(rho_w * lambda);
    	    F[6] = psiae3 / powl(x[5], bclambda3) - x[6];

    	    // Sensitivity of LET3 to water potential in L3
    	    if ((dgcdfgspsi3 == 0) || (dgs_psidpsi3 == 0))
    	      dLET3dlwp3 = 0;
    	    else
    	      dLET3dlwp3 = - rho_a * spec_heat_air * (ea - es) * dgcdfgspsi3 * dgs_psidpsi3/ \
		(gc3 * gc3 * gamma * ra_t3 * ra_t3) ;

    	    // Sensitivity of LET3 to canopy temperature
    	    dLET3dT = - rho_a * spec_heat_air / (ra_t3 * gamma) * (desdTs*leafRH + es*dleafRHdT) ;
    	    // Conversion to E sensitivity for convenience
    	    dE3dlwp3 = - dLET3dlwp3 / (rho_w * lambda);
    	    dE3dT = - dLET3dT / (rho_w * lambda);

    	    // Jacobian
    	    // Add 3nd transpiration latent heat Tc derivative
    	    J(2,2) += dLET3dT;
    	    // -dF[2]/dx[4]
    	    J(2,6) = dLET3dlwp3;
    	    // -dF[5]/dx[2], -dF[5]/dx[5] and dF[5]/dx[6]
    	    J(5,2) = E == 0 ? 0 : dE3dT;
    	    //J(5,5) = denom3 * std::min<REAL8>(d3,rootdepth-d1-d2) / dt;
    	    J(5,5) = denom3 * d3 / dt;
    	    J(5,6) = E == 0 ? 0 : dE3dlwp3;
    	    // -dF[6]/dx[5] and -dF[6]/dx[6]
    	    J(6,5) = -bclambda3 * psiae3 * powl(x[5], -(bclambda3 + 1));
    	    J(6,6) = -1;

    	  } // end if f3 > RNDOFFERR [rootdepth > d1+d2]
    	} // end if f2 > RNDOFFERR [rootdepth > d1]

    	// DEBUG
    	/*if(k == 0){
    	  cout << "x: " << x << endl ;
    	  cout << "J: " << J << endl ;
    	  cout << "F: " << F << endl ;
    	  cout << "dx: " << deltax << endl ;
    	  }*/

    	//cout << "x: " << x ;

    	// solve system
    	if (!solve(deltax, J, -F)) {
    	  cout << "Singular Jacobian found in Newton solver for canopy balance.\n";
				cout << "x: " << x << endl ;
				cout << "J: " << J << endl ;
				cout << "F: " << F << endl ;
				cout << "dx: " << deltax << endl ;
				cout << "fractions: " << f1 << ", " << f2 << ", " << f3 << endl ;
    	  //return 1;
    	}

    	x += deltax;

    	k++;

      } while (norm(F, "inf") > 0.00001 && k < MAX_ITER);

      if (k >= MAX_ITER and norm(deltax, 2)>RNDOFFERR)
    	std::cout
    	  << "WARNING: non-convergence in canopy energy balance for species " << s << " (p=" << p <<
    	  "), cell [row " << r << ", col " << c << "] - closure err: " << norm(deltax, 2)
    	  << endl;
      
      /* DEBUG
    	 cout << "F: " << F << endl ;
    	 cout << "dx: " << deltax << endl ;
    	 cout << "x: " << x << endl ;
    	 cout << "J: " << J << endl ;
    	 //std::cout << "f1n: "<< f1 << ", f2n: " << f2 << ", f3n:" << f3 << endl;
    	 //std::cout << "d1: "<< d1 << ", d2: " << d2 << ", d:" << d << ", rootdepth:" << rootdepth << endl;
    	 //std::cout << "wp1: "<< theta_wp << ", wp2: " << theta_wp2 << ", wp3:" << theta_wp3 << endl;
    	 //std::cout << "thr1: "<< theta_r1 << ", thr2: " << theta_r2 << ", thr3:" << theta_r3 << endl;
      */

      // Save final values
      // LET = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c)) ;// * f1 ;
      // if(rootdepth > d1)
      // 	LET2 = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH, ra_t2, x[2], r, c)) ; // * f2 ;
      // if(rootdepth > (d1+d2))
      // 	LET3 = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH, ra_t3, x[2], r, c)) ; // * f3 ;
      //
      // LE = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c));

      // Final check if canopy temperature is below 0 (to factor in fusion)
      //lambda = x[2] < 0 ? lat_heat_vap + lat_heat_fus : lat_heat_vap;

      // Canopy temp : keep it higher-equal than air temperature
      // If the calculated canopy temperature is lower than air temperature make it air temperature
      //Tc = std::max<REAL8>(x[2], atm.getTemperature()->matrix[r][c]);
      // -- Recalculate netR and H if Tc correction happened
      // (but not LET and LE, according to ech2o's code)
      if (x[2] < atm.getTemperature()->matrix[r][c]){
	     LET = LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c);
	     LET2 = LatHeatCanopy(bas, atm, leafRH, ra_t2, x[2], r, c);
	     LET3 = LatHeatCanopy(bas, atm, leafRH, ra_t3, x[2], r, c);
	     LE = LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c);
	     x[2] = atm.getTemperature()->matrix[r][c];
	     //H = SensHeatCanopy(atm, ra, Tc, r, c);
	     //netR = NetRadCanopy(atm, Tc, emissivity, albedo, BeerK, LAI, r, c);
      }

      // Evaporation rate //swap sign since outgoing evaporation is negative and
      // we accumulate it as positive. Also checks for negative evap
      evap_a = std::min<REAL8>(-evap_a, fabs(-LE / (rho_w * lambda)));

      /// Transpiration: make sure root uptake does not pass wilting point
      // (using LET -negative-, so we take LET (less negative) > LET_RWUmax)
      //// Probably not needed anymore since mass balance is enforced in the system of eqs.
      //// solved in this function
      // REAL8 Tp = transp_a * ctrl.dt;
      // REAL8 WaterAv ;
      transp_a = std::max<REAL8>(0.0, -LET / (rho_w * lambda));
      RWUmax = std::min<REAL8>(d1, rootdepth)*
	std::max<REAL8>(0.0, theta1-std::max<REAL8>(theta_r1, theta_wp));
      //RWUmax = d1*(theta1-std::max<REAL8>(theta_r1,theta_wp));
      transp_a = std::min<REAL8>(RWUmax/ctrl.dt, transp_a);
      //transp_a = std::min<REAL8>(RWUmax*std::min<REAL8>(d1,rootdepth)/ctrl.dt, transp_a);
      if(f2 > 0){
	transp2_a = std::max<REAL8>(0.0, -LET2 / (rho_w * lambda));
	RWUmax = std::min<REAL8>(d2, rootdepth-d1)*
	  std::max<REAL8>(0.0, theta2-std::max<REAL8>(theta_r2, theta_wp2));
    	//RWUmax = d2*(theta2-std::max<REAL8>(theta_r2,theta_wp2));
    	transp2_a = std::min<REAL8>(RWUmax/ctrl.dt, transp2_a);
      }
      if(f3 > 0){
	transp3_a = std::max<REAL8>(0.0, -LET3 / (rho_w * lambda));
    	RWUmax = std::min<REAL8>(d3, rootdepth-d1-d2)*
	  std::max<REAL8>(0.0,theta3-std::max<REAL8>(theta_r3,theta_wp3));
    	//RWUmax = d3*(theta3-std::max<REAL8>(theta_r3,theta_wp3));
    	transp3_a = std::min<REAL8>(RWUmax/ctrl.dt, transp3_a);
      }

      // Update canopy storage
      DelCanStor -= evap_a * ctrl.dt; // stored for cross-species update

      // // Make sure E is lower (LE less negative) than maximum canopy evaporation
      // // (from original evap_a) without sign swap since outgoing evaporation
      // // was already negative (to be corrected?)
      // LE = std::max<REAL8>(evap_a*rho_w*lambda,
      // 			   std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c)));


      // // Evaporation rate //swap sign since outgoing evaporation is negative and
      // // we accumulate it as positive. Also checks for negative evap
      // evap_a = std::min<REAL8>(-evap_a, fabs(-LE / (rho_w * lambda)));
      // // Convert to transpriation rates (no root fraction, already in LET*)
      // transp_a = std::max<REAL8>(0.0, -LET / (rho_w * lambda));
      // transp2_a = std::max<REAL8>(0.0, -LET2 / (rho_w * lambda));
      // transp3_a = std::max<REAL8>(0.0, -LET3 / (rho_w * lambda));

      // Variables used for later budgets
      LE_a = LE + LET + LET2 + LET3;
      H_a = SensHeatCanopy(atm, ra, x[2], r, c);
      netR_a = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c);

      // If the calculated canopy temperature is lower than air temperature make it air temperature
      _species[s]._Temp_c->matrix[r][c] = x[2] ;
      _species[s]._NetR_Can->matrix[r][c] = netR_a ; //Net radiation
      _species[s]._LatHeat_CanE->matrix[r][c] = LE ; // Latent heat of canopy evap
      _species[s]._LatHeat_CanT->matrix[r][c] = LET + LET2 + LET3; // Latent heat of transpiration
      _species[s]._SensHeat_Can->matrix[r][c] = H_a ; //SensHeatCanopy(atm, ra, x[2], r, c);

      _species[s]._Einterception->matrix[r][c] = evap_a;
      _species[s]._Transpiration->matrix[r][c] = transp_a + transp2_a + transp3_a ;
      _species[s]._ET->matrix[r][c] = transp_a + transp2_a + transp3_a + evap_a;
      // then Es is added in surface routines
      _species[s]._WaterStorage->matrix[r][c] -= evap_a * ctrl.dt; //species-level

      // TO BE IMPROVED (here it modifies gc 4 times...)
      // Updates layer-fraction canopy conductance with final values of soil potential
      CalculateCanopyConduct(bas, atm, ctrl, x[1], dgcdfgspsi, s, r, c);
      gc = f1 * dgcdfgspsi * Calculate_gs_lwp(x[1], lwp_high, lwp_low);
      if(f2 > RNDOFFERR){
    	CalculateCanopyConduct(bas, atm, ctrl, x[4], dgcdfgspsi2, s, r, c);
    	gc2 = f2 * dgcdfgspsi2 * Calculate_gs_lwp(x[4], lwp_high, lwp_low);
      }
      if(f3 > RNDOFFERR){
    	CalculateCanopyConduct(bas, atm, ctrl, x[6], dgcdfgspsi3, s, r, c);
      	gc3 = f3 * dgcdfgspsi3 * Calculate_gs_lwp(x[6], lwp_high, lwp_low);
      }
      _species[s]._CanopyConductance->matrix[r][c] = gc + gc2 + gc3 ;


    } // end if sw_dyn_RWU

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
