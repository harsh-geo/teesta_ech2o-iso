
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
				       REAL8 &DelCanStor, REAL8 &evap_a, REAL8 &transp_a,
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
  REAL8 maxAv = 0; // Equivalent (weighted) maximum available water 
  // Wilting point for each layer (may differ) and each species
  REAL8 theta_wp, theta_wp2, theta_wp3 ;
  REAL8 RWUmax = 0 ;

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

  UINT4 nsp = getNumSpecies();

  if (s == nsp - 1) //for bare soil, water reaching the ground is pp times its proportion of the cell
    evap_a = transp_a = LE_a = H_a = netR_a = 0;
  else if (_species[s]._LAI->matrix[r][c] < RNDOFFERR )
    evap_a = transp_a = LE_a = H_a = netR_a = 0;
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

    // === System to solve the canopy-level energy balance

    // Classical formulation : the normalized storage terms lumps all
    // layers contribution form the start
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
    if(Sold<=0 or maxAv < RNDOFFERR)
      Sold = 1e-12;


    int k = 0;
  
    /***
    * state variables:
    * x[0]: S - (degree of saturation at time t+1)
    * x[1]: psi_s - soil water potential
    * x[2]: Ts - Leaf temperature
    ***/
  
    colvec x(3);
    colvec deltax(3);
    colvec F(3);
    mat J = zeros<mat>(3, 3);

    //provide initial guess  for loop
    x[0] = Sold;
    x[1] = psiae / powl(x[0], bclambda);
    x[2] = airTp;
  
    // used to calculate the gc factors other than f_lwp
    // this information is contained in dgcdfgspsi and is used to calculate gc in the solution scheme below
    CalculateCanopyConduct(bas, atm, ctrl, x[1], dgcdfgspsi, s, r, c); 

  // Start the loop
  
  do {  
    
    // Evap - Latent heat conversion: should snow melting be factored in?
    lambda = x[2] < 0 ? lat_heat_vap + lat_heat_fus : lat_heat_vap;
    
    // Vapor pressure at saturation + dependence on canopy temperature
    es = SatVaporPressure(x[2]);
    desdTs = es * ((17.3 / (x[2] + 237.3)) - 17.3 * x[2] / (powl(x[2] + 237.3, 2)));
    // Canopy conductance and other key terms
    gc = dgcdfgspsi * Calculate_gs_lwp(x[1], lwp_high, lwp_low);
    dgs_psidpsi = (x[1] > lwp_low) || (x[1] < lwp_high) ? 0 : - 1/ (lwp_low - lwp_high);

      if (gc < 1e-13)
	gc = 1e-13;

      ra_t = ra + (1 / gc);

    if(x[0]<0)
      x[0] = 0.01;
    // Leaf (stoma) relative humidity : from soil layer (leafRH~soilRH, NoSperry)
    temp = -x[1] * rho_w * grav * Vw / (Rbar*(x[2]+273.15));
    if (temp > -708.4)
      leafRH = std::min<REAL8>(1,expl(temp));
    else
      leafRH = 0;
    // Sensitivity of leafRH to canopy temperature
    dleafRHdT = leafRH *  x[1] * rho_w * grav * Vw / (Rbar*(x[2]+273.15)*(x[2]+273.15));

    //if(leafRH == 1)
    //  dleafRHdpsi_l = 0;
    //else
    //  dleafRHdpsi_l = - rho_w * grav * Vw * leafRH  / (Rbar*(x[2]+273.15));
    /* dgcdlwp = gc == 1e-13 ? 0 : - dgcdfgspsi * lwp_c * powl(x[1]/lwp_den, lwp_c) / \
    //    (x[1] * ( powl(x[1]/lwp_den, lwp_c) + 1) * ( powl(x[1]/lwp_den, lwp_c) + 1)); */
     
    // -- Latent heat of evaporation of intercepted water, limited by maxium interception evap
    LE = LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c);
    // Latent heat for root water uptake, making sure it's negative (no condensation)
    LET = LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c);
    // -- Sensible heat
    H = SensHeatCanopy(atm, ra, x[2], r, c);

    // Temp Et
    E = -LET / (rho_w * lambda);
    E = std::max<REAL8>(0.0,E);

    // Sensitivity of LET to soil water potential
    if ((dgcdfgspsi == 0) || (dgs_psidpsi == 0))
      dLETdlwp = 0;
    else
      dLETdlwp = - rho_a * spec_heat_air * (ea - es) * dgcdfgspsi * dgs_psidpsi/ \
	(gc * gc * gamma * ra_t * ra_t);
    
    // Sensitivity of LET to canopy temperature
    dLETdT = - rho_a * spec_heat_air / (ra_t * gamma) * (desdTs*leafRH + es*dleafRHdT);
    // Conversion to E sensitivity for convenience
    dEdlwp = - dLETdlwp / (rho_w * lambda);
    dEdT = - dLETdT / (rho_w * lambda);

    // Target to be minimized
    F[0] = (x[0] - Sold) * maxAv * rootdepth / dt + E;
    F[1] = psiae / powl(x[0], bclambda) - x[1];
    F[2] = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c) + LE + H + LET;
    // Jacobian
    // -dF[0]/dx[0], -dF[0]/dx[1] and dF[0]/dx[2]
    J(0,0) = rootdepth * maxAv / dt;
    J(0,1) = E == 0 ? 0 : dEdlwp;
    J(0,2) = E == 0 ? 0 : dEdT;
    // -dF[1]/dx[0] and -dF[1]/dx[1]
    J(1,0) = -bclambda * psiae * powl(x[0], -(bclambda + 1));
    J(1,1) = -1;
    // -dF[2]/dx[1] and -dF[2]/dx[2]
    J(2,1) = dLETdlwp;
    J(2,2) = fA * powl(x[2] + 273.2, 3) + fB * desdTs * leavesurfRH + fC + dLETdT;
    /* DEBUG
    if(k == 0){
      cout << "x: " << x << endl ;
      cout << "J: " << J << endl ;
      cout << "F: " << F << endl ;
      cout << "dx: " << deltax << endl ;
    }
    */
    
    // solve system
    if (!solve(deltax, J, -F)) {
      cout << "Singular Jacobian found in Newton solver for canopy balance.\n";
      //return 1;
    }
    
    x += deltax;
    
    k++;
    
  } while (norm(F, "inf") > 0.000001 && k < MAX_ITER);
  
  if (k >= MAX_ITER and norm(deltax, 2)>RNDOFFERR)
    std::cout
      << "WARNING: non-convergence in canopy energy balance for species " 
      << s << " (p=" << p << "), cell [row " << r << ", col " << c << "] - Tc closure err: " 
      << norm(deltax, 2) << endl;
  
  /* DEBUG
     cout << "F: " << F << endl ;
  cout << "dx: " << deltax << endl ;
  cout << "x: " << x << endl ;
  cout << "J: " << J << endl ;
  */

  // Variables used for later budgets
  // If the calculated canopy temperature is lower than air temperature make it air temperature
  //Tc = std::max<REAL8>(x[2], atm.getTemperature()->matrix[r][c]);
  if (x[2] < atm.getTemperature()->matrix[r][c]){
    LET = LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c);
    LE = LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c);
    x[2] = atm.getTemperature()->matrix[r][c];
  }
  // Variables used for later fraction-weighted mean
  // (LET and LE not accounting for possible corrected Tc, according to original ech2o's code, why?)
  LE_a = LE + LET ;
  H_a = SensHeatCanopy(atm, ra, x[2], r, c);
  netR_a = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c);

  // Evaporation rate //swap sign since outgoing evaporation is negative and
  // we accumulate it as positive. Also checks for negative evap
  evap_a = std::min<REAL8>(-evap_a, fabs(-LE / (rho_w * lambda)));
  transp_a = std::max<REAL8>(0.0, -LET / (rho_w * lambda));

  // Update canopy storage
  DelCanStor -= evap_a * ctrl.dt; // stored for cross-species update

  // this chunk of code is to make sure we are not transpiring below residual moisture content
  // Probably not needed anymore since mass balance is enforced in the system of eqs.
  // solved in this function
  REAL8 Tp = transp_a * ctrl.dt;
  // Maximum uptake
  RWUmax = rootdepth *            \
    (f1*std::max<REAL8>(0.0, theta1-std::max<REAL8>(theta_r1, theta_wp))+
     f2*std::max<REAL8>(0.0, theta2-std::max<REAL8>(theta_r2, theta_wp2))+
     f3*std::max<REAL8>(0.0, theta3-std::max<REAL8>(theta_r3, theta_wp3)));
  if (RWUmax < Tp)
    transp_a = RWUmax / ctrl.dt;
  
  // Store stuff    
  _species[s]._Temp_c->matrix[r][c] = x[2] ; // Canopy temperature
  _species[s]._NetR_Can->matrix[r][c] = netR_a ; //Net radiation
  _species[s]._LatHeat_CanE->matrix[r][c] = LE ; // Latent heat of canopy evap
  _species[s]._LatHeat_CanT->matrix[r][c] = LET; // Latent heat of transpiration
  _species[s]._SensHeat_Can->matrix[r][c] = H_a ; //SensHeatCanopy(atm, ra, x[2], r, c);
    
  _species[s]._Einterception->matrix[r][c] = evap_a;
  _species[s]._Transpiration->matrix[r][c] = transp_a ;
  _species[s]._ET->matrix[r][c] = transp_a + evap_a; // then Es is added in surface routines
  _species[s]._WaterStorage->matrix[r][c] -= evap_a * ctrl.dt; //species-level
    
  // Updates canopy conductance with final values of soil potential
  CalculateCanopyConduct(bas, atm, ctrl, x[1], dgcdfgspsi, s, r, c);
    
  }

  return EXIT_SUCCESS;
}
