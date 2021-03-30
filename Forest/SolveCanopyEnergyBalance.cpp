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
				       UINT4 s, UINT4 r, UINT4 c) {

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
  // REAL8 f1, f2, f3; //root fractions

  REAL8 lambda = lat_heat_vap;
  REAL8 ra_t; //resistance to transpiration ra_t = ra + 1/gc
  REAL8 LET = 0 ; //latent heat of transpiration from each layer
  REAL8 CanStor = 0;
  REAL8 MaxCanStor = 0;

  REAL8 leafRH; //soil relative humidty use in teh calculation of soil vapor pressure for latent heat exchanges
  REAL8 leavesurfRH; //relative humidity of the leave surface. 1 when leave is saturated with intercepted water, airRH when no water
  REAL8 dleafRHdT = 0;
  //REAL8 dleafRHdpsi_l = 0;
  //REAL8 dgcdlwp = 0;
  REAL8 dEdlwp = 0;
  REAL8 dEdT = 0;
  REAL8 dLETdlwp =0;
  REAL8 dLETdT =0;

  // variables for Sperry's model
  REAL8 Sold = 0;  // Soil Saturation at beginning of t
  // REAL8 E = 0; // Temporary calculatio of transpiration
  REAL8 denom = 0; // Denominator for normalized storage
  
  REAL8 gc = 0;

  REAL8 lwp_high, lwp_low; //high and low lwp for stomatal model
  REAL8 dgcdfgspsi = 0;
  REAL8 dgs_psidpsi = 0;

  REAL8 d = bas.getSoilDepth()->matrix[r][c];
  REAL8 d1 = bas.getSoilDepth1()->matrix[r][c];
  REAL8 d2 = bas.getSoilDepth2()->matrix[r][c];
  REAL8 d3 = d - d1 - d2;

  REAL8 theta1 = bas.getSoilMoist1()->matrix[r][c];
  REAL8 theta2 = bas.getSoilMoist2()->matrix[r][c];
  REAL8 theta3 = bas.getSoilMoist3()->matrix[r][c];
  //REAL8 theta = 0;
  REAL8 poros1 = bas.getPorosityL1()->matrix[r][c];
  REAL8 poros2 = bas.getPorosityL2()->matrix[r][c];
  REAL8 poros3 = bas.getPorosityL3()->matrix[r][c];

  // If depth-dependent pedotransfer functions are used
  // (and if f2 and f3 >0)
  REAL8 LET2 = 0;
  REAL8 LET3 = 0;
  REAL8 ra_t2 = 0;
  REAL8 ra_t3 = 0;
  REAL8 leafRH2 = 0;
  REAL8 leafRH3 = 0;
  REAL8 dleafRH2dT = 0;
  REAL8 dleafRH3dT = 0;
  REAL8 dE2dlwp2 = 0;
  REAL8 dE3dlwp3 = 0;
  REAL8 dE2dT = 0;
  REAL8 dE3dT = 0;
  REAL8 dLET2dlwp2 =0;
  REAL8 dLET3dlwp3 =0;
  REAL8 dLET2dT =0;
  REAL8 dLET3dT =0;
  REAL8 SoldL2 = 0;
  REAL8 SoldL3 = 0;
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
  // "effective" root fraction
  // e.g. if rootdepth falls in L2 but f3>0, f3n = 0 and f1n and f2n are readjusted
  REAL8 f1n = 1;
  REAL8 f2n = 0;
  REAL8 f3n = 0;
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
    gamma = PsychrometricConst(101325, z);
    airRH = atm.getRelativeHumidty()->matrix[r][c];

    ea = SatVaporPressure(airTp) * airRH;

    LAI = _species[s]._LAI->matrix[r][c];
    albedo = _species[s].albedo;
    emissivity = _species[s].emissivity;
    BeerK = _species[s].KBeers;

    lwp_low = _species[s].gs_lwp_low;
    lwp_high = _species[s].gs_lwp_high;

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
    
    // ?? (does not seems to be active here)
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
    if(rootdepth > (d1+d2)) {
      // L1, L2 and L3 with root water uptake
      if(rootdepth > d){
        f1n = f1 ;
        f2n = f2 ;
        f3n = f3 ;  
      } else {
        REAL8 kr = getKRoot(s);
        f1n = f1 * (1-expl(-kr*d))/(1-expl(-kr*rootdepth));
        f2n = f2 * (1-expl(-kr*d))/(1-expl(-kr*rootdepth));
        f3n = (expl(-kr*(d1+d2))-expl(-kr*rootdepth)) / (1-expl(-kr*rootdepth)) ;  
      }
      
      if(ctrl.sw_Zpf) // pedotransfer profile actived
        dimvec += 4;
    } else if(rootdepth > d1){ 
      // if L1 and L2 with root water uptake
      REAL8 kr = getKRoot(s);
      f1n = f1 * (1-expl(-kr*d))/(1-expl(-kr*rootdepth)) ; // / (f1 + f2);
      f2n = (expl(-kr*d1)-expl(-kr*rootdepth)) / (1-expl(-kr*rootdepth)) ; // f2 / (f1 + f2);
      if(ctrl.sw_Zpf) // pedotransfer profile actived
        dimvec += 2 ; 
    }
    
    colvec x(dimvec);
    colvec deltax(dimvec);
    colvec F(dimvec);
    mat J = zeros<mat>(dimvec,dimvec);

    /* DEBUG
    cout << "-- cell (" << r << ", " << c << "), rootdepth: " << rootdepth << \
    ", d1: " << d1 << ", d2: " << d2 << ", d: " << d << \
    ", f1 (f1n): " << f1 << " (" << f1n <<"), f2 (f2n): " << f2 << \
    " (" << f2n << "), f3 (f3n): " << f3 << " (" << f3n << ")" <<  endl ;
    cout << "dx: " << deltax << endl ;
    */

    if (ctrl.sw_Zpf){
      // Layer-dependent pedotransfer function parameters 
      /* state variables in all cases:
      * x[0]: Sold (L1) - (degree of saturation in L1 at time t+1)
      * x[1]: psi (L1) - soil water potential in L1 at time t+1
      * x[2]: Ts - Leaf temperature 
      */
      denom = poros1-theta_r1 ;
      Sold = (theta1-theta_r1) / denom ;

      if (rootdepth <= d1) {
        /***
        == If there are roots only in layer 1:
        all necessary elelemtns defined already
        ***/
        //provide initial guess  for loop
        x[0] = Sold;
        x[1] = psiae / powl(x[0], bclambda);
        x[2] = airTp;

      } else if(rootdepth <= (d1+d2)){
        /***
        == If there are roots only in 2 upper layers:
        additional state variables (5 in total)
        * x[3]: SoldL2 - (degree of saturation in L2 at time t+1)
        * x[4]: psiL2 - soil water potential in L2 at time t+1
        */
        //SoldL2 = (theta2 - theta_r2) / (poros2 - theta_r2);  
        denom2 = poros2-theta_r2 ;
        SoldL2 = (theta2-theta_r2) / denom2 ;      

        bclambda2 = bas.getBClambdaL2()->matrix[r][c];
        psiae2 = bas.getPsiAEL2()->matrix[r][c];
        //provide initial guess  for loop
        x[0] = Sold;
        x[1] = psiae / powl(x[0], bclambda);
        x[2] = airTp;
        x[3] = SoldL2;
        x[4] = psiae2 / powl(x[3], bclambda2);

      } else {
        /***
        == If there are roots in all 3 layers:
        * additional state variables (7 in total)
        * x[3]: SoldL2 - (degree of saturation in L2 at time t+1)
        * x[4]: psiL2 - soil water potential in L2 at time t+1
        * x[5]: SoldL2 - (degree of saturation in L2 at time t+1)
        * x[6]: psiL2 - soil water potential in L2 at time t+1
        */
        //SoldL2 = (theta2 - theta_r2) / (poros2 - theta_r2);
        //SoldL3 = (theta3 - theta_r3) / (poros3 - theta_r3);
        denom2 = poros2-theta_r2 ;
        SoldL2 = (theta2-theta_r2) / denom2 ; 
        denom3 = poros3-theta_r3 ;
        SoldL3 = (theta3-theta_r3) / denom3 ;    
        
        bclambda2 = bas.getBClambdaL2()->matrix[r][c];
        bclambda3 = bas.getBClambdaL3()->matrix[r][c];
        psiae2 = bas.getPsiAEL2()->matrix[r][c];
        psiae3 = bas.getPsiAEL3()->matrix[r][c];

        //provide initial guess  for loop
        x[0] = Sold;
        x[1] = psiae / powl(x[0], bclambda);
        x[2] = airTp;
        x[3] = SoldL2;
        x[4] = psiae2 / powl(x[3], bclambda2);
        x[5] = SoldL3;
        x[6] = psiae3 / powl(x[5], bclambda3);

      }
    } else {
      // No vertical variability for pedotransfer parameter (psi_ae, BClambda)
      // Hereafter called "aggregated profile case"
      // Yet, a weighted average is used, in case porosity changes with depth 
      // (e.g. with exponential profile)
      denom = f1n*(poros1-theta_r1)+f2n*(poros2-theta_r2)+f3n*(poros3-theta_r3);
      Sold = (f1n*(theta1-theta_r1)+f2n*(theta2-theta_r2)+f3n*(theta3-theta_r3)) / denom ;

      //provide initial guess  for loop
      x[0] = Sold;
      x[1] = psiae / powl(x[0], bclambda);
      x[2] = airTp;
      /* DEBUG
      if(Sold>1+RNDOFFERR){
        cout << "WARNING: S>1: " << r << " " << c << " " <<", Sold: " << Sold << // ", theta : " << theta << 
        ", theta_r1 : " << theta_r1 <<
        ", theta_r2 : " << theta_r2 <<
        ", theta_r3 : " << theta_r3 << endl;//", poros : " << poros << endl;
        cout << ", theta3: " << bas.getSoilMoist3()->matrix[r][c] << 
        ", poros3: " << bas.getPorosityL3()->matrix[r][c] << 
        ", theta2: " << bas.getSoilMoist2()->matrix[r][c] << 
        ", poros2: " << bas.getPorosityL2()->matrix[r][c] << 
        ", theta1: " << bas.getSoilMoist1()->matrix[r][c] << 
        ", poros1: " << bas.getPorosityL1()->matrix[r][c] << endl;
      }*/
    }

    // used to calculate the gc factors other than f_lwp
    // this information is contained in dgcdfgspsi and is used to calculate gc in the solution scheme below
    CalculateCanopyConduct(bas, atm, ctrl, x[1], dgcdfgspsi, s, r, c);
    if (ctrl.sw_Zpf){
      if(rootdepth > d1)
        CalculateCanopyConduct(bas, atm, ctrl, x[4], dgcdfgspsi2, s, r, c);
      if(rootdepth > (d1+d2))
        CalculateCanopyConduct(bas, atm, ctrl, x[6], dgcdfgspsi3, s, r, c);  
    }
    
    // Start the loop
    int k = 0;
    do {

      // -- Sensible heat
      H = SensHeatCanopy(atm, ra, x[2], r, c);

      // -- Latent heat of evaporation of intercepted water
      LE = LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c);

      // -- Latent heat for transpiration
      // Check if canopy temperature is below 0
      lambda = x[2] < 0 ? lat_heat_vap + lat_heat_fus : lat_heat_vap;
      // Vapor pressure at saturation + dependence on canopy temperature
      es = SatVaporPressure(x[2]);
      desdTs = es * ((17.3 / (x[2] + 237.3)) - 17.3 * x[2] / (powl(x[2] + 237.3, 2)));
      /*
      if(leafRH == 1)
        dleafRHdpsi_l = 0;
      else
        dleafRHdpsi_l = - rho_w * grav * Vw * leafRH  / (Rbar*(x[2]+273.15));
      */

      // Layer 1 or aggregated profile cases
      if(ctrl.sw_Zpf) // only use the "L1 pipe" (with fraction root ~ fraction conductance)
        gc = f1n * dgcdfgspsi * Calculate_gs_lwp(x[1], lwp_high, lwp_low);
      else // use the whole profile
        gc = dgcdfgspsi * Calculate_gs_lwp(x[1], lwp_high, lwp_low);

      dgs_psidpsi = (x[1] > lwp_low) || (x[1] < lwp_high) ? 0 : - 1/ (lwp_low - lwp_high);
      ra_t = ra + (1 / std::max<REAL8>(1e-13, gc));
      if(x[0]<0)
        x[0] = 0.01;
      temp = -x[1] * rho_w * grav * Vw / (Rbar*(x[2]+273.15));
      if (temp > -708.4)
        leafRH = std::min<REAL8>(1,expl(temp));
      else
        leafRH = 0;

      // Note : LET is weighted by f1n (=1 in profile-aggregated mode or if rootdepth<d1)
      LET = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c)); // *f1n;
      // E = std::max<REAL8>(0.0, -LET / (rho_w * lambda));

      // Sensitivity of leafRH to canopy temperature
      dleafRHdT = leafRH *  x[1] * rho_w * grav * Vw / (Rbar*(x[2]+273.15)*(x[2]+273.15));
      /* dgcdlwp = gc == 1e-13 ? 0 : - dgcdfgspsi * lwp_c * powl(x[1]/lwp_den, lwp_c) / \
        (x[1] * ( powl(x[1]/lwp_den, lwp_c) + 1) * ( powl(x[1]/lwp_den, lwp_c) + 1)); */
      
      // Sensitivity of LET to L1/soil water potential
      if ((dgcdfgspsi == 0) || (dgs_psidpsi == 0))
        dLETdlwp = 0;
      else
        dLETdlwp = - rho_a * spec_heat_air * (ea - es) * dgcdfgspsi * dgs_psidpsi/ \
            (gc * gc * gamma * ra_t * ra_t); // *f1n ;
      
      // Sensitivity of LET to canopy temperature
      dLETdT = - rho_a * spec_heat_air / (ra_t * gamma) * (desdTs*leafRH + es*dleafRHdT); // *f1n ;

      dEdlwp = - dLETdlwp / (rho_w * lambda);
      dEdT = - dLETdT / (rho_w * lambda);
      
      if(ctrl.sw_Zpf){
        // Layer-dependent pedotransfer function parameters 
        // In all cases :

        F[0] = (x[0] - Sold) * denom * std::min<REAL8>(d1, rootdepth) / dt - LET/(rho_w * lambda);
        F[1] = psiae / powl(x[0], bclambda) - x[1];
        F[2] = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c) + LE + H + LET;

        // Common jacobian
        // dF[0]/dx[0], dF[0]/dx[1] and dF[0]/dx[2]
        J(0,0) = denom * std::min<REAL8>(d1, rootdepth) / dt;
        J(0,1) = LET == 0 ?  0 : dEdlwp;
        J(0,2) = LET == 0 ? 0 : dEdT;
        // dF[1]/dx[0] and dF[1]/dx[1]
        J(1,0) = -bclambda * psiae * powl(x[0], -(bclambda + 1)); 
        J(1,1) = -1;
        // dF[2]/dx[1] and dF[2]/dx[2]
        J(2,1) = dLETdlwp;
        J(2,2) = fA * powl(x[2] + 273.2, 3) + fB * desdTs * leavesurfRH + fC + dLETdT;

        // if (rootdepth <= d1){ // Case where roots only in layer 1 (use LET and dLETd* only)
        //   F[2] = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c) + LE + H + LET;
        //   // Jacobian: -dF[2]/dx[2]
        //   J(2,2) = fA * powl(x[2] + 273.2, 3) + fB * desdTs * leavesurfRH + fC + dLETdT;
        
        // } else { 

        if(rootdepth > d1){// Roots in 2 upper layers at least 
        
          // Conductance etc. calculation for the second layer
          gc2 = f2n * dgcdfgspsi2 * Calculate_gs_lwp(x[4], lwp_high, lwp_low);
          dgs_psidpsi2 = (x[4] > lwp_low) || (x[4] < lwp_high) ? 0 : - 1/ (lwp_low - lwp_high);
          ra_t2 = ra + (1 / std::max<REAL8>(1e-13, gc2));
          if(x[3]<0)
            x[3] = 0.01;
          temp = -x[4] * rho_w * grav * Vw / (Rbar*(x[2]+273.15));
          if (temp >-708.4)
            leafRH2 = std::min<REAL8>(1,expl(temp));
          else
            leafRH2 = 0;

          // Note : LET2 is weighted by f2n
          // LET2 = std::min<REAL8>(0.0, f2n * LatHeatCanopy(bas, atm, leafRH2, ra_t2, x[2], r, c)) ;
          LET2 = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH2, ra_t2, x[2], r, c)) ;
          
          // Add 2nd transpiration latent heat component to energy balance
          F[2] += LET2 ;
          // 4th and 5th equations in the system
          F[3] = (x[3] - SoldL2) * denom2 * std::min<REAL8>(d2,rootdepth-d1) / dt - LET2/(rho_w * lambda);
          F[4] = psiae2 / powl(x[3], bclambda2) - x[4];
          
          dleafRH2dT = leafRH2 *  x[4] * rho_w * grav * Vw / (Rbar*(x[2]+273.15)*(x[2]+273.15));

          // Sensitivity of LET2 to water potential in L2 (f2n-weighted)
          if ((dgcdfgspsi2 == 0) || (dgs_psidpsi2 == 0))
            dLET2dlwp2 = 0;
          else
            dLET2dlwp2 = - rho_a * spec_heat_air * (ea - es) * dgcdfgspsi2 * dgs_psidpsi2/ \
              (gc2 * gc2 * gamma * ra_t2 * ra_t2) ; // * f2n ;
        
          // Sensitivity of LET2 to canopy temperature (f2n-weighted)
          dLET2dT = - rho_a * spec_heat_air / (ra_t2 * gamma) * (desdTs*leafRH2 + es*dleafRH2dT) ; // * f2n ;

          dE2dlwp2 = - dLET2dlwp2 / (rho_w * lambda);
          dE2dT = - dLET2dT / (rho_w * lambda);
          
          // Jacobian
          // Add 2nd transpiration latent heat Tc derivative
          J(2,2) += dLET2dT;
          // dF[2]/dx[4]
          J(2,4) = dLET2dlwp2;
          // -dF[3]/dx[2], -dF[3]/dx[3] and dF[3]/dx[4]
          J(3,2) = LET2 == 0 ? 0 : dE2dT;
          //J(3,3) = f2 * (poros2 - theta_r2) * std::min<REAL8>(d2,std::max<REAL8>(0, rootdepth-d1)) / dt;
          J(3,3) = denom2 * std::min<REAL8>(d2,rootdepth-d1) / dt;
          J(3,4) = LET2 == 0 ? 0 : dE2dlwp2;
          // -dF[4]/dx[3] and -dF[4]/dx[4]
          J(4,3) = -bclambda2 * psiae2 * powl(x[3], -(bclambda2 + 1)); 
          J(4,4) = -1;

          // if(rootdepth <= (d1+d2)) {// Case where roots only in L1 and L2 (use LET and LET2 only)
          //   F[2] = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c) + LE + H + LET + LET2; 
          //   // Jacobian
          //   J(2,2) = fA * powl(x[2] + 273.2, 3) + fB * desdTs * leavesurfRH + fC + dLETdT + dLET2dT;
          
          // } else { 
          if(rootdepth > d1 + d2){// There are roots in all 3 layers:

            // Conductance etc. calculation for the second layer
            gc3 = f3n * dgcdfgspsi3 * Calculate_gs_lwp(x[6], lwp_high, lwp_low);
            dgs_psidpsi3 = (x[6] > lwp_low) || (x[6] < lwp_high) ? 0 : - 1/ (lwp_low - lwp_high);
            ra_t3 = ra + (1 / std::max<REAL8>(1e-13, gc3));
            if(x[5]<0)
              x[5] = 0.01;
            temp = -x[6] * rho_w * grav * Vw / (Rbar*(x[2]+273.15));
            if (temp >-708.4)
              leafRH3 = std::min<REAL8>(1,expl(temp));
            else
              leafRH3 = 0;

            // Latent from L3 water uptake
            LET3 = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH3, ra_t3, x[2], r, c)) ;// * f3n ;
            // Add 3rd transpiration latent heat component to energy balance
            F[2] += LET3; 
            //F[2] = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c) + LE + H + LET + LET2 + LET3; 
            //F[5] = f3 * (x[5] - SoldL3) * (poros3-thera_r3) * std::min<REAL8>(d3,std::max<REAL8>(0,rootdepth-(d1+d2)))
            F[5] = (x[5] - SoldL3) * denom3 * std::min<REAL8>(d3,rootdepth-d1-d2) / dt - LET3/(rho_w * lambda);
            F[6] = psiae3 / powl(x[5], bclambda3) - x[6];
            
            // Sensitivity of LET3 to water potential in L3 (f3n-weighted)
            dleafRH3dT = leafRH3 *  x[6] * rho_w * grav * Vw / (Rbar*(x[2]+273.15)*(x[2]+273.15));
            if ((dgcdfgspsi3 == 0) || (dgs_psidpsi3 == 0))
              dLET3dlwp3 = 0;
            else
              dLET3dlwp3 = - rho_a * spec_heat_air * (ea - es) * dgcdfgspsi3 * dgs_psidpsi3/ \
                (gc3 * gc3 * gamma * ra_t3 * ra_t3) ; // * f3n ;
          
            // Sensitivity of LET3 to canopy temperature (f3n-weighted)
            dLET3dT = - rho_a * spec_heat_air / (ra_t3 * gamma) * (desdTs*leafRH3 + es*dleafRH3dT) ;// * f3n;
            
            dE3dlwp3 = - dLET3dlwp3 / (rho_w * lambda);
            dE3dT = - dLET3dT / (rho_w * lambda);
            
            // Jacobian
            // Add 3nd transpiration latent heat Tc derivative
            J(2,2) += dLET3dT;
            // -dF[2]/dx[4]
            J(2,6) = dLET3dlwp3;
            // -dF[5]/dx[2], -dF[5]/dx[5] and dF[5]/dx[6]
            J(5,2) = LET3 == 0 ? 0 : dE3dT;
            //J(5,5) = f3 * (poros3 - theta_r3) * std::min<REAL8>(d3,std::max<REAL8>(0, rootdepth-(d1+d2))) / dt;
            J(5,5) = denom3 * std::min<REAL8>(d3,rootdepth-d1-d2) / dt;
            J(5,6) = LET3 == 0 ? 0 : dE3dlwp3;
            // -dF[6]/dx[5] and -dF[6]/dx[6]
            J(6,5) = -bclambda3 * psiae3 * powl(x[5], -(bclambda3 + 1)); 
            J(6,6) = -1;
          }
        }
      } else{
        // Aggregated-profile case
        // Target to be minimized
        F[0] = (x[0] - Sold) * denom * std::min<REAL8>(d,rootdepth) / dt - LET/(rho_w * lambda);
        F[1] = psiae / powl(x[0], bclambda) - x[1];
        F[2] = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c) + LE + H + LET; 
        // Jacobian
        // -dF[0]/dx[0], -dF[0]/dx[1] and dF[0]/dx[2]
        J(0,0) = denom * std::min<REAL8>(d,rootdepth) / dt;
        J(0,1) = LET == 0 ? 0 : dEdlwp;
        J(0,2) = LET == 0 ? 0 : dEdT;
        // -dF[1]/dx[0] and -dF[1]/dx[1]
        J(1,0) = -bclambda * psiae * powl(x[0], -(bclambda + 1)); 
        J(1,1) = -1;
        // -dF[2]/dx[1] and -dF[2]/dx[2]                                        
        J(2,1) = dLETdlwp;
        J(2,2) = fA * powl(x[2] + 273.2, 3) + fB * desdTs * leavesurfRH + fC + dLETdT;
      }
      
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

    //} while (norm(F, "inf") > 0.000001 && k < MAX_ITER);
    } while (norm(F, "inf") > 0.00001 && k < MAX_ITER);

    if (k >= MAX_ITER)
      std::cout
	     << "WARNING: non-convergence in canopy energy balance at cell row: "
	     << r << " col: " << c << " closure err: " << norm(deltax, 2)
	     << endl;

    /* DEBUG
    cout << "F: " << F << endl ;
    cout << "dx: " << deltax << endl ;
    cout << "x: " << x << endl ;
    cout << "J: " << J << endl ; 
    */

    //if the calculated canopy temperature is lower than air temperature make it air temperature
    if (x[2] < atm.getTemperature()->matrix[r][c]) { 
      if(ctrl.sw_Zpf){
        LET = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c)) ;// * f1n ;
        if(rootdepth > d1)
          LET2 = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH2, ra_t2, x[2], r, c)) ; // * f2n ;
        if(rootdepth > (d1+d2))
          LET3 = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH3, ra_t3, x[2], r, c)) ; // * f3n ;
      } else {
        LET = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leafRH, ra_t, x[2], r, c)) ;
      }
      LE = std::min<REAL8>(0.0, LatHeatCanopy(bas, atm, leavesurfRH, ra, x[2], r, c));
      x[2] = atm.getTemperature()->matrix[r][c];
      _species[s]._Temp_c->matrix[r][c] = x[2];
    }

    //swap sign since outgoing evaporation is negative and we accumulate it as positive. Also checks for negative evap
    evap_a = std::min<REAL8>(-evap_a, fabs(-LE / (rho_w * lambda))); 
    //swap sign since outgoing transpiration is negative and we accumulate it as positive. Also checks for negative evap
    transp_a = std::max<REAL8>(0.0, -LET / (rho_w * lambda));
    transp2_a = std::max<REAL8>(0.0, -LET2 / (rho_w * lambda));
    transp3_a = std::max<REAL8>(0.0, -LET3 / (rho_w * lambda));

    DelCanStor -= evap_a * ctrl.dt;

    // Variables used for later fraction-weighted mean
    LE_a = LE + LET + LET2 + LET3;
    H_a = SensHeatCanopy(atm, ra, x[2], r, c);
    netR_a = NetRadCanopy(atm, x[2], emissivity, albedo, BeerK, LAI, r, c);
    
    _species[s]._NetR_Can->matrix[r][c] = netR_a ; //Net radiation
    _species[s]._LatHeat_CanE->matrix[r][c] = LE ; // Latent heat of canopy evap
    _species[s]._LatHeat_CanT->matrix[r][c] = LET+LET2+LET3; // Latent heat of transpiration
    _species[s]._SensHeat_Can->matrix[r][c] = H_a ; //SensHeatCanopy(atm, ra, x[2], r, c);

    //Updates canopy conductance with final values of soil potential
    CalculateCanopyConduct(bas, atm, ctrl, x[1], dgcdfgspsi, s, r, c); 
    
    ///////////this chunk of code is to make sure we are not transpiring below residual moisture content
    /////////// Probably not needed anymore since mass balance is enforced in the system of eqs.
    /////////// solved in this function
    ///TODO: change to wilting point (not residual water content)
    // REAL8 Tp = transp_a * ctrl.dt;
    REAL8 WaterAv ;
    if(ctrl.sw_Zpf){
      WaterAv = std::max<REAL8>(0.0,theta1 - getWiltingPointVWC1(s)->matrix[r][c]);
      transp_a = std::min<REAL8>(f1n*WaterAv*std::min<REAL8>(d1,rootdepth)/ctrl.dt, transp_a);
      if(rootdepth>d1){
        WaterAv = std::max<REAL8>(0.0,theta2 - getWiltingPointVWC2(s)->matrix[r][c]);
        transp2_a = std::min<REAL8>(f2n*WaterAv*std::min<REAL8>(d2,rootdepth-d1)/ctrl.dt, transp2_a);
      }
      if(rootdepth>(d1+d2)){
        WaterAv = std::max<REAL8>(0.0,theta3 - getWiltingPointVWC3(s)->matrix[r][c]);
        transp3_a = std::min<REAL8>(f3n*WaterAv*std::min<REAL8>(d3,rootdepth-d1-d2)/ctrl.dt, transp3_a);
      }
    } else {
      WaterAv = f1n*std::max<REAL8>(0.0,theta1 - getWiltingPointVWC1(s)->matrix[r][c]) + 
              f2n*std::max<REAL8>(0.0,theta2-getWiltingPointVWC2(s)->matrix[r][c]) + 
              f3n*std::max<REAL8>(0.0,theta3-getWiltingPointVWC3(s)->matrix[r][c]);
      // if (WaterAv * rootdepth < Tp) {
      // Tp = WaterAv * rootdepth;
      //transp_a = Tp / ctrl.dt;
      transp_a = std::min<REAL8>(WaterAv*std::min<REAL8>(d,rootdepth)/ctrl.dt, transp_a);
    }

    //////////////////////////////////////////

    _species[s]._Einterception->matrix[r][c] = evap_a;
    _species[s]._Transpiration->matrix[r][c] = transp_a + transp2_a + transp3_a ;
    _species[s]._ET->matrix[r][c] = transp_a + transp2_a + transp3_a + evap_a; 
    // then Es is added in surface routines

    _species[s]._WaterStorage->matrix[r][c] -= evap_a * ctrl.dt;

  }

  return EXIT_SUCCESS;
}

