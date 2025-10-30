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
 * LateralRouting.cpp (previously GWrouting.cpp)
 *
 *  Created on: Dec 2, 2010
 *     Authors: Marco Maneta, Sylvain Kuppel
 */

#include"Basin.h"

int Basin::LateralRouting(Atmosphere &atm, Control &ctrl, Tracking &trck) {

  int r, c, d;
  int rr, cc;
  bool lat_ok;
  REAL8 dtdx;
  REAL8 alpha1, alpha2, alpha3;
  REAL8 qj1i;
  REAL8 hji1;
  REAL8 hj1i1_L1, hj1i1_L2, hj1i1_L3; // Resulting GW height in L1-2-3
  REAL8 recharge;
  REAL8 dt = ctrl.dt;
  REAL8 poros1, poros2, poros3; //porosity
  REAL8 soildepth, d1, d2, d3; //guess
  REAL8 fc1, fc2, fc3; //field capacity
  REAL8 deficit; //soil water deficit to reach field capacity in m

  //surface routing parameters
  REAL8 ponding = 0;
  REAL8 Schannel = 0;
  REAL8 theta1 = 0;
  REAL8 theta2 = 0;
  REAL8 theta3 = 0;
  REAL8 f = 0;
  REAL8 F = 0;
  //REAL8 ca = 0; //catchment area
  REAL8 gw1 = 0; //gravitational water (in L1)
  REAL8 gw2 = 0; //gravitational water (in L2)
  REAL8 gw3 = 0; //gravitational water (in L3)
  REAL8 returnflow = 0; //flow from gw in excess of the available soil storage
  //REAL8 maxR = 0; //maximum gravitational water possible
  REAL8 qc1, qc2, qc3 ; // water transfered from the subsurface system to the channel
  REAL8 qall = 0; //lateral inflows to channel
  REAL8 Qij1 = 0; //new discharge from the upstream boundary
  REAL8 Qk1 = 0; //new discharge out of the cell
  REAL8 Si1j1 = 0; //storage in channel at the end of time step

  //	grid *upstreamBC = new grid(*_GrndWater); //holds the upstream boundary conditions

  dtdx = dt / _dx;

  // Reinitialize to zero the fluxes modified earlier / in the previous time step
  _FluxExfilt->reset();
  _FluxL2toL1->reset();
  _FluxL3toL2->reset();
  // Initialize others
  _FluxLattoSrf->reset();
  _FluxLattoChn->reset();
  _FluxLattoGW1->reset();
  _FluxLattoGW2->reset();
  _FluxLattoGW3->reset();

  if(ctrl.sw_trck){
    _FluxSrftoL1->reset();
    _FluxL1toL2->reset();
    _FluxL2toL3->reset();
    for (unsigned int k = 0; k < trck.getNumTracers(); k++)
      trck.resetFLatTracers(k);
  }

  // --------------------------------------------------------------------------------------
  for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {
    r = _vSortedGrid.cells[j].row;
    c = _vSortedGrid.cells[j].col;
    d = _vSortedGrid.cells[j].dir;

    //surface routing stuff
    returnflow = 0;
    Qij1 = _Disch_upstreamBC->matrix[r][c];
    qc1 = 0;
    qc2 = 0;
    qc3 = 0;
    qall = 0;
    ponding = _ponding->matrix[r][c];
    theta1 = _soilmoist1->matrix[r][c];
    theta2 = _soilmoist2->matrix[r][c];
    theta3 = _soilmoist3->matrix[r][c];
    //ca = _catcharea->matrix[r][c];
    //gw = _GravityWater->matrix[r][c];

    // Local hydrodynamic properties
    fc1 = _fieldcapL1->matrix[r][c];
    fc2 = _fieldcapL2->matrix[r][c];
    fc3 = _fieldcapL3->matrix[r][c];
    soildepth = _soildepth->matrix[r][c];
    d1 = _depth_layer1->matrix[r][c];
    d2 = _depth_layer2->matrix[r][c];
    d3 = soildepth - d1 - d2;
    poros1 = _porosityL1->matrix[r][c];
    poros2 = _porosityL2->matrix[r][c];
    poros3 = _porosityL3->matrix[r][c];
    // alpha1 = _KsatL1->matrix[r][c] * sin(atan(_slope->matrix[r][c]));
    // alpha2 = _KsatL2->matrix[r][c] * sin(atan(_slope->matrix[r][c]));
    // alpha3 = _KsatL3->matrix[r][c] * sin(atan(_slope->matrix[r][c]));
    alpha1 = _KsatL1->matrix[r][c] * sin(atan(_slope->matrix[r][c]));
    alpha2 = _KsatL2->matrix[r][c] * sin(atan(_slope->matrix[r][c]));
    alpha3 = _KsatL3->matrix[r][c] * sin(atan(_slope->matrix[r][c]));

    //gravity water in L1-3 at time t
    gw1 = std::max<double>(0, (theta1-fc1)*d1);
    gw2 = std::max<double>(0, (theta2-fc2)*d2);
    gw3 = std::max<double>(0, (theta3-fc3)*d3);

    //if reinfiltration switch is on
    //if (ctrl.sw_reinfilt && !(ctrl.sw_channel && _channelwidth->matrix[r][c] > 0) &&
    if (ctrl.sw_reinfilt &&
        !(d==5 && ctrl.sw_lat_exit==0))
      Infilt_GreenAmpt(ctrl, f, F, theta1, theta2, theta3, ponding,
        gw1, gw2, gw3, dt, r, c, 1);

    // Tracking
    if(ctrl.sw_trck){

      // Mixing across the profile, accounting for snowmelt and lateral input
      trck.MixingV_down(*this, ctrl, d1, d2, d3, 0.0, r, c, 1);

      // Back up soil moisture before vertical redistrib
      _soilmoist1->matrix[r][c] = theta1; //soil moisture at t=t+1
      _soilmoist2->matrix[r][c] = theta2;
      _soilmoist3->matrix[r][c] = theta3;
      // Back up ponding before GW seepage (for rivers)
      _ponding->matrix[r][c] = ponding;

    }

    // === Lateral groundwater flow in L3 -------------------------

    // Here, theta3 is only the content of the non-saturated part of L3
    if (theta3 > fc3) {
      gw3 = (theta3 - fc3) * d3;
      theta3 = fc3;
    } else
      gw3 = 0;
    // Seepage to stream (if channel cell and channels are activated)
    if (ctrl.sw_channel && _channelwidth->matrix[r][c] > 0) {
      qc3 = _KsatL3->matrix[r][c] * gw3	* (1 - expl(-_chGW3param->matrix[r][c] * gw3));
      gw3 -= qc3 * dtdx;
    }
    // Deficit (for capillary flow)
    deficit = 0;
    if (fabs(fc3 - theta3) > RNDOFFERR) {
      deficit = (fc3 - theta3) * d3;
    }
    // Discharge (j is timestep) so j1i is total upstream discharge per unit width at t+1
    qj1i = _GW3upstreamBC->matrix[r][c];
    // head at the cell itself (end of it so j+1) at t
    hji1 = gw3 ; //_GrndWaterOld->matrix[r][c];
    //recharge to the groundwater system at the end of the time step in meters
    recharge = 0 ; // = 0 because percolation has already been factored in

    // Solution of the kinematic wave (hj1i1 = head "ready to go" downstream)
    hj1i1_L3 = (dtdx * qj1i + hji1 + recharge - returnflow - deficit)
      / (1 + alpha3 * dtdx); //R is in meters so no need to multiply by dt here

    // If there's deficit and negative head -> capillary flow to L3, no GW outflow
    // Same thing if it's a pit but there's no lateral outflow at the outlet
    if ((deficit > 0 && hj1i1_L3 < 0) || (d==5 && ctrl.sw_lat_exit==0)) {
      theta3 += (dtdx * qj1i + hji1 + recharge - returnflow) / d3;
      hj1i1_L3 = 0;
      // If there's deficit and positive head -> capillary flow to L3
    } else if (deficit > 0 && hj1i1_L3 >= 0)
      theta3 += (dtdx * qj1i + hji1 + recharge - returnflow
         - hj1i1_L3 * (1 + alpha3 * dtdx)) / d3;
    //if the new amount of water in the cell is larger than the soil storage:
    // --> solve for return flow
    if (((poros3 - theta3) * d3) < hj1i1_L3) {
      returnflow = -(poros3 - theta3) * d3 * (1 + alpha3 * dtdx)
	       + (dtdx * qj1i) + hji1 + recharge - deficit;
      theta2 += returnflow / d2;
      _FluxL3toL2->matrix[r][c] = returnflow / dt ;
      // Update head
      hj1i1_L3 = (poros3 - theta3) * d3;
    }

    // === Lateral groundwater flow in L2 -------------------------

    // From here, theta2 is only the content of the non-saturated part of L2
    if (theta2 > fc2) {
      gw2 = (theta2 - fc2) * d2;
      theta2 = fc2;
    } else
    gw2 = 0;

    // Seepage to stream (if channel cell and channels are activated)
    if (ctrl.sw_channel && _channelwidth->matrix[r][c] > 0) {
      qc2 = _KsatL2->matrix[r][c] * gw2	* (1 - expl(-_chGW2param->matrix[r][c] * gw2));
      gw2 -= qc2 * dtdx;
    }

    // Deficit (for capillary flow)
    deficit = 0;
    if (fabs(fc2 - theta2) > RNDOFFERR) {
      deficit = (fc2 - theta2) * d2;
    }
    // Discharge (j is timestep) so j1i is total upstream discharge per unit width at t+1
    qj1i = _GW2upstreamBC->matrix[r][c];
    // head at the cell itself (end of it so j+1) at t
    hji1 = gw2 ; //_GrndWaterOld->matrix[r][c];
    //recharge to the groundwater system at the end of the time step in meters
    recharge = 0 ; // = 0 because percolation has already been factored in
    returnflow = 0;

    // Solution of the kinematic wave (hj1i1 = head "ready to go" downstream)
    hj1i1_L2 = (dtdx * qj1i + hji1 + recharge - returnflow - deficit)
    / (1 + alpha2 * dtdx); //R is in meters so no need to multiply by dt here

    // If there's deficit and negative head -> capillary flow to L2, no GW outflow
    // Same thing if it's a pit but there's no lateral outflow at the outlet
    if ((deficit > 0 && hj1i1_L2 < 0) || (d==5 && ctrl.sw_lat_exit==0)) {
      theta2 += (dtdx * qj1i + hji1 + recharge - returnflow) / d2;
      hj1i1_L2 = 0;
      // If there's deficit and positive head -> capillary flow to L2
    } else if (deficit > 0 && hj1i1_L2 >= 0)
    theta2 += (dtdx * qj1i + hji1 + recharge - returnflow
      - hj1i1_L2 * (1 + alpha2 * dtdx)) / d2;

    //if the new amount of water in the cell is larger than the soil storage:
    // --> solve for return flow
    if (((poros2 - theta2) * d2) < hj1i1_L2) {
      returnflow = -(poros2 - theta2) * d2 * (1 + alpha2 * dtdx)
      + (dtdx * qj1i) + hji1 + recharge - deficit;
      theta1 += returnflow / d1;
      _FluxL2toL1->matrix[r][c] = returnflow / dt ;
      // Update head
      hj1i1_L2 = (poros2 - theta2) * d2;
    }

    // === Lateral groundwater flow in L1 -------------------------

    // From here, theta1 is only the content of the non-saturated part of L1
    if (theta1 > fc1) {
      gw1 = (theta1 - fc1) * d1;
      theta1 = fc1;
    } else
    gw1 = 0;

    // Seepage to stream (if channel cell and channels are activated)
    if (ctrl.sw_channel && _channelwidth->matrix[r][c] > 0) {
      qc1 = _KsatL1->matrix[r][c] * gw1	* (1 - expl(-_chGW1param->matrix[r][c] * gw1));
      gw1 -= qc1 * dtdx;
    }

    // Deficit (for capillary flow)
    deficit = 0;
    if (fabs(fc1 - theta1) > RNDOFFERR) {
      deficit = (fc1 - theta1) * d1;
    }
    // Discharge (j is timestep) so j1i is total upstream discharge per unit width at t+1
    qj1i = _GW1upstreamBC->matrix[r][c];
    // head at the cell itself (end of it so j+1) at t
    hji1 = gw1 ; //_GrndWaterOld->matrix[r][c];
    //recharge to the groundwater system at the end of the time step in meters
    recharge = 0 ; // = 0 because percolation has already been factored in
    returnflow = 0;

    // Solution of the kinematic wave (hj1i1 = head "ready to go" downstream)
    hj1i1_L1 = (dtdx * qj1i + hji1 + recharge - returnflow - deficit)
    / (1 + alpha1 * dtdx); //R is in meters so no need to multiply by dt here

    // If there's deficit and negative head -> capillary flow to L1, no GW outflow
    // Same thing if it's a pit but there's no lateral outflow at the outlet
    if ((deficit > 0 && hj1i1_L1 < 0) || (d==5 && ctrl.sw_lat_exit==0)) {
      theta1 += (dtdx * qj1i + hji1 + recharge - returnflow) / d1;
      hj1i1_L1 = 0;
      // If there's deficit and positive head -> capillary flow to L1
    } else if (deficit > 0 && hj1i1_L1 >= 0)
    theta1 += (dtdx * qj1i + hji1 + recharge - returnflow
      - hj1i1_L1 * (1 + alpha1 * dtdx)) / d1;

    //if the new amount of water in the cell is larger than the soil storage:
    // --> solve for return flow
    if (((poros1 - theta1) * d1) < hj1i1_L1) {
      returnflow = -(poros1 - theta1) * d1 * (1 + alpha1 * dtdx)
      + (dtdx * qj1i) + hji1 + recharge - deficit;
      ponding += returnflow ;
      _FluxExfilt->matrix[r][c] = returnflow / dt ;
      // Update head
      hj1i1_L1 = (poros1 - theta1) * d1;
    }

    // === Channel routing

    if (ctrl.sw_channel && _channelwidth->matrix[r][c] > 0) {

      Schannel = _Schannel->matrix[r][c] ;

      //ponding += qc * dtdx;
      Schannel += ponding + (qc1+qc2+qc3) * dtdx;

      if(ctrl.sw_lat_exit==0 && d==5){
	       Qk1 = 0 ;
	        Si1j1 = Qij1 + Schannel * _dx * _dx ; // no need for qall
      } else {
	       //qall = ponding * _dx / dt;
	        qall = Schannel * _dx / dt; //ponding * _dx / dt;
	         KinematicWave(Qk1, Si1j1, Qij1, qall, dt, r, c);
      }

      //Qk1 = ponding * _dx*_dx/dt  + Qij1 ;// oooold (before kinematic wave)

      // Not all ponding water get routed once in the channel..
      // what is the actual amount of run-off that contributes to streamflow then?
      // For lack of a better solution, it is the amount of ponding that is effectively
      // routed AFTER all groundwater and upstream streamflow has been used
      // (since groundwater effectively enters the stream)
      _FluxGW1toChn->matrix[r][c] = qc1 / _dx ;
      _FluxGW2toChn->matrix[r][c] = qc2 / _dx ;
      _FluxGW3toChn->matrix[r][c] = qc3 / _dx ;
      _FluxSrftoChn->matrix[r][c] = ponding / dt ; //std::max<double>(0.0,(Qk1 - (Qij1 + qc*_dx))*dtdx/_dx);
      // Accumulated fluxes
      _AccGW1toChn->matrix[r][c] += _FluxGW1toChn->matrix[r][c] * dt ;
      _AccGW2toChn->matrix[r][c] += _FluxGW2toChn->matrix[r][c] * dt ;
      _AccGW3toChn->matrix[r][c] += _FluxGW3toChn->matrix[r][c] * dt ;
      _AccSrftoChn->matrix[r][c] += _FluxSrftoChn->matrix[r][c] * dt;

      ponding = 0;
      Schannel = 0;

    }

    // Locate downstream cell (if it exists)
    lat_ok = 0;
    switch (d)
      {
      case 1:
	rr = r+1;
	cc = c-1;
	lat_ok = 1;
	break;
      case 2:
	rr = r+1;
	cc = c;
	lat_ok = 1;
	break;
      case 3:
	rr = r+1;
	cc = c+1;
	lat_ok = 1;
	break;
      case 4:
	rr = r;
	cc = c-1;
	lat_ok = 1;
	break;
      case 5:
	if(ctrl.sw_lat_exit){
	  //if it is an outlet store the outflow m3s-1
	  _Gw1trOutput.cells.push_back(cell(r, c, alpha1 * hj1i1_L1 * _dx));
    _Gw2trOutput.cells.push_back(cell(r, c, alpha2 * hj1i1_L2 *_dx));
    _Gw3trOutput.cells.push_back(cell(r, c, alpha3 * hj1i1_L3 * _dx));
	  _OvlndOutput.cells.push_back(cell(r, c, Qk1+ponding * _dx *_dx / dt));
	  //second term needed to account for outer at outlets with no channel
	}
	break;
      case 6:
	rr = r;
	cc = c+1;
	lat_ok = 1;
	break;
      case 7:
	rr = r-1;
	cc = c-1;
	lat_ok = 1;
	break;
      case 8:
	rr = r-1;
	cc = c;
	lat_ok = 1;
	break;
      case 9:
	rr = r-1;
	cc = c+1;
	lat_ok = 1;
	break;
      default:
	return -1;
      }

    // Check there is downstream cell
    if(lat_ok){
      // Add the previously calculated *discharge* (not elevation) to the downstream cell
      _GW1upstreamBC->matrix[rr][cc] += hj1i1_L1 * alpha1;
      _GW2upstreamBC->matrix[rr][cc] += hj1i1_L2 * alpha2;
      _GW3upstreamBC->matrix[rr][cc] += hj1i1_L3 * alpha3;
      _Disch_upstreamBC->matrix[rr][cc] += Qk1;
      _ponding->matrix[rr][cc] += ponding;
      // Input water for downstream cells (additive)
      _FluxLattoSrf->matrix[rr][cc] += ponding / dt ;
      _FluxLattoChn->matrix[rr][cc] += Qk1 / (_dx*_dx);
      _FluxLattoGW1->matrix[rr][cc] += hj1i1_L1 * alpha1 / _dx;
      _FluxLattoGW2->matrix[rr][cc] += hj1i1_L2 * alpha2 / _dx;
      _FluxLattoGW3->matrix[rr][cc] += hj1i1_L3 * alpha3 / _dx;
      // Accumulated fluxes
      _AccLattoSrf->matrix[rr][cc] += ponding ;
      _AccLattoChn->matrix[rr][cc] += Qk1*dtdx/_dx ;
      _AccLattoGW1->matrix[rr][cc] += hj1i1_L1 * alpha1 * dtdx;
      _AccLattoGW2->matrix[rr][cc] += hj1i1_L2 * alpha2 * dtdx;
      _AccLattoGW3->matrix[rr][cc] += hj1i1_L3 * alpha3 * dtdx;
    }

    if(ctrl.sw_lat_exit){
      // Outgoing water (outside of if(lat_ok) because can be 0)
      _FluxSrftoLat->matrix[r][c] = ponding / dt ;
      _FluxGW1toLat->matrix[r][c] = hj1i1_L1 * alpha1 / _dx ;
      _FluxGW2toLat->matrix[r][c] = hj1i1_L2 * alpha2 / _dx ;
      _FluxGW3toLat->matrix[r][c] = hj1i1_L3 * alpha3 / _dx ;
      _FluxChntoLat->matrix[r][c] = Qk1 / (_dx*_dx) ;
      // Accumulated outgoing water
      _AccSrftoLat->matrix[r][c] += ponding ;
      _AccGW1toLat->matrix[r][c] += hj1i1_L1 * alpha1 * dtdx ;
      _AccGW2toLat->matrix[r][c] += hj1i1_L2 * alpha2 * dtdx ;
      _AccGW3toLat->matrix[r][c] += hj1i1_L3 * alpha3 * dtdx ;
      _AccChntoLat->matrix[r][c] += Qk1*dtdx/_dx ;
    }


    // Tracking of lateral in/out + return + seepage
    if(ctrl.sw_trck){

      trck.MixingV_latup(*this, ctrl, d1, d2, d3,
			 Qk1, dtdx, _dx, r, c);
      // Tracking lateral inputs to the downstream cell
      // Summed tracking contribution downstream cells (for mixing)
      if(lat_ok == 1)
	     trck.FCdownstream(*this, ctrl, r, c, rr, cc);
      else if(ctrl.sw_lat_exit)
	     // Catchment outlets / pits' values
	      trck.OutletVals(*this, ctrl, 1, r, c);

    }

    // Update ponding and water contents
    if (ctrl.sw_channel && _channelwidth->matrix[r][c] > 0){
      _Schannel->matrix[r][c] = Si1j1 / (_dx * _dx);
      _ponding->matrix[r][c] = 0.0 ; //Si1j1 / (_dx * _dx);
    }else{
      _Schannel->matrix[r][c] = 0.0;
      // Keep ponding at outlet if no lateral output
      if(ctrl.sw_lat_exit || (ctrl.sw_lat_exit==0 && d!=5))
	_ponding->matrix[r][c] = 0.0 ;
      //ponding = 0.0 ;
    }

    _soilmoist1->matrix[r][c] = theta1 + hj1i1_L1 / d1;
    _soilmoist2->matrix[r][c] = theta2 + hj1i1_L2 / d2;
    _soilmoist3->matrix[r][c] = theta3 + hj1i1_L3 / d3;
    // Groundwater is not calculated here anymore, as it may involve
    // L1 and L2 saturated contents
    //_GrndWater->matrix[r][c] = hj1i1;

    // Saturation of L1 ?
    if (fabs(poros1 - _soilmoist1->matrix[r][c] ) < RNDOFFERR){
      _IsSaturated->matrix[r][c] = 1 ;
    } else {
      _IsSaturated->matrix[r][c] = 0 ;
    }

    // Save river discharge
    _Disch_old->matrix[r][c] = Qk1;
    Qk1 = 0;

    // Accumulated fluxes
    _AccInfilt->matrix[r][c] += _FluxInfilt->matrix[r][c] * dt;
    _AccPercolL2->matrix[r][c] += _FluxPercolL2->matrix[r][c] * dt;
    _AccPercolL3->matrix[r][c] += _FluxPercolL3->matrix[r][c] * dt;
    _AccRecharge->matrix[r][c] += _FluxRecharge->matrix[r][c] * dt ;
    _AccLeakage->matrix[r][c] += _Leakage->matrix[r][c] * dt ;

    _AccExfilt->matrix[r][c] += _FluxExfilt->matrix[r][c] * dt;
    _AccL2toL1->matrix[r][c] += _FluxL2toL1->matrix[r][c] * dt;
    _AccL3toL2->matrix[r][c] += _FluxL3toL2->matrix[r][c] * dt ;

    _AccEvaporationI->matrix[r][c] += _EvaporationI_all->matrix[r][c] *dt;
    _AccEvaporationS->matrix[r][c] += _EvaporationS_all->matrix[r][c] *dt;
    _AccEvaporationT->matrix[r][c] += _Transpiration_all->matrix[r][c] *dt;

  }


  // Save previous GW and surface state
  //*_GrndWater_old = *_GrndWater; // no need anymore
  //*_ponding_old = *_ponding;
  //*_Schannel_old = *_Schannel;

  //	if(upstreamBC)
  //		delete upstreamBC;

  return EXIT_SUCCESS;
}
