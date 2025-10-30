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
 * Tracking.h
 *
 *  Created on: Nov 14, 2016
 *      Author: Sylvain Kuppel
 *
 */

#ifndef TRACKING_H_
#define TRACKING_H_

#include "Grid.h"
#include "SortGrid.h"
#include "InitConf.h"
#include "Atmosphere.h"
#include "Basin.h"
#include "Tracer.h"

#include <omp.h>
#include <errno.h>

using namespace std;

class Basin;
class Tracking {

  // Tracer types included in the simulation
  vector<string> _TracerList ; // Names
  UINT4 _Ntrc; // Quantity

  // Tracer structure
  Tracer *_tracers ;
  //TracerVeg *_tracersV ;

  // Control volume (area) from transit/residence times tracking: only where _Age_domain > 0
  // are water ages incremented. By default, it is the whole simulation domain
  grid *_AgeDomain ;

  // Turbulent factor used for kinetic fractionation of isotope during evoparation
  // can be set to 1 or a function of soil water content (Mathieu and Bariac, 1996)
  grid *_TurbulentFactor ;

  //check maps mainly to make sure no nodata values are in the domain.
  void CheckMapsTrck(Control &ctrl, Basin &bsn);

 public:

  //Constructors
  Tracking();
  Tracking(Control &ctrl, Basin &bsn);

  //Destructor
  ~Tracking();

  // Stack vectors of report flags
  int SetReportFlagsTrck(Control &ctrl) ;

  // Assign initial value
  void SetTracersStateVarsMaps(Basin &bas, Control &ctrl) ;

  void MixingV_down(Basin &bsn, Control &ctrl,
		    double &d1, double &d2, double &d3, REAL8 fSchan, //double &fc,
		    int r, int c, int step);

  void MixingV_latup(Basin &bsn, Control &ctrl,
		     double &d1, double &d2, double &d3, //double &fc,
		     double &Qk1, double &dtdx, double &dx, int r, int c);

  void MixingV_evapS(Atmosphere &atm, Basin &bsn, Control &ctrl,
		     double &d1, double &theta_new,
		     double Ts, double &etp, double &beta,
		     vector<double> &Trc_evap, int r, int c);

  void MixingV_snow(Atmosphere &atm, Basin &bsn, Control &ctrl, double &h, double &dh, int r, int c);

  void MixingV_through(Atmosphere &atm, Basin &bsn, Control &ctrl,
        double &rain, double &irrig, double &p, int r, int c);

  void FCdownstream(Basin &bsn, Control &ctrl,
		    //double &Qk1, double &dtdx, double &dx,
        int r, int c, int rr, int cc);

  void MixingTPD_postET(Basin &bsn, Control &ctrl,
			double &dtheta, double &dtheta2,
			double &kTB_L1, double &kTB_L2,
			double &kMW_L1, double &kMW_L2,
			int r, int c);

  // Outlet lateral fluxes' signatures
  void OutletVals(Basin &bsn, Control &ctrl, int mode, int r, int c);

  // Generic function for both isotopes, using the 'iso' toggle: 0=deuterium, 1=oxygen18
  int Frac_Esoil(Atmosphere &atm, Basin &bsn, Control &ctrl,
		 REAL8 V_old, REAL8 V_new, REAL8 &theta,
		 REAL8 &di_old, REAL8 &di_new, REAL8 &di_evap,
		 REAL8 &Ts, int r, int c, int k);

  // Age increment at end of time step
  int IncrementAge(Basin &bsn, Control &ctrl, int k);

  // Soil averaged quantities
  int CalcTrcksoil_12(Basin &bsn, int iTrc);
  int CalcTrcksoil_Av(Basin &bsn, int iTrc);
  int CalcTrcksoil_GW(Basin &bsn, int iTrc);

  // Convert grid from isotopic ratios to isotopic deltas
  void Ratio2DeltaGrid(const Basin &bsn, const grid &m, grid &mO, int iso);
  void Ratio2DeltaGrid_L1L2(const Basin &bsn, const grid &mL1, const grid &mL2, grid &mO, int iso);
  void Ratio2DeltaGrid_SoilAv(const Basin &bsn, const grid &mL1, const grid &mL2,
			      const grid &mL3, const grid &mGW, grid &mO, int iso);
  //int ReadConfigTrck(Control &ctrl, string confilename = "configTrck.ini");

  // Conversion from soil to two-pore and vice-versa
  int CalcInitTPD(Basin &bsn, Control &ctrl);
  int CalcTPDtoLayers(Basin &bsn, Control &ctrl);

  //getters
  UINT4 getNumTracers() const {
    return _Ntrc;
  }

  string getTracerName(UINT4 n) const {
    return _tracers[n]._name ;
  }

  vector<string> getTracerList() const {
    return _TracerList ;
  }

  grid *getTurbulentFactor() const {
    return _TurbulentFactor;
  }

  // Getters of tracer signature (d2H, d18O, cCl, age, artifical...)
  //grid *getd2Hprecip() const {
  //  return _d2Hprecip;
  //}
  grid *getairTracers(UINT4 n) const {
    return _tracers[n]._air;
  }
  grid *getcanopyTracers_sum(UINT4 n) const {
    return _tracers[n]._canopy_sum;
  }
  grid *getsnowpackTracers(UINT4 n) const {
    return _tracers[n]._snowpack;
  }
  grid *getsnowmeltTracers(UINT4 n) const {
    return _tracers[n]._snowmelt;
  }
  grid *getpondingTracers(UINT4 n) const {
    return _tracers[n]._ponding;
  }
  grid *getchannelTracers(UINT4 n) const {
    return _tracers[n]._channel;
  }
  grid *getinfiltTracers(UINT4 n) const {
    return _tracers[n]._infilt;
  }
  grid *getexfiltTracers(UINT4 n) const {
    return _tracers[n]._exfilt;
  }
  grid *getsoilTracersL1(UINT4 n) const {
    return _tracers[n]._soilL1;
  }
  grid *getsoilTracersL2(UINT4 n) const {
    return _tracers[n]._soilL2;
  }
  grid *getsoilTracersL1L2(UINT4 n) const {
    return _tracers[n]._soilL1L2;
  }
  grid *getsoilTracersL3(UINT4 n) const {
    return _tracers[n]._soilL3;
  }
  grid *getsoilTracersAv(UINT4 n) {
    return _tracers[n]._soilAv;
  }
  grid *getGWallTracers(UINT4 n) const {
    return _tracers[n]._GWall;
  }
  grid *getGWtopTracers(UINT4 n) const {
    return _tracers[n]._GWtop;
  }
  grid *getevapSTracers_sum(UINT4 n) const {
    return _tracers[n]._evapS_sum;
  }
  grid *getevapITracers_sum(UINT4 n) const {
    return _tracers[n]._evapI_sum;
  }
  grid *getevapTTracers_sum(UINT4 n) const {
    return _tracers[n]._evapT_sum;
  }
  grid *getleakageTracers(UINT4 n) const {
    return _tracers[n]._leakage;
  }
  grid *getGW1toChnTracers(UINT4 n) const {
    return _tracers[n]._GW1toChn;
  }
  grid *getGW2toChnTracers(UINT4 n) const {
    return _tracers[n]._GW2toChn;
  }
  grid *getGW3toChnTracers(UINT4 n) const {
    return _tracers[n]._GW3toChn;
  }
  grid *getSrftoChnTracers(UINT4 n) const {
    return _tracers[n]._SrftoChn;
  }
  grid *getrechargeTracers(UINT4 n) const {
    return _tracers[n]._recharge;
  }
  const vectCells *getOvlndOutputTracers(UINT4 n) const {
    return &_tracers[n]._OvlndOutput;
  }
  const vectCells *getGw1trOutputTracers(UINT4 n) const {
    return &_tracers[n]._Gw1trOutput;
  }
  const vectCells *getGw2trOutputTracers(UINT4 n) const {
    return &_tracers[n]._Gw2trOutput;
  }
  const vectCells *getGw3trOutputTracers(UINT4 n) const {
    return &_tracers[n]._Gw3trOutput;
  }

  grid *getsoilTracersMW1(UINT4 n) const {
    return _tracers[n]._soilMW1;
  }
  grid *getsoilTracersMW2(UINT4 n) const {
    return _tracers[n]._soilMW2;
  }
  grid *getsoilTracersTB1(UINT4 n) const {
    return _tracers[n]._soilTB1;
  }
  grid *getsoilTracersTB2(UINT4 n) const {
    return _tracers[n]._soilTB2;
  }
  // -------

  // Age domain
  grid *getAgeDomain() const {
    return _AgeDomain;
  }

  // --- Setters
  void setcanopyTracers_sum(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._canopy_sum->matrix[row][col] = value;
  }
  void setevapSTracers_sum(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._evapS_sum->matrix[row][col] = value;
  }
  void setevapITracers_sum(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._evapI_sum->matrix[row][col] = value;
  }
  void setevapTTracers_sum(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._evapT_sum->matrix[row][col] = value;
  }
  void setsoilTracersL1(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._soilL1->matrix[row][col] = value;
  }
  void setsoilTracersL2(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._soilL2->matrix[row][col] = value;
  }
  void setsoilTracersL3(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._soilL3->matrix[row][col] = value;
  }
  void setsoilTracersMW1(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._soilMW1->matrix[row][col] = value;
  }
  void setsoilTracersMW2(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._soilMW2->matrix[row][col] = value;
  }
  void setsoilTracersTB1(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._soilTB1->matrix[row][col] = value;
  }
  void setsoilTracersTB2(UINT4 n, UINT4 row, UINT4 col, REAL8 value) {
    _tracers[n]._soilTB2->matrix[row][col] = value;
  }
  void resetFLatTracers(UINT4 n) { // reset summed lateral contributions
    _tracers[n]._FLattoGW1->reset();
    _tracers[n]._FLattoGW2->reset();
    _tracers[n]._FLattoGW3->reset();
    _tracers[n]._FLattoChn->reset();
    _tracers[n]._FLattoSrf->reset();
  }
  // ---- Mixing equations ------------------------------------------------------------------
  // When there's only input
  double InputMix(double hold, double iold, double qin, double iin){

    double inew = 0;
    // Assign fluxes
    if(hold + qin > RNDOFFERR)
      inew = (iold*hold + iin*qin)/ (hold + qin);
    else
      inew = iold;
    return inew;
  }

  // Mixing when input and output: two modes to approximate what representative h and i
  // values are used in discretization of the mass conservation DE.
  // If mode = 0, h = hold and i=inew. Mixing without output influence on signature.
  // If mode = 1, h = (hold+qin+std::max<double>(0,hold-qout))
  //          and i = 0.5*(inew+iold). A more complex, and stable weighted-linear model of mixing.
  double InOutMix(double hold, double iold, double qin, double iin, double qout, int mode){

    double inew = 0;
    double hsum = 0;

    if(mode==0)
      inew = hold + qin > RNDOFFERR ? (iold*hold + iin*qin)/ (hold + qin) : iold;
    /* else if (mode==1) */
    /*   inew = hold + qin - 0.5*qout > RNDOFFERR ?  */
    /* 	((iold+1000)*(hold-0.5*qout) + (iin+1000)*qin)/ (hold - 0.5*qout + qin) -1000 : iold; */
    /* else if (mode==2){ */
    /*   hsum = 2*hold+qin-qout; */
    /*   inew = powl(hsum,2)/2 + hold*qin > RNDOFFERR ?  */
    /* 	((iold+1000)*(powl(hsum,2)/2-(hsum-hold)*qin) + (iin+1000)*qin*hsum) / */
    /* 	(powl(hsum,2)/2 + hold*qin) -1000 : iold; */
    /*   //(iold*(powl(hsum,2)/2-(hsum-hold)*qin) + iin*qin*hsum) / */
    /*   //(powl(hsum,2)/2 + hold*qin) : iold; */
    //}
    else if(mode ==1) {
      hsum = 0.5*(hold+qin+std::max<double>(0,hold-qout));
      inew = 0.5*hsum+qin > RNDOFFERR ?
	//((iold+1000)*(hsum-0.5*qin) + (iin+1000)*qin)/ (hsum + 0.5*qin) -1000 : iold;
      	(iold*(hsum-0.5*qin) + iin*qin)/ (hsum + 0.5*qin) : iold;
    }

    return inew;
  }
  // ------------------------------------------------------------------------------------------
};

#endif /* TRACKING_H_ */
