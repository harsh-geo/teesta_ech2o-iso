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
 * SolveCanopyFluxes.cpp
 *
 *  Created on: Jul 9, 2010
 *      Author: Marco.Maneta
 */

#include"Basin.h"

int Basin::SolveCanopyFluxes(Atmosphere &atm, Control &ctrl) {

  UINT4 r, c;
  REAL8 dt = ctrl.dt;

  REAL8 Tp = 0;
  REAL8 maxTp = 0;
  REAL8 minTp = 0;
  REAL8 snow = 0; //amount of snow reaching the ground ms-1
  REAL8 rain = 0;//amount of rain reaching the ground ms-1
  REAL8 sno_rain_thres = 0; //temperature threshold for snow rain transition, degC

  REAL8 ra; //soil aerodynamic resistance


  REAL8 evap = 0; //evaporation for the tree groves
  REAL8 transp = 0; //transpiratin for the tree groves
  REAL8 LE = 0; //latent heat flux for the tree groves (evapI + transpi)
  REAL8 H = 0; //sensible heat flux for the tree groves
  REAL8 netR = 0; //net radiation for the tree groves
  REAL8 evap_f = 0; //total evaporation for the entire cell
  REAL8 transp_f = 0; //total transpiration for the entire cell
  //REAL8 ETP;

  //canopy storage parameters
  REAL8 D = 0; //canopy trascolation (amount of water that actually reach the ground)
  REAL8 DelCanStor = 0; //Canopy Storage

  //soil parameters
  REAL8 rootdepth;
  REAL8 theta_r1, theta_r2, theta_r3;
  REAL8 fc3;
  REAL8 poros1, poros2, poros3;
  REAL8 psi_ae;
  REAL8 bclambda;

  REAL8 froot1;
  REAL8 froot2;
  REAL8 froot3;
  //soil layer depths
  REAL8 d1;
  REAL8 d2;
  REAL8 d3;

  //aerodynamic resistance parameters
  REAL8 za; //height of wind speed measurements
  REAL8 z0o; // roughness length
  REAL8 zdo; //zero plane displacement
  REAL8 wind; //wind speed
  REAL8 treeheight;

  REAL8 theta;// = 0;
  REAL8 theta2;// = 0;
  REAL8 theta3;// = 0;
  REAL8 theta_available=0; //water available to roots
  
  REAL8 dth1, dth2, dth3;
  REAL8 pTrp1, pTrp2, pTrp3;

  UINT4 nsp;
  REAL8 p; //fraction of species s
  REAL8 veg_p; //summed fraction of vegetation

  //unsigned int j;
  UINT4 s;
  int  thre=0;

  // Initialize fluxes to zero
  _latheat_veg->reset();
  _sensheat_veg->reset();
  _netrad_veg->reset();
  _FluxTranspiL1->reset();
  _FluxTranspiL2->reset();
  _FluxTranspiL3->reset();
  
#pragma omp parallel default(none)					\
  private( s, r,c, p,  treeheight, wind, za, z0o, zdo,			\
	   Tp, maxTp, minTp, snow, rain, sno_rain_thres, evap,		\
	   transp, LE, H, netR, evap_f, transp_f, D, DelCanStor, \
	   theta, theta2, theta3, theta_available, ra,			\
	   psi_ae, bclambda, rootdepth, froot1, froot2, froot3, d1, d2, d3, \
	   theta_r1, theta_r2, theta_r3, fc3,				\
	   pTrp1, pTrp2, pTrp3, veg_p,					\
	   poros1, poros2, poros3, dth1, dth2, dth3)				\
  shared(nsp, atm, ctrl, dt, thre)

  {
#ifdef _OPENMP
    thre = omp_get_num_threads();
#endif

#pragma omp single
    printf("\nnum threads %d: ", thre);
#pragma omp for nowait
    for (unsigned int j = 0; j < _vSortedGrid.cells.size(); j++) {


      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;

      /*--------*/
      nsp = fForest->getNumSpecies();

      veg_p = 0;
      treeheight = 0;
      evap_f = 0;
      transp_f = 0;

      theta = _soilmoist1->matrix[r][c]; //soil moisture at time t
      theta2 = _soilmoist2->matrix[r][c];
      theta3 = _soilmoist3->matrix[r][c];
      theta_r1 = _theta_rL1->matrix[r][c];
      theta_r2 = _theta_rL2->matrix[r][c];
      theta_r3 = _theta_rL3->matrix[r][c];
      fc3 = _fieldcapL3->matrix[r][c];

      psi_ae = _psi_ae->matrix[r][c];
      bclambda = _BClambda->matrix[r][c];


      d1 = _depth_layer1->matrix[r][c];
      d2 = _depth_layer2->matrix[r][c];
      d3 = _soildepth->matrix[r][c] - d1 - d2;

      poros1 = _porosityL1->matrix[r][c];
      poros2 = _porosityL2->matrix[r][c];
      poros3 = _porosityL3->matrix[r][c];

      
      // --- LOOP ON SPECIES --------------------------------------
      for (s = 0; s < nsp; s++) {
	p = fForest->getPropSpecies(s, r, c);
	if (p == 0)
	  continue; //if no species j present, continue

	DelCanStor = 0;
	D = 0;
	evap = 0;
	transp = 0;
	LE = H = 0 ;
	netR = 0;
     
	if (s == nsp - 1) { //if this is bare ground set D to precip and skip the tree stuff

	  D = atm.getPrecipitation()->matrix[r][c];
	} else {

	  wind = atm.getWindSpeed()->matrix[r][c];
       
	  veg_p += p;
	  treeheight = max<REAL8>(0.01, fForest->getTreeHeight(s, r, c));

	  /*TODO: Tentative relationship between forest height and wind velocity profile parameters*/
	  za = treeheight + 2;
	  z0o = powl(treeheight, 1.19) * 0.057544; //powl( 10, -1.24+1.19*log10l(treeheight) );     //treeheight > 1 ? 0.1 : treeheight * 0.1;
	  zdo = powl(treeheight, 0.98) * 0.707946; //powl( 10, 0.98*log10l(treeheight)-0.15); //treeheight > 1 ? 0.1 : treeheight * 0.7;
       
	  theta = _soilmoist1->matrix[r][c]; //soil moisture at time t
	  theta2 = _soilmoist2->matrix[r][c];
	  theta3 = _soilmoist3->matrix[r][c];
	  froot1 = fForest->getRootFrac1(s)->matrix[r][c];
	  froot2 = fForest->getRootFrac2(s)->matrix[r][c];
	  //froot1 = _rootfrac1->matrix[r][c];
	  //froot2 = _rootfrac2->matrix[r][c];
	  froot3 = 1 - froot1 - froot2;

	  theta_available = (theta-theta_r1) * froot1 + 
	    (theta2-theta_r2) * froot2 + (theta3-theta_r3) * froot3;

	  //cout << "theta_a : " << theta_available << ", theta : " << theta <<
	  //  ", theta2 : " << theta2 << ", theta3 : " << theta3 << endl;

	  //root depth is the depth of layers that contain 95% of roots
	  rootdepth = _Zroot95->matrix[r][c];
	  /*if (froot1 > 0.95)
	    rootdepth = d1;
	  else if ((froot1 + froot2) > 0.95)
	    rootdepth = d1 + d2;
	  */

	  ra = CalcAerodynResist(wind, za, 0, 0, z0o, zdo, treeheight,
				 fForest->getLAISpecies(s, r, c),
				 getCanopyTemp(s)->matrix[r][c],
				 atm.getTemperature()->matrix[r][c], ctrl.toggle_ra,
				 false);

	  fForest->CanopyInterception(atm, ctrl, DelCanStor, D, s, r, c); //calculates canopy interception and trascolation

	  fForest->SolveCanopyEnergyBalance(*this, atm, ctrl,
					    theta_r1, theta_r2, theta_r3,
					    rootdepth, psi_ae, bclambda, 
					    ra, DelCanStor, evap, transp, LE, H, netR,
					    s, r, c);
       
	  // Canopy evap-related update etc.
	  _CanopyStorage->matrix[r][c] += DelCanStor * p;
       
	  _latheat_veg->matrix[r][c] += LE * p ;
	  _sensheat_veg->matrix[r][c] += H * p ;
	  _netrad_veg->matrix[r][c] += netR * p ;
       
	  if (_CanopyStorage->matrix[r][c] < RNDOFFERR)
	    _CanopyStorage->matrix[r][c] = 0.0;
       
	  evap_f += evap * p; //evaporation at t=t+1
	  // ---------------------------

	  // Transpiration-related update etc.
	  transp_f += transp * p;
       
	  pTrp1 = ((theta-theta_r1)*froot1) / theta_available;
	  pTrp2 = ((theta2-theta_r2)*froot2) / theta_available;
	  pTrp3 = ((theta3-theta_r3)*froot3) / theta_available;
       
	  dth1 = transp * p * dt * pTrp1 /d1;
	  dth2 = transp * p * dt * pTrp2 /d2;
	  dth3 = transp * p * dt * pTrp3 /d3;

	  theta  -= dth1 ; //soil moisture at t=t+1
	  theta2 -= dth2 ; //soil moisture at t=t+1
	  theta3 -= dth3 ; //soil moisture at t=t+1

	  // Separate layers contributions
	  _FluxTranspiL1->matrix[r][c] += dth1 * d1;
	  _FluxTranspiL2->matrix[r][c] += dth2 * d2;
	  _FluxTranspiL3->matrix[r][c] += dth3 * d3;

	  // Update soil moisture objects
	  _soilmoist1->matrix[r][c] = theta;
	  _soilmoist2->matrix[r][c] = theta2;
	  _soilmoist3->matrix[r][c] = theta3;
	      
	} // end if bare / veg
     
	Tp = atm.getTemperature()->matrix[r][c];
	maxTp = atm.getMaxTemperature()->matrix[r][c];
	minTp = atm.getMinTemperature()->matrix[r][c];
	sno_rain_thres = atm.getRainSnowTempThreshold();

	if(maxTp <= sno_rain_thres){
	  snow = D;
	  rain = 0;
	}
	else if(minTp > sno_rain_thres){
	  rain = D;
	  snow = 0;
	}
	else{
	  snow = D * max<REAL8>(0.0, (sno_rain_thres - minTp) /(maxTp - minTp));
	  rain = D - snow;
	}


	_snow->matrix[r][c] +=  snow * dt * p;
	_ponding->matrix[r][c] += rain * dt * p;
     
      } //end for over species

      // Cumulative values of layer contribution to transpiration
      _AccTranspiL1->matrix[r][c] += _FluxTranspiL1->matrix[r][c];
      _AccTranspiL2->matrix[r][c] += _FluxTranspiL2->matrix[r][c];
      _AccTranspiL3->matrix[r][c] += _FluxTranspiL3->matrix[r][c];
      
      // Vegetation-summed values
      _Evaporation->matrix[r][c] = evap_f + transp_f; //total evaporation for the entire cell
      _Transpiration_all->matrix[r][c]  = transp_f ;
      _EvaporationI_all->matrix[r][c] = evap_f ;

    }//end for
  }//end omp parallel


  return EXIT_SUCCESS;
}
