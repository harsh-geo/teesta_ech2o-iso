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
#include <vector>
//#include <chrono>

int Basin::SolveCanopyFluxes(Atmosphere &atm, Control &ctrl, Tracking &trck) {

	UINT4 r, c;
	REAL8 dt = ctrl.dt;

  //REAL8 Tp = 0;
	REAL8 maxTp = 0;
	REAL8 minTp = 0;
  REAL8 snow = 0; //amount of snow reaching the ground ms-1
  REAL8 rain = 0;//amount of rain reaching the ground ms-1
  REAL8 sno_rain_thres = 0; //temperature threshold for snow rain transition, degC

  REAL8 ra; //soil aerodynamic resistance


  REAL8 evap = 0; //evaporation for the tree groves
  REAL8 transp = 0; //transpiration for the tree groves
  REAL8 transpL1, transpL2, transpL3 ; //transpiration components from each layer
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
  vector<REAL8> theta_r(3), psi_ae(3), bclambda(3);
  //vector<REAL8> phi(3), fc(3);

  // Root fractions
  REAL8 froot1;
  REAL8 froot2;
  REAL8 froot3;
  // RWU mode = 0 : "effective" root fraction using 95% rooting depth (rootdepth)
  // e.g. if rootdepth falls in L2 but f3>0, f3n = 0 and f1n and f2n are readjusted
  REAL8 rootdepth;
  REAL8 f1n ;
  REAL8 f2n ;
  REAL8 f3n ;
  REAL8 kr;
  // RWU mode = 1 ; ease function variables
  vector<REAL8> psi(3), cnd(3), hgt(3), easy(3) ;
  REAL8 maxeasy, toteasy ;

  // Subsurface layer depths
  REAL8 d;
  REAL8 d1;
  REAL8 d2;
  REAL8 d3;
  
  //aerodynamic resistance parameters
  REAL8 za; //height of wind speed measurements
  REAL8 z0o; // roughness length
  REAL8 zdo; //zero plane displacement
  REAL8 wind; //wind speed
  REAL8 treeheight;

  REAL8 thetaL1;// = 0;
  REAL8 thetaL2;// = 0;
  REAL8 thetaL3;// = 0;
  REAL8 theta_available=0; //water available to roots

  REAL8 dth1, dth2, dth3;
  REAL8 pTrp1, pTrp2, pTrp3;

  UINT4 nsp;
  REAL8 p; //fraction of species s
  REAL8 veg_p; //summed fraction of vegetation

  //unsigned int j;
  UINT4 s;
  int  thre=0;

  // Tracking
  REAL8 d2HevapT_f, d18OevapT_f, AgeevapT_f;
  REAL8 d2HevapI_f, d18OevapI_f, AgeevapI_f;
  REAL8 d2Hcanopy_f, d18Ocanopy_f, cClcanopy_f, Agecanopy_f;
  REAL8 kTB_L1, kTB_L2;
  REAL8 kMW_L1, kMW_L2;
  REAL8 theta_MW1, theta_MW2;
  // Initialize to zero
  _latheat_veg->reset();
  _sensheat_veg->reset();
  _netrad_veg->reset();
  _FluxThroughfall->reset();
  _FluxTranspiL1->reset();
  _FluxTranspiL2->reset();
  _FluxTranspiL3->reset();
  _FluxSnowmelt->reset(); // snowmelt flux
  if(ctrl.sw_trck){
    //For tracking
    _FluxCnptoSrf->reset(); // canopy/sky to surface
    _FluxCnptoSnow->reset(); // canopy/sky to snowpack
  }

#pragma omp parallel default(none)					\
  private( s, r,c, p,  treeheight, wind, za, z0o, zdo,			\
  	maxTp, minTp, snow, rain, sno_rain_thres, evap,		\
  	transp, transpL1, transpL2, transpL3, \
  	LE, H, netR, evap_f, transp_f, D, DelCanStor, \
  	thetaL1, thetaL2, thetaL3, theta_available, ra,			\
  	psi_ae, bclambda,	theta_r,					\
  	psi, cnd, hgt, easy, toteasy, maxeasy, \
  	rootdepth, froot1, froot2, froot3, f1n, f2n, f3n, kr,	\
  	d, d1, d2, d3,						\
  	pTrp1, pTrp2, pTrp3, veg_p, d2HevapT_f, d18OevapT_f, AgeevapT_f, \
  	d2HevapI_f, d18OevapI_f, AgeevapI_f,				\
  	d2Hcanopy_f, d18Ocanopy_f, cClcanopy_f, Agecanopy_f,		\
  	kTB_L1, kMW_L1, kTB_L2, kMW_L2, \
  	theta_MW1, theta_MW2, dth1, dth2, dth3)		\
  shared(nsp, atm, ctrl, trck, dt, thre, std::cout)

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
  		froot1 = froot2 = froot3 = rootdepth = 0;

      // for pedotransfer functions in each layer
  		theta_r.clear();
  		theta_r.push_back(_theta_rL1->matrix[r][c]);
  		theta_r.push_back(_theta_rL2->matrix[r][c]);
  		theta_r.push_back(_theta_rL3->matrix[r][c]);
  		psi_ae.clear();
  		psi_ae.push_back(_psi_aeL1->matrix[r][c]);
  		psi_ae.push_back(_psi_aeL2->matrix[r][c]);
  		psi_ae.push_back(_psi_aeL3->matrix[r][c]);
  		bclambda.clear();
  		bclambda.push_back(_BClambdaL1->matrix[r][c]);
  		bclambda.push_back(_BClambdaL2->matrix[r][c]);
  		bclambda.push_back(_BClambdaL3->matrix[r][c]);
      // layer depths
  		d = _soildepth->matrix[r][c] ;
  		d1 = _depth_layer1->matrix[r][c];
  		d2 = _depth_layer2->matrix[r][c];
  		d3 = d - d1 - d2;

  		pTrp1 = pTrp2 = pTrp3 = 0;
  		dth1 = dth2 = dth3 = 0;

      // Tracking: initialize summed values
  		d2HevapT_f = 0;
  		d18OevapT_f = 0;
  		AgeevapT_f = 0;
  		d2HevapI_f = 0;
  		d18OevapI_f = 0;
  		AgeevapI_f = 0;
  		d2Hcanopy_f = 0;
  		d18Ocanopy_f = 0;
  		cClcanopy_f = 0;
  		Agecanopy_f = 0;
  		kTB_L1 = 0;
  		kTB_L2 = 0;
  		kMW_L1 = 0;
  		kMW_L2 = 0;
  		theta_MW1 = 0;
  		theta_MW2 = 0;

  		if(ctrl.sw_trck and ctrl.sw_TPD){
  			theta_MW1 = _moist_MW1->matrix[r][c];
  			theta_MW2 = _moist_MW2->matrix[r][c];
  		}

      // --- LOOP ON SPECIES --------------------------------------
  		for (s = 0; s < nsp; s++) {

  			p = fForest->getPropSpecies(s, r, c);

  			if (p == 0){ // no species -> nan for signatures
  				if (ctrl.sw_trck and ctrl.sw_2H){
			      fForest->setd2Hcanopy(s, r, c, sqrt(-1));
			      fForest->setd2HevapI(s, r, c, sqrt(-1));
			      fForest->setd2HevapT(s, r, c, sqrt(-1));
			      fForest->setd2HevapS(s, r, c, sqrt(-1));
  				}
			    if(ctrl.sw_trck and ctrl.sw_18O){
	      		fForest->setd18Ocanopy(s, r, c, sqrt(-1));
			      fForest->setd18OevapI(s, r, c, sqrt(-1));
			      fForest->setd18OevapT(s, r, c, sqrt(-1));
			      fForest->setd18OevapS(s, r, c, sqrt(-1));	      		
			    }
	      	if(ctrl.sw_trck and ctrl.sw_Cl)
			      fForest->setcClcanopy(s, r, c, sqrt(-1));
			    if(ctrl.sw_trck and ctrl.sw_Age){
			      fForest->setAgecanopy(s, r, c, sqrt(-1)) ;
			      fForest->setAgeevapI(s, r, c, sqrt(-1));
			      fForest->setAgeevapT(s, r, c, sqrt(-1));
			      fForest->setAgeevapS(s, r, c, sqrt(-1));
			    }

			    continue; //if no species j present, continue
  			}

	DelCanStor = 0;
	D = 0;
	evap = 0;
	transpL1 = transpL2 = transpL3 = transp = 0;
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

	  //soil moisture at time t
	  thetaL1 = _soilmoist1->matrix[r][c];
	  thetaL2 = _soilmoist2->matrix[r][c];
	  thetaL3 = _soilmoist3->matrix[r][c];

	  // "Baseline" fractional contribution of each layer to RWU
	  if(ctrl.toggle_fRWU == 0){ 
	  	//Based on structural root profile (exponential)

		  // root fraction in each layer for this vegetation type
	  	froot1 = fForest->getRootFrac1(s)->matrix[r][c];
	  	froot2 = fForest->getRootFrac2(s)->matrix[r][c];
	  	froot3 = 1 - froot1 - froot2;

		  //theta_available = (theta-theta_rL1) * froot1 +
		  //  (thetaL2-theta_rL2) * froot2 + (thetaL3-theta__rL3) * froot3;

		  // root depth is the depth above which are 95% of roots
	  	rootdepth = fForest->getRootDepth95(s)->matrix[r][c];
		  //rootdepth = _Zroot95->matrix[r][c];
		  // Effective fractions:
		  // e.g. if rootdepth falls in L2 but f3>0, f3 = 0 and f1 and froot2 are readjusted
	  	if(ctrl.sw_zPTF or ctrl.sw_dyn_RWU){
	  		f1n = froot1 ;
	  		f2n = froot2 ;
	  		f3n = froot3 ;
		    if(rootdepth < d){ //rootdepth within d
		    	if(rootdepth > (d1+d2)) {
						// L1, L2 and L3 with root water uptake
		    		kr = fForest->getKRoot(s);
		    		f1n = froot1 * (1-expl(-kr*d))/(1-expl(-kr*rootdepth));
		    		f2n = froot2 * (1-expl(-kr*d))/(1-expl(-kr*rootdepth));
		    		f3n = 1 - f1n - f2n;
		    	} else if(rootdepth > d1){
					// if L1 and L2 with root water uptake
		    		kr = fForest->getKRoot(s);
						f1n = froot1 * (1-expl(-kr*d))/(1-expl(-kr*rootdepth)) ; // / (froot1 + froot2);
						f2n = 1 - f1n ;
						f3n = 0;
					} else {
						f1n = 1 ;
						f2n = f3n = 0 ;
					}
				}
				froot1 = f1n ;
				froot2 = f2n ;
				froot3 = f3n ;
			}
		} else if (ctrl.toggle_fRWU == 1) {
			// Based on a dimensionless “ease function” (e)
			// for each soil layer (j) using water potential and
			// depth below the soil surface (Miguez-Macho & Fan, WRR, 2012a-b)

			psi.clear();
			psi.push_back(psi_ae[0]/powl((thetaL1-theta_r[0])/(_porosityL1->matrix[r][c]-theta_r[0]),bclambda[0]));
			psi.push_back(psi_ae[1]/powl((thetaL2-theta_r[1])/(_porosityL2->matrix[r][c]-theta_r[1]),bclambda[1]));
			psi.push_back(psi_ae[2]/powl((thetaL3-theta_r[2])/(_porosityL3->matrix[r][c]-theta_r[2]),bclambda[2]));
			// Ease function weighting water availability (numerator) against 
			// depth from root to shoot (2/3 plant height + centered layer depth)
			hgt.clear();
			hgt.push_back(d1/2);//0.66*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]);
			hgt.push_back(d1+d2/2);//0.66*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]+d1+d2/2);
			hgt.push_back(d-d3/2);//0.66*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]+d-d3/2);
			cnd.clear();
			// Water potential are here positive
			cnd.push_back(std::max<REAL8>(0.0,fForest->getWiltingPointPsi(s) - psi[0]));
			cnd.push_back(std::max<REAL8>(0.0,fForest->getWiltingPointPsi(s) - psi[1]));
			cnd.push_back(std::max<REAL8>(0.0,fForest->getWiltingPointPsi(s) - psi[2]));
			easy.clear();
			easy.push_back(cnd[0]/hgt[0]);
			easy.push_back(cnd[1]/hgt[1]);
			easy.push_back(cnd[2]/hgt[2]);
			toteasy = easy[0]*d1 + easy[1]*d2 + easy[2]*d3 ;
			maxeasy = *max_element(easy.begin(), easy.end());
			// Fractional contribution
			if(toteasy > RNDOFFERR){
				froot1 = easy[0]*d1/toteasy ; 
				froot2 = easy[1]*d2/toteasy ; 
				froot3 = easy[2]*d3/toteasy ;
			} else {
				froot1 = froot2 = froot3 = 0;
			}
			// Root depth is the whole profile, without assumptions of about RWU
			rootdepth = d;
			// DEBUG
/*			if(froot1*froot2*froot3 > RNDOFFERR){
				cout << " -------------------- " << endl ;
				cout << r << " " << c << endl ;
				cout << fForest->getWiltingPointPsi(s) << endl;
				cout << thetaL1 << " " << thetaL2 << " " << thetaL3 << endl;
				for(int i=0; i < hgt.size(); i++)
					std::cout << psi.at(i) << ' ';
				cout << endl;
				for(int i=0; i < cnd.size(); i++)
					std::cout << cnd.at(i) << ' ';
				cout << endl;
				for(int i=0; i < hgt.size(); i++)
					std::cout << hgt.at(i) << ' ';
				cout << endl;
				for(int i=0; i < hgt.size(); i++)
					std::cout << easy.at(i) << ' ';
				cout << endl;
				cout << froot1 << " " << froot2 << " " << froot3 << endl;
			}*/

			// Keep track of how long the root layer is inactive
			/*if(easy[0] < RNDOFFERR)
				fForest->setInactiveTimeRootL1(s, r, c, fForest->getInactiveTimeRootL1(s, r, c)+dt);
			if(easy[1] < RNDOFFERR)
				fForest->setInactiveTimeRootL2(s, r, c, fForest->getInactiveTimeRootL2(s, r, c)+dt);
			if(easy[2] < RNDOFFERR)
				fForest->setInactiveTimeRootL3(s, r, c, fForest->getInactiveTimeRootL3(s, r, c)+dt);*/

		}

/*	  // Can plants uptake up water from the saturated domain?
	  // If they can't, the available water 
	  if(ctrl.sw_RWUsat == 0){
	  	// "Effective" (unsaturated) water depth in each layer
      dRWU.push_back(d1*(phi[0]-std::max<double>(thetaL1, fc[0]))/(phi[0]-fc[0]));
      dRWU.push_back(d2*(phi[1]-std::max<double>(thetaL2, fc[1]))/(phi[1]-fc[1]));
      dRWU.push_back(d3*(phi[2]-std::max<double>(thetaL3, fc[2]))/(phi[2]-fc[2]));
	  } else {
	  	// Keep geometrical depth
	  	dRWU.push_back(d1);
	  	dRWU.push_back(d2);
	  	dRWU.push_back(d3);
	  }*/

	  // aerodynamic resistance
		ra = CalcAerodynResist(wind, za, 0, 0, z0o, zdo, treeheight,
			fForest->getLAISpecies(s, r, c),
			getCanopyTemp(s)->matrix[r][c],
			atm.getTemperature()->matrix[r][c], ctrl.toggle_ra,
			false);

	  // Canopy interception and throughfall
		fForest->CanopyInterception(atm, ctrl, DelCanStor, D, s, r, c);

	  // Tracking: canopy storage
		if (ctrl.sw_trck and DelCanStor > RNDOFFERR){
			if(ctrl.sw_2H)
				fForest->setd2Hcanopy(s, r, c,
					fForest->getIntercWater(s, r, c) <= RNDOFFERR ? sqrt(-1) :
					trck.InputMix(fForest->getIntercWater(s, r, c) - DelCanStor,
						fForest->getd2Hcanopy(s)->matrix[r][c],
						DelCanStor,
						atm.getd2Hprecip()->matrix[r][c]));

			if(ctrl.sw_18O)
				fForest->setd18Ocanopy(s, r, c,
					fForest->getIntercWater(s, r, c) <= RNDOFFERR ? sqrt(-1) :
					trck.InputMix(fForest->getIntercWater(s, r, c) - DelCanStor,
						fForest->getd18Ocanopy(s)->matrix[r][c],
						DelCanStor,
						atm.getd18Oprecip()->matrix[r][c]));

			if(ctrl.sw_Cl)
				fForest->setcClcanopy(s, r, c,
					fForest->getIntercWater(s, r, c) <= RNDOFFERR ? sqrt(-1) :
					trck.InputMix(fForest->getIntercWater(s, r, c) - DelCanStor,
						fForest->getcClcanopy(s)->matrix[r][c],
						DelCanStor,
						atm.getcClprecip()->matrix[r][c]));

			if(ctrl.sw_Age)
				fForest->setAgecanopy(s, r, c,
					fForest->getIntercWater(s, r, c) <= RNDOFFERR ? sqrt(-1) :
					trck.InputMix(fForest->getIntercWater(s, r, c) - DelCanStor,
						fForest->getAgecanopy(s)->matrix[r][c],
						DelCanStor,0));

		}
	  // -----------------------------------

	  //oBasin->UpdateSnowPack(*oAtmosphere, *oControl);
	  //stringstream stream;
	  //auto t0 = chrono::system_clock::now();

	  // TODO : Implement fractionation in canopy interception in SolveCanopyEnergyBalance
		fForest->SolveCanopyEnergyBalance(*this, atm, ctrl,
			theta_r[0], theta_r[1], theta_r[2],
			froot1, froot2, froot3,
			std::min<REAL8>(d, rootdepth),
					    psi_ae[0], //psi_ae[1], psi_ae[2],
					    bclambda[0], //bclambda[1], bclambda[2],
					    ra, DelCanStor, evap, transp, transpL2, transpL3,
					    LE, H, netR,
					    p, s, r, c);

	  // Canopy evap-related update etc.
		_CanopyStorage->matrix[r][c] += DelCanStor * p;

		_latheat_veg->matrix[r][c] += LE * p ;
		_sensheat_veg->matrix[r][c] += H * p ;
		_netrad_veg->matrix[r][c] += netR * p ;

		if (_CanopyStorage->matrix[r][c] < RNDOFFERR)
			_CanopyStorage->matrix[r][c] = 0.0;

	  evap_f += evap * p; //evaporation at t=t+1
	  // ---------------------------

	  if(ctrl.sw_trck){
	  	if(ctrl.sw_2H)
	  		d2Hcanopy_f += fForest->getd2Hcanopy(s)->matrix[r][c]*p*fForest->getIntercWater(s, r, c);
	  	if(ctrl.sw_18O)
	  		d18Ocanopy_f += fForest->getd18Ocanopy(s)->matrix[r][c]*p*fForest->getIntercWater(s, r, c);
	  	if(ctrl.sw_Cl)
	  		cClcanopy_f += fForest->getcClcanopy(s)->matrix[r][c]*p*fForest->getIntercWater(s, r, c);
	  	if(ctrl.sw_Age)
	  		Agecanopy_f += fForest->getAgecanopy(s)->matrix[r][c]*p*fForest->getIntercWater(s, r, c);
	  }


	  // Tracking (evapI) TODO : fractionation in canopy (does not affect soil)
	  if(ctrl.sw_trck){
	  	if(ctrl.sw_2H){
	  		fForest->setd2HevapI(s, r, c,
	  			evap <= RNDOFFERR ? sqrt(-1) : fForest->getd2Hcanopy(s)->matrix[r][c]);
	  		d2HevapI_f += fForest->getd2HevapI(s)->matrix[r][c] * p * evap ;
	  	}
	  	if(ctrl.sw_18O){
	  		fForest->setd18OevapI(s, r, c,
	  			evap <= RNDOFFERR ? sqrt(-1) : fForest->getd18Ocanopy(s)->matrix[r][c]);
	  		d18OevapI_f += fForest->getd18OevapI(s)->matrix[r][c] * p * evap ;
	  	}
	  	if(ctrl.sw_Age){
	  		fForest->setAgeevapI(s, r, c,
	  			evap <= RNDOFFERR ? sqrt(-1) : fForest->getAgecanopy(s)->matrix[r][c]);
	  		AgeevapI_f += fForest->getAgeevapI(s)->matrix[r][c] * p * evap ;
	  	}
	  }


	  // Transpiration-related update etc.
	  if(ctrl.sw_zPTF or ctrl.sw_dyn_RWU){

	    // In this case the transiration rates have been explicitely calculated
	    // for each layer in SolveCanopyEnergrBalance, and transp is transpL1
	  	transpL1 = transp ;
	    // Sum
	  	transp = transpL1 + transpL2 + transpL3 ;
	  	transp_f += transp * p;

	  	if (transp > 0){
	      pTrp1 = transpL1 / transp ; // ((thetaL1-theta_r[0])*froot1) / theta_available;
	      pTrp2 = transpL2 / transp ; // ((thetaL2-theta_r[1])*froot2) / theta_available;
	      pTrp3 = transpL3 / transp ; // ((thetaL3-theta_r[2])*froot3) / theta_available;
	    }

	  } else {

	  	transp_f += transp * p;

	    // Available water (no profile case)
	  	f1n = std::max<REAL8>(0.0,froot1*(thetaL1-std::max<REAL8>(theta_r[0],fForest->getWiltingPointVWC1(s)->matrix[r][c])));
	  	f2n = std::max<REAL8>(0.0,froot2*(thetaL2-std::max<REAL8>(theta_r[1],fForest->getWiltingPointVWC2(s)->matrix[r][c])));
	  	f3n = std::max<REAL8>(0.0,froot3*(thetaL3-std::max<REAL8>(theta_r[2],fForest->getWiltingPointVWC3(s)->matrix[r][c])));
	    //f1n = (theta-theta_r[0]) * froot1 ;
	    //f2n = (thetaL2-theta_r[1]) * froot2 ;
	  //f3n = (thetaL3-theta_r[2]) * froot3 ;

	  	theta_available = f1n + f2n + f3n ;
	    //theta_available = (theta-theta_r[0]) * froot1 + (thetaL2-theta_r[1]) * froot2 + (thetaL3-theta_r[2]) * froot3;

	    //cout << "theta_a : " << theta_available << ", theta : " << theta <<
	    //  ", thetaL2 : " << thetaL2 << ", thetaL3 : " << thetaL3 << endl;


	    //pTrp1 = (theta-fForest->getWiltingPointVWC1(s)->matrix[r][c])*froot1 / theta_available;
	    //pTrp2 = (thetaL2-fForest->getWiltingPointVWC2(s)->matrix[r][c])*froot2 / theta_available;
	    //pTrp3 = (thetaL3-fForest->getWiltingPointVWC3(s)->matrix[r][c])*froot3 / theta_available;
	  	if(transp > 0 && theta_available > 0) {
	      //pTrp1 = (theta  - theta_r[0])*froot1 / theta_available;
	      //pTrp2 = (thetaL2 - theta_r[1])*froot2 / theta_available;
	      //pTrp3 = (thetaL3 - theta_r[2])*froot3 / theta_available;
	  		pTrp1 = f1n / theta_available ;
	  		pTrp2 = f2n / theta_available ;
	  		pTrp3 = f3n / theta_available ;
	  	}

	  	transpL1 = transp * pTrp1 ;
	  	transpL2 = transp * pTrp2 ;
	  	transpL3 = transp * pTrp3 ;

	  } // end if

	  dth1 = transpL1 * p * dt / d1 ;
	  dth2 = transpL2 * p * dt / d2 ;
	  dth3 = transpL3 * p * dt / d3 ;

	  thetaL1  -= dth1 ; //soil moisture at t=t+1
	  thetaL2 -= dth2 ; //soil moisture at t=t+1
	  thetaL3 -= dth3 ; //soil moisture at t=t+1

	  // Separate layers contributions
	  _FluxTranspiL1->matrix[r][c] += transpL1 * p ; // dth1 * d1;
	  _FluxTranspiL2->matrix[r][c] += transpL2 * p ; //dth2 * d2;
	  _FluxTranspiL3->matrix[r][c] += transpL3 * p ; //dth3 * d3;

	  // Tracking (evapT):
	  if(ctrl.sw_trck){
	    // If two-pore domain activated: weighted contribution using
	    // relative pore volume + transfer-mixing to tightly-bound domain if needed
	  	if(ctrl.sw_TPD){
	      //k_MW = (poros - theta_MW) / (poros - thetar);
	      //k_MW3 = (fc - theta_MW) / (fc - thetar);
	      // Check if the water content in mobile water is limiting,
	      // i.e. as compared to the potential root uptakes: k_MW*(theta_old-theta_new)
	      // Note that here the tightly-bound domain cannot be limiting, since tightly-bound has to be
	      // full to have fast (so at a minimum transpi takes fully from tightly-bound)
	  		if(dth1 > RNDOFFERR){
	  			kMW_L1 = max<double>(0,(_soilmoist1->matrix[r][c] - theta_MW1) /
	  				(_soilmoist1->matrix[r][c] - theta_r[0]));
	  			kTB_L1 = max<double>(0,1 - kMW_L1);
	  		}
	  		if(dth2 > RNDOFFERR) {
	  			kMW_L2 = min<double>(0, (_soilmoist2->matrix[r][c] - theta_MW2) /
	  				(_soilmoist2->matrix[r][c] - theta_r[1]));
	  			kTB_L2 = max<double>(0,1 - kMW_L2);
	  		}
	  		if(ctrl.sw_2H){
	  			fForest->setd2HevapT(s, r, c,
	  				transp <= RNDOFFERR ? sqrt(-1) :
	  				pTrp1*(kTB_L1*trck.getd2H_TB1()->matrix[r][c]+
	  					kMW_L1*trck.getd2H_MW1()->matrix[r][c])+
	  				pTrp2*(kTB_L2*trck.getd2H_TB2()->matrix[r][c]+
	  					kMW_L2*trck.getd2H_MW2()->matrix[r][c])+
	  				pTrp3*trck.getd2Hsoil3()->matrix[r][c]);
	  			if(transp>RNDOFFERR)
	  				d2HevapT_f += fForest->getd2HevapT(s)->matrix[r][c] * p * transp ;
	  		}
	  		if(ctrl.sw_18O){
	  			fForest->setd18OevapT(s, r, c,
	  				transp <= RNDOFFERR ? sqrt(-1) :
	  				pTrp1*(kTB_L1*trck.getd18O_TB1()->matrix[r][c]+
	  					kMW_L1*trck.getd18O_MW1()->matrix[r][c])+
	  				pTrp2*(kTB_L2*trck.getd18O_TB2()->matrix[r][c]+
	  					kMW_L2*trck.getd18O_MW2()->matrix[r][c])+
	  				pTrp3*trck.getd18Osoil3()->matrix[r][c]);
	  			if(transp>RNDOFFERR)
	  				d18OevapT_f += fForest->getd18OevapT(s)->matrix[r][c] * p * transp ;
	  		}
	      ///// TO BE UPDATED ===================================================
	      // Assuming chloride is not taken up by roots -> concentration in soils
	  		if(ctrl.sw_Cl){
	  			if(dth1 > RNDOFFERR)
	  				trck.setcClsoil1(r, c,
	  					trck.getcClsoil1()->matrix[r][c] * (1+ dth1/thetaL1));
	  			if(dth2 > RNDOFFERR)
	  				trck.setcClsoil2(r, c,
	  					trck.getcClsoil2()->matrix[r][c] * (1+ dth2/thetaL2));
	  			if(dth3 > RNDOFFERR)
	  				trck.setcClsoil3(r, c,
	  					trck.getcClsoil3()->matrix[r][c] * (1+ dth3/thetaL3));
	  		}
	      //////////// ===========================================================
	  		if(ctrl.sw_Age){
	  			fForest->setAgeevapT(s, r, c,
	  				transp <= RNDOFFERR ? sqrt(-1) :
	  				pTrp1*(kTB_L1*trck.getAge_TB1()->matrix[r][c]+
	  					kMW_L1*trck.getAge_MW1()->matrix[r][c])+
	  				pTrp2*(kTB_L2*trck.getAge_TB2()->matrix[r][c]+
	  					kMW_L2*trck.getAge_MW2()->matrix[r][c])+
	  				pTrp3*trck.getAgesoil3()->matrix[r][c]);
	  			if(transp>RNDOFFERR)
	  				AgeevapT_f += fForest->getAgeevapT(s)->matrix[r][c] * p * transp ;
	  		}
	      // If uptake from tightly-bound domain, refill from mobile water (potentially emptying
	      // the latter), no change for layer hydro but mixing!
	  		trck.MixingTPD_postET(*this, ctrl, dth1, dth2,
	  			kTB_L1, kTB_L2, kMW_L1, kMW_L2, r, c);


	  	} else {
	      // Else, it assumes total mixing of the water pulled from each soil layer
	  		if(ctrl.sw_2H){
	  			fForest->setd2HevapT(s, r, c,
	  				transp <= RNDOFFERR ? sqrt(-1) :
	  				pTrp1*trck.getd2Hsoil1()->matrix[r][c]+
	  				pTrp2*trck.getd2Hsoil2()->matrix[r][c]+
	  				pTrp3*trck.getd2Hsoil3()->matrix[r][c]);
	  			if(transp>RNDOFFERR)
	  				d2HevapT_f += fForest->getd2HevapT(s)->matrix[r][c] * p * transp ;
	  		}
	  		if(ctrl.sw_18O){
	  			fForest->setd18OevapT(s, r, c,
	  				transp <= RNDOFFERR ? sqrt(-1) :
	  				pTrp1*trck.getd18Osoil1()->matrix[r][c]+
	  				pTrp2*trck.getd18Osoil2()->matrix[r][c]+
	  				pTrp3*trck.getd18Osoil3()->matrix[r][c]);
	  			if(transp>RNDOFFERR)
	  				d18OevapT_f += fForest->getd18OevapT(s)->matrix[r][c] * p * transp ;
	  		}
	      // Assuming chloride is not taken by roots -> concentration in soils
	  		if(ctrl.sw_Cl){
	  			if(dth1 > RNDOFFERR)
	  				trck.setcClsoil1(r, c,
	  					trck.getcClsoil1()->matrix[r][c] * (1+ dth1/thetaL1));
	  			if(dth2 > RNDOFFERR)
	  				trck.setcClsoil2(r, c,
	  					trck.getcClsoil2()->matrix[r][c] * (1+ dth2/thetaL2));
	  			if(dth3 > RNDOFFERR)
	  				trck.setcClsoil3(r, c,
	  					trck.getcClsoil3()->matrix[r][c] * (1+ dth3/thetaL3));
	  		}
	  		if(ctrl.sw_Age){
	  			fForest->setAgeevapT(s, r, c,
	  				transp <= RNDOFFERR ? sqrt(-1) :
	  				pTrp1*trck.getAgesoil1()->matrix[r][c]+
	  				pTrp2*trck.getAgesoil2()->matrix[r][c]+
	  				pTrp3*trck.getAgesoil3()->matrix[r][c]);
	  			if(transp>RNDOFFERR)
	  				AgeevapT_f += fForest->getAgeevapT(s)->matrix[r][c] * p * transp ;
	  		}
	  	}
	  }
	  // Update soil moisture objects
	  _soilmoist1->matrix[r][c] = thetaL1;
	  _soilmoist2->matrix[r][c] = thetaL2;
	  _soilmoist3->matrix[r][c] = thetaL3;

	} // end if bare / veg

	//Tp = atm.getTemperature()->matrix[r][c];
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

	// Total throughfall
	_FluxThroughfall->matrix[r][c] += (rain+snow) * p ;
	// Water tracking
	if(ctrl.sw_trck){
	  // Used later in SolveSurfaceFluxes
		_FluxCnptoSrf->matrix[r][c] += rain * p;
		_FluxCnptoSnow->matrix[r][c] += snow * p;

	  // Mix in surface pool from rain throughfall
		if(rain > RNDOFFERR)
			trck.MixingV_through(atm, *this, ctrl, rain, p, r, c);
	}

	_snow->matrix[r][c] +=  snow * dt * p;
	_ponding->matrix[r][c] += rain * dt * p;

      } //end for over species

      // Cumulative values of layer contribution to transpiration
      _AccTranspiL1->matrix[r][c] += _FluxTranspiL1->matrix[r][c] * dt;
      _AccTranspiL2->matrix[r][c] += _FluxTranspiL2->matrix[r][c] * dt;
      _AccTranspiL3->matrix[r][c] += _FluxTranspiL3->matrix[r][c] * dt;

      // Vegetation-summed values
      _Evaporation->matrix[r][c] = evap_f + transp_f; //total evaporation for the entire cell
      _Transpiration_all->matrix[r][c]  = transp_f ;
      _EvaporationI_all->matrix[r][c] = evap_f ;
      // applies for tracking as well
      // summed evapT 2H, 18O and Age weighted by flux magnitude and cover ONLY over vegetated fraction
      // (otherwise results makes no sense whre bare frac is significant)
      if(ctrl.sw_trck && ctrl.sw_2H){
      	trck.setd2HevapT_sum(r, c, transp_f > RNDOFFERR ? d2HevapT_f / transp_f : sqrt(-1));
      	trck.setd2HevapI_sum(r, c, evap_f > RNDOFFERR ? d2HevapI_f / evap_f : sqrt(-1));
      	trck.setd2Hcanopy_sum(r, c,_CanopyStorage->matrix[r][c] > RNDOFFERR ?
      		d2Hcanopy_f / _CanopyStorage->matrix[r][c] : sqrt(-1));
      }
      if(ctrl.sw_trck && ctrl.sw_18O){
      	trck.setd18OevapT_sum(r, c, transp_f > RNDOFFERR ? d18OevapT_f / transp_f : sqrt(-1));
      	trck.setd18OevapI_sum(r, c, evap_f > RNDOFFERR ? d18OevapI_f / evap_f : sqrt(-1));
      	trck.setd18Ocanopy_sum(r, c, _CanopyStorage->matrix[r][c] > RNDOFFERR ?
      		d18Ocanopy_f / _CanopyStorage->matrix[r][c] : sqrt(-1));
      }
      if(ctrl.sw_trck && ctrl.sw_Cl)
      	trck.setcClcanopy_sum(r, c, _CanopyStorage->matrix[r][c] > RNDOFFERR ?
      		cClcanopy_f / _CanopyStorage->matrix[r][c] : sqrt(-1));
      if(ctrl.sw_trck && ctrl.sw_Age){
      	trck.setAgeevapT_sum(r, c, transp_f > RNDOFFERR ? AgeevapT_f / transp_f : sqrt(-1));
      	trck.setAgeevapI_sum(r, c, evap_f > RNDOFFERR ? AgeevapI_f / evap_f : sqrt(-1));
      	trck.setAgecanopy_sum(r, c, _CanopyStorage->matrix[r][c] > RNDOFFERR ?
      		Agecanopy_f / _CanopyStorage->matrix[r][c] : sqrt(-1));
      }

    }//end for
  }//end omp parallel


  return EXIT_SUCCESS;
}
