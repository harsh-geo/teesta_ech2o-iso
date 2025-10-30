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
#include <numeric>
//#include <chrono>

int Basin::SolveCanopyFluxes(Atmosphere &atm, Control &ctrl, Tracking &trck) {

  UINT4 r, c;
  REAL8 dt = ctrl.dt;
  
  //REAL8 Tp = 0;
  REAL8 maxTp = 0;
  REAL8 minTp = 0;
  REAL8 snow = 0; //amount of snow reaching the ground ms-1
  REAL8 rain = 0;//amount of rain reaching the ground ms-1
  REAL8 snow_rain_thres = 0; //temperature threshold for snow rain transition, degC
  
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
  REAL8 D = 0; // throughfall (amount of water that actually reach the ground)
  REAL8 DelCanStor = 0; //Canopy interception for one species at this time step
  REAL8 C_Intrcp = 0 ; // signature of intercepted water at this time step
  
  //soil parameters
  vector<REAL8> theta_r(3), psi_ae(3), bclambda(3);
  //vector<REAL8> phi(3), fc(3);
  
  // Root fractions
  vector<REAL8> froot(3, 0), fn(3, 0);//1;
  //REAL8 froot2;
  //REAL8 froot3;
  // RWU mode = 0 : "effective" root fraction using 95% rooting depth (rootdepth)
  // e.g. if rootdepth falls in L2 but f3>0, f3n = 0 and f1n and f2n are readjusted
  REAL8 rootdepth;
  //REAL8 f1n ;
  //REAL8 f2n ;
  //REAL8 f3n ;
  REAL8 kr;
  // RWU mode = 1 ; ease function variables
  vector<REAL8> psi(3), cnd(3), hgt(3), easy(3), d_eff(3) ;
  REAL8 toteasy ;//, maxeasy;
  
  // Subsurface layer depths
  vector<REAL8> d(4);
  
  //aerodynamic resistance parameters
  REAL8 za; //height of wind speed measurements
  REAL8 z0o; // roughness length
  REAL8 zdo; //zero plane displacement
  REAL8 wind; //wind speed
  REAL8 treeheight;
  
  vector<REAL8> theta(3, 0);// = 0;
  //REAL8 thetaL2;// = 0;
  //REAL8 thetaL3;// = 0;
  REAL8 theta_available=0; //water available to roots

  vector<REAL8> dth(3, 0), pTrp(3, 0);//, dth[1], dth3;
  //REAL8 pTrp1, pTrp[1], pTrp3;
  
  UINT4 nsp;
  REAL8 p; //fraction of species s
  REAL8 veg_p; //summed fraction of vegetation
  
  //unsigned int j;
  UINT4 s;
  int  thre=0;
  
  // Tracking
  vector<REAL8> fC_evapT, fC_evapI, fC_canopy;
  REAL8 kTB_L1 = 0 ;
  REAL8 kTB_L2 = 0;
  REAL8 kMW_L1 = 0;
  REAL8 kMW_L2 = 0;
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
  	// Two-pore space variables
		if(ctrl.sw_TPD){
	  	theta_MW1 = _moist_MW1->matrix[r][c];
	  	theta_MW2 = _moist_MW2->matrix[r][c];
		}
  }
  
#pragma omp parallel default(none)					\
  private( s, r,c, p,  treeheight, wind, za, z0o, zdo,			\
	   maxTp, minTp, snow, rain, snow_rain_thres, evap,		\
	   transp, transpL1, transpL2, transpL3,			\
	   LE, H, netR, evap_f, transp_f, D, DelCanStor,		\
	   theta, theta_available, ra,		\
	   psi_ae, bclambda,	theta_r,				\
	   psi, cnd, hgt, easy, toteasy,	\
	   rootdepth, kr, \
	   froot, fn, d, d_eff, \
	   pTrp, veg_p,	 \
	   fC_evapT, fC_evapI, fC_canopy, C_Intrcp,			\
	   kTB_L1, kMW_L1, kTB_L2, kMW_L2,				\
	   theta_MW1, theta_MW2, dth)			\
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
      rootdepth = 0;
      
      // for pedotransfer functions in each layer
      theta_r.assign({_theta_rL1->matrix[r][c],
	  _theta_rL2->matrix[r][c],_theta_rL3->matrix[r][c]});
      psi_ae.assign({_psi_aeL1->matrix[r][c],
	  _psi_aeL2->matrix[r][c],_psi_aeL3->matrix[r][c]});
      bclambda.assign({_BClambdaL1->matrix[r][c],
	  _BClambdaL2->matrix[r][c],_BClambdaL3->matrix[r][c]});
      // layer depths
      d.assign({_depth_layer1->matrix[r][c],_depth_layer2->matrix[r][c],
	  _soildepth->matrix[r][c]-_depth_layer1->matrix[r][c]-_depth_layer2->matrix[r][c],
	  _soildepth->matrix[r][c]});
      
      /*
      cout << "[r, c]" << r << " " << c << endl ; 
      cout << "theta_r: " ;
	    for (auto i : theta_r) 
	    	cout << i << " ";
      cout << endl << "psi_ae: " ;
      for (auto i : psi_ae) 
      	cout << i << " ";
      cout << endl << "bclambda: " ;
      for (auto i : bclambda) 
      	cout << i << " ";
      cout << endl << "d: " ;
      for (auto i : d) 
      	cout << i << " ";
      cout << endl ;*/
      
      // Tracking
      if(ctrl.sw_trck){
      	// initialize veg-summed values
				fC_evapI.assign(trck.getNumTracers(), 0) ;
				fC_evapT.assign(trck.getNumTracers(), 0) ;
				fC_canopy.assign(trck.getNumTracers(), 0) ;
	    }
      
      // --- LOOP ON SPECIES --------------------------------------
      for (s = 0; s < nsp; s++) {
	
				p = fForest->getPropSpecies(s, r, c);

				if(r==23 and c==12)
					cout << "[s, p]" << s << " " << p << endl ;
	
	if (p == 0){ // no species -> nan for signatures
	  
	  // if (ctrl.sw_trck){
	  // 	for (unsigned int k = 0; k < trck.getNumTracers(); k++)
	  //   	fForest->setcanopyTracers(s, k, r, c, sqrt(-1));
	  // }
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
	  theta.assign({_soilmoist1->matrix[r][c], _soilmoist2->matrix[r][c],
	    _soilmoist3->matrix[r][c]});
	  
	  // "Baseline" fractional contribution of each layer to RWU
	  
	  if(ctrl.toggle_fRWU == 0){
	    //Based on structural root profile (exponential)
	    
	    // root fraction in each layer for this vegetation type
	    froot.assign({fForest->getRootFrac1(s)->matrix[r][c],
	    	fForest->getRootFrac2(s)->matrix[r][c]});
	    froot.push_back(1-froot[0]-froot[1]);
	    
	    //theta_available = (theta-theta_rL1) * froot1 +
	    //  (thetaL2-theta_rL2) * froot2 + (thetaL3-theta__rL3) * froot3;
	    
	    // root depth is the depth above which are 95% of roots
	    rootdepth = fForest->getRootDepth95(s)->matrix[r][c];
	    //rootdepth = _Zroot95->matrix[r][c];
	    // Effective fractions:
	    // e.g. if rootdepth falls in L2 but f3>0, f3 = 0 and f1 and froot2 are readjusted
	    if(ctrl.sw_zPTF or ctrl.sw_dyn_RWU){
	    	if(rootdepth >= d[3]){
	    		fn = froot ;
	    	} else { //rootdepth within d    
					if(rootdepth > (d[0]+d[1])) {
		  			// L1, L2 and L3 with root water uptake
		  			kr = fForest->getKRoot(s);
		  			fn.assign({froot[0]*(1-expl(-kr*d[3]))/(1-expl(-kr*rootdepth)),
		  				froot[1]*(1-expl(-kr*d[3]))/(1-expl(-kr*rootdepth))});
		  			fn.push_back(1-fn[0]-fn[1]);
		  		} else if(rootdepth > d[0]){
		  			// if L1 and L2 with root water uptake
		  			kr = fForest->getKRoot(s);
		  			fn.push_back(froot[0]*(1-expl(-kr*d[3]))/(1-expl(-kr*rootdepth)));
		  			fn.push_back(1-fn[0]);
		  			fn.push_back(0);
		  		} else
		  			fn.assign({1,0,0});
	      }

	      froot = fn ;
	    }
	    
	  } else if (ctrl.toggle_fRWU == 1) {
	    // Based on a dimensionless “ease function” (e)
	    // for each soil layer (j) using water potential and
	    // depth below the soil surface (Miguez-Macho & Fan, WRR, 2012a-b)
	    // BUT with a (parameterized) maximum uptake depth (using kroot as a depth)
	    rootdepth = fForest->getKRoot(s); // maximum uptake depth
	    // Water potentials (part of numerator) are here positive
	    psi.assign({psi_ae[0]/powl((theta[0]-theta_r[0])/(_porosityL1->matrix[r][c]-theta_r[0]),bclambda[0]),
	    	    psi_ae[1]/powl((theta[1]-theta_r[1])/(_porosityL2->matrix[r][c]-theta_r[1]),bclambda[1]),
	    	    psi_ae[2]/powl((theta[2]-theta_r[2])/(_porosityL3->matrix[r][c]-theta_r[2]),bclambda[2])});
	    cnd.assign({std::max<REAL8>(0.0,fForest->getWiltingPointPsi(s) - psi[0]),
	    	std::max<REAL8>(0.0,fForest->getWiltingPointPsi(s) - psi[1]),
	    	std::max<REAL8>(0.0,fForest->getWiltingPointPsi(s) - psi[2])});
	    // Effective sotrage height
	    d_eff.clear();
	    // Denominator: depth from root to shoot centered layer depth (+ 2/3 plant height ?)	    
	    hgt.clear();
	    if(rootdepth>d[0]){ // is max rooting uptake depth deeper than L1?
	    	hgt.push_back(d[0]/2+0.67*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]);
				d_eff.push_back(d[0]);	
	      if(rootdepth>(d[0]+d[1])){// is max rooting uptake depth deeper than L2?
	      	hgt.push_back(d[0]+d[1]/2+0.67*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]);
	      	d_eff.push_back(d[1]);	
	      	if(rootdepth>d[3]){ // no limitation for max root uptake depth (except for domain bottom)
	    			hgt.push_back(d[3]-d[2]/2+0.67*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]);
	    			d_eff.push_back(d[2]);	
					} else { // limited within L3
						hgt.push_back((rootdepth+d[0]+d[1])/2+0.67*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]);
						d_eff.push_back(rootdepth-d[0]-d[1]);
					}
				} else { // limited within L2
					hgt.push_back((rootdepth+d[0])/2+0.67*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c]);
	      	d_eff.push_back(rootdepth-d[0]);	
	      	hgt.push_back(1); //dummy value
	      	d_eff.push_back(0); 
				} 
			} else { // limiited within L1
				hgt.assign({rootdepth/2+0.67*fForest->getTreeHeightSpeciesMap(s)->matrix[r][c],1,1}); //dummy value
	      d_eff.assign({rootdepth,0,0}); 
			}
	    // Ease function 
	    easy.assign({cnd[0]*d_eff[0]/hgt[0], cnd[1]*d_eff[1]/hgt[1], cnd[2]*d_eff[2]/hgt[2]});
	    toteasy = std::accumulate(easy.begin(), easy.end(), 0);
	    //maxeasy = *max_element(easy.begin(), easy.end());
	    // Fractional contribution
	    if(toteasy > RNDOFFERR){
	     froot.assign({easy[0]/toteasy, easy[1]/toteasy, easy[2]/toteasy}) ;
	    } else {
	      froot.assign(3, 0);
	    }
	    /*
	    cout << "RWUD max = " << rootdepth << endl ;
	    cout << "hgt : " ;
	    for (auto i : hgt) 
	    	cout << i << " ";
      cout << endl << "cnd : " ;
      for (auto i : cnd) 
      	cout << i << " ";
      cout << endl << "easy : " ;
      for (auto i : easy) 
      	cout << i << " ";
      cout << endl << "froot : " ;
      for (auto i : froot) 
      	cout << i << " ";
      cout << endl ;
			*/
	    // Root depth is the whole profile, without assumptions of about RWU
	    //rootdepth = d;
	    // DEBUG
	    /*			
				if(froot1*froot2*froot3 > RNDOFFERR){
				cout << " -------------------- " << endl ;
				cout << r << " " << c << endl ;
				cout << fForest->getWiltingPointPsi(s) << endl;
				cout << thetaL1 << " " << theta[1] << " " << thetaL3 << endl;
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
	    
	  } // end toggle fRWU
	  
	  /*
	  // Can plants uptake up water from the saturated domain?
	  // If they can't, the available water
	  if(ctrl.sw_RWUsat == 0){
	  // "Effective" (unsaturated) water depth in each layer
	  dRWU.push_back(d[0]*(phi[0]-std::max<double>(thetaL1, fc[0]))/(phi[0]-fc[0]));
	  dRWU.push_back(d[1]*(phi[1]-std::max<double>(theta[1], fc[1]))/(phi[1]-fc[1]));
	  dRWU.push_back(d[2]*(phi[2]-std::max<double>(thetaL3, fc[2]))/(phi[2]-fc[2]));
	  } else {
	  // Keep geometrical depth
	  dRWU.push_back(d[0]);
	  dRWU.push_back(d[1]);
	  dRWU.push_back(d[2]);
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
	  if (ctrl.sw_trck && DelCanStor > RNDOFFERR){
	    
	    for (unsigned int k = 0; k < trck.getNumTracers(); k++){
	      
	      if(fForest->getIntercWater(s, r, c) > RNDOFFERR){
		C_Intrcp = 0 ; // default (valid for age & artificial tracers)
		if(trck.getTracerList()[k] == "2H")
		  C_Intrcp = atm.getd2Hprecip()->matrix[r][c];
		if(trck.getTracerList()[k] == "18O")
		  C_Intrcp = atm.getd18Oprecip()->matrix[r][c];
		if(trck.getTracerList()[k] == "Cl")
		  C_Intrcp = atm.getcClprecip()->matrix[r][c];
	      }
	      
	      fForest->setcanopyTracers(s, k, r, c,
					fForest->getIntercWater(s, r, c) <= RNDOFFERR ? sqrt(-1) :
					trck.InputMix(fForest->getIntercWater(s, r, c) - DelCanStor,
						      fForest->getcanopyTracers(s, k)->matrix[r][c],
						      DelCanStor, C_Intrcp)) ;
	      
	    }
	    
	  }
	  // -----------------------------------
	  
	  //oBasin->UpdateSnowPack(*oAtmosphere, *oControl);
	  //stringstream stream;
	  //auto t0 = chrono::system_clock::now();
	  
	  // -----------------------------------
	  // --- Canopy-level enegy balance ----
	  // TODO : Implement fractionation in canopy interception in SolveCanopyEnergyBalance
	  fForest->SolveCanopyEnergyBalance(*this, atm, ctrl,
					    theta_r[0], theta_r[1], theta_r[2],
					    froot[0], froot[1], froot[2],
					    std::min<REAL8>(d[3], rootdepth),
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

	  // Tracking (evapI and canopy storage)
	  // TODO : fractionation in canopy (does not affect soil)
	  //       + evapoconcentration/removal of Cl in canopy
	  if(ctrl.sw_trck){
	  	/*cout << " Transps : " << transp << " " << transpL1 << " " << transpL2 << " " << transpL3 << endl;
	    cout << "fC_canopy : " ;
	    for (auto i : fC_canopy) 
	    	cout << i << " ";
      cout << endl << "fC_evapI : " ;
      for (auto i : fC_evapI) 
      	cout << i << " ";*/
	    for (unsigned int k = 0; k < trck.getNumTracers(); k++){
	      // canopy
	      fC_canopy[k] += fForest->getcanopyTracers(s, k)->matrix[r][c]*p*fForest->getIntercWater(s, r, c);
	      // evaporation of intercepted water
	      fForest->setevapITracers(s, k, r, c,
				       evap <= RNDOFFERR ? sqrt(-1) : fForest->getcanopyTracers(s, k)->matrix[r][c]);
	      fC_evapI[k] += fForest->getevapITracers(s, k)->matrix[r][c] * p * evap ;
	    }
	    
	  } // end sw_trck
	  
	  // Transpiration-related update etc.
	  if(ctrl.sw_zPTF or ctrl.sw_dyn_RWU){
	    
	    // In this case the transiration rates have been explicitely calculated
	    // for each layer in SolveCanopyEnergrBalance, and transp is transpL1
	    transpL1 = transp ;
	    // Sum
	    transp = transpL1 + transpL2 + transpL3 ;
	    transp_f += transp * p;
	    
	    if (transp > 0)
	      pTrp.assign({transpL1 / transp, transpL2 / transp, transpL3 / transp}) ; 
	      // ((thetaL1-theta_r[0])*froot1) / theta_available;
	      // ((thetaL2-theta_r[1])*froot2) / theta_available;
	      // ((thetaL3-theta_r[2])*froot3) / theta_available;
	    
	  } else {
	    
	    transp_f += transp * p;
	    // Available water (no profile case)
	    fn.assign({std::max<REAL8>(0.0,froot[0]*(theta[0]-std::max<REAL8>(theta_r[0],fForest->getWiltingPointVWC1(s)->matrix[r][c]))),
	      std::max<REAL8>(0.0,froot[1]*(theta[1]-std::max<REAL8>(theta_r[1],fForest->getWiltingPointVWC2(s)->matrix[r][c]))),
	      std::max<REAL8>(0.0,froot[2]*(theta[2]-std::max<REAL8>(theta_r[2],fForest->getWiltingPointVWC3(s)->matrix[r][c])))});
	    //f1n = (theta-theta_r[0]) * froot1 ;
	    //f2n = (thetaL2-theta_r[1]) * froot2 ;
	    //f3n = (thetaL3-theta_r[2]) * froot3 ;

	    theta_available =  std::accumulate(fn.begin(), fn.end(), 0);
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
	      pTrp.assign({fn[0]/theta_available, fn[1]/theta_available,
	      	fn[2]/theta_available}) ;
	      //pTrp2 = f2n / theta_available ;
	      //pTrp3 = f3n / theta_available ;
	    }

	    transpL1 = transp * pTrp[0] ;
	    transpL2 = transp * pTrp[1] ;
	    transpL3 = transp * pTrp[2] ;
	    
	  } // end if
	  
	  dth.assign({transpL1 * p * dt / d[0],
	  	transpL2 * p * dt / d[1], transpL3 * p * dt / d[2]}) ;
	  
	  theta[0] -= dth[0] ; //soil moisture at t=t+1
	  theta[1] -= dth[1] ; //soil moisture at t=t+1
	  theta[2] -= dth[2] ; //soil moisture at t=t+1
	  
	  // Separate layers contributions
	  _FluxTranspiL1->matrix[r][c] += transpL1 * p ; // dth1 * d[0];
	  _FluxTranspiL2->matrix[r][c] += transpL2 * p ; //dth[1] * d[1];
	  _FluxTranspiL3->matrix[r][c] += transpL3 * p ; //dth3 * d[2];
	  
	  // Tracking (evapT):
	  if(ctrl.sw_trck){
	    
	    // One-pore case: assumes total mixing of the water pulled from each soil layer
	    if(!ctrl.sw_TPD){
	      
	      for (unsigned int k = 0; k < trck.getNumTracers(); k++){
		
		// if(trck.getTracerList()[k]=="2H")
		// cout << trck.getTracerList()[k] << ": (" << r << " " << c << ") -> "
		// 	<< trck.getsoilTracersL1(k)->matrix[r][c] << " (L1), "
		// 	<< trck.getsoilTracersL2(k)->matrix[r][c] << " (L2), "
		// 	<< trck.getsoilTracersL3(k)->matrix[r][c] << " (L3)" << endl ;
		
		if(trck.getTracerList()[k] != "Cl"){
		  fForest->setevapTTracers(s, k, r, c,
					   transp <= RNDOFFERR ? sqrt(-1) :
					   pTrp[0]*trck.getsoilTracersL1(k)->matrix[r][c]+
					   pTrp[1]*trck.getsoilTracersL2(k)->matrix[r][c]+
					   pTrp[2]*trck.getsoilTracersL3(k)->matrix[r][c]);
		  if(transp>RNDOFFERR)
		    fC_evapT[k] += fForest->getevapTTracers(s, k)->matrix[r][c] * p * transp ;
		} else {
		  // No root Cl root uptake assumed -> soil evapoconcentration
		  if(dth[0] > RNDOFFERR)
		    trck.setsoilTracersL1(k, r, c,
					  trck.getsoilTracersL1(k)->matrix[r][c] * (1+ dth[0]/theta[0]));
		  if(dth[1] > RNDOFFERR)
		    trck.setsoilTracersL2(k, r, c,
					  trck.getsoilTracersL2(k)->matrix[r][c] * (1+ dth[1]/theta[1]));
		  if(dth[2] > RNDOFFERR)
		    trck.setsoilTracersL3(k, r, c,
					  trck.getsoilTracersL3(k)->matrix[r][c] * (1+ dth[2]/theta[2]));
		}
		
	      }
	      
	    } else {
	      
	      // If two-pore domain activated: weighted contribution using
	      // relative pore volume + transfer-mixing to tightly-bound domain if needed
	      
	      //k_MW = (poros - theta_MW) / (poros - thetar);
	      //k_MW3 = (fc - theta_MW) / (fc - thetar);
	      // Check if the water content in mobile water is limiting,
	      // i.e. as compared to the potential root uptakes: k_MW*(theta_old-theta_new)
	      // Note that here the tightly-bound domain cannot be limiting, since tightly-bound has to be
	      // full to have fast (so at a minimum transpi takes fully from tightly-bound)
	      if(dth[0] > RNDOFFERR){
		kMW_L1 = max<double>(0,(_soilmoist1->matrix[r][c] - theta_MW1) /
				     (_soilmoist1->matrix[r][c] - theta_r[0]));
		kTB_L1 = max<double>(0,1 - kMW_L1);
	      }
	      if(dth[1] > RNDOFFERR) {
		kMW_L2 = min<double>(0, (_soilmoist2->matrix[r][c] - theta_MW2) /
				     (_soilmoist2->matrix[r][c] - theta_r[1]));
		kTB_L2 = max<double>(0,1 - kMW_L2);
	      }
	      
	      // Loop on tracers
	      for (unsigned int k = 0; k < trck.getNumTracers(); k++){
		
		if(trck.getTracerList()[k] != "Cl"){
		  fForest->setevapTTracers(s, k, r, c,
					   transp <= RNDOFFERR ? sqrt(-1) :
					   pTrp[0]*(kTB_L1*trck.getsoilTracersTB1(k)->matrix[r][c]+
						  kMW_L1*trck.getsoilTracersMW1(k)->matrix[r][c])+
					   pTrp[1]*(kTB_L2*trck.getsoilTracersTB2(k)->matrix[r][c]+
						  kMW_L2*trck.getsoilTracersMW2(k)->matrix[r][c])+
					   pTrp[2]*trck.getsoilTracersL3(k)->matrix[r][c]);
		  if(transp>RNDOFFERR)
		    fC_evapT[k] += fForest->getevapTTracers(s, k)->matrix[r][c] * p * transp ;
		} else {
		  // === TO BE CORRECTED
		  // No root Cl root uptake assumed -> soil evapoconcentration
		  if(dth[0] > RNDOFFERR){
		    trck.setsoilTracersMW1(k, r, c,
					   trck.getsoilTracersMW1(k)->matrix[r][c] * (1+ dth[0]/theta[0]));
		    trck.setsoilTracersTB1(k, r, c,
					   trck.getsoilTracersTB1(k)->matrix[r][c] * (1+ dth[0]/theta[0]));
		  }
		  if(dth[1] > RNDOFFERR){
		    trck.setsoilTracersMW2(k, r, c,
					   trck.getsoilTracersMW2(k)->matrix[r][c] * (1+ dth[1]/theta[1]));
		    trck.setsoilTracersTB2(k, r, c,
					   trck.getsoilTracersTB2(k)->matrix[r][c] * (1+ dth[1]/theta[1]));
		  }
		  if(dth[2] > RNDOFFERR)
		    trck.setsoilTracersL3(k, r, c,
					  trck.getsoilTracersL3(k)->matrix[r][c] * (1+ dth[2]/theta[2]));
		}
	      }
	      
	      // If uptake from tightly-bound domain, refill from mobile water (potentially emptying
	      // the latter), no change for layer hydro but mixing!
	      trck.MixingTPD_postET(*this, ctrl, dth[0], dth[1],
				    kTB_L1, kTB_L2, kMW_L1, kMW_L2, r, c);
	      
	    } // end sw_TPD
	  } // end sw_trck
	  
	  // Update soil moisture objects
	  _soilmoist1->matrix[r][c] = theta[0];
	  _soilmoist2->matrix[r][c] = theta[1];
	  _soilmoist3->matrix[r][c] = theta[2];
	  
	} // end if bare / veg
	
	// --- Rain / snow partitioning
	//Tp = atm.getTemperature()->matrix[r][c];
	maxTp = atm.getMaxTemperature()->matrix[r][c];
	minTp = atm.getMinTemperature()->matrix[r][c];
	snow_rain_thres = atm.getSnowRainTempThreshold()->matrix[r][c];
	
	if(maxTp <= snow_rain_thres){
	  snow = D;
	  rain = 0;
	}	else if(minTp > snow_rain_thres){
	  rain = D;
	  snow = 0;
	}	else{
	  snow = D * max<REAL8>(0.0, (snow_rain_thres - minTp) /(maxTp - minTp));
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
	
      } //end loop over species
      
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
      if(ctrl.sw_trck){
	// Loop on tracers
	for (unsigned int k = 0; k < trck.getNumTracers(); k++){
	  trck.setevapTTracers_sum(k, r, c,
				   transp_f > RNDOFFERR ? fC_evapT[k] / transp_f : sqrt(-1));
	  trck.setevapITracers_sum(k, r, c,
				   evap_f > RNDOFFERR ? fC_evapI[k] / evap_f : sqrt(-1));
	  trck.setcanopyTracers_sum(k, r, c,
				    _CanopyStorage->matrix[r][c] > RNDOFFERR ?
				    fC_canopy[k] / _CanopyStorage->matrix[r][c] : sqrt(-1));
      	}
      }
      
    } //end loop on grid vectCells
  }//end omp parallel
  
  return EXIT_SUCCESS;
}
