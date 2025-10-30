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
* CalculateGPP.cpp
*
*  Created on: Jun 20, 2010
*      Author: marco
*/

#include "Forest.h"

int Forest::GrowForest(Basin &bas, const Atmosphere &atm, const Control &ctrl) {

  UINT4 r, c;
  REAL8 dt;
  REAL8 alpha = 0; //canopy quantum efficiency (gC J-1)
  REAL8 wue = 0; //canopy water use efficiency (gC m-1)
  REAL8 par = 0; // photosynthetically activate radiation (J)
  //REAL8 lai = 0;
  REAL8 forestAge = 0;
  REAL8 airTemp, optTemp, maxTemp, minTemp;
  REAL8 Wc, Wp, UsableTheta, Wr, gsmax;
  REAL8 fa, ft, fw;
  //REAL8 theta_wp;
  REAL8 theta_wp1, theta_wp2, theta_wp3;
  REAL8 fc1, fc2, fc3;
  REAL8 theta, theta2, theta3;
  REAL8 froot1, froot2, froot3;
  REAL8 E, lai, BeerK ;
  // summed quantities over species fractions
  REAL8 gpp ;
  REAL8 npp ;
  REAL8 root_alloc ;
  REAL8 stem_alloc ;
  REAL8 leaf_alloc ;
  REAL8 root_mass ;
  REAL8 stem_mass ;
  REAL8 leaf_mass ;
  REAL8 root_decay ;
  REAL8 leaf_fall ;

  unsigned int j;

  dt = ctrl.dt;

  #pragma omp parallel default(none)				\
  private(j, r, c, alpha, wue, par, E, lai, forestAge,			\
    airTemp, optTemp, maxTemp, minTemp, Wc, Wp, gsmax,		\
    UsableTheta, Wr, fa, ft ,fw, fc1, fc2, fc3, BeerK,		\
    theta_wp1, theta_wp2, theta_wp3, theta, theta2, theta3, \
    froot1, froot2, froot3,	\
    gpp, npp, root_alloc, stem_alloc, leaf_alloc, \
    root_mass, stem_mass, leaf_mass, root_decay, leaf_fall) \
  shared(bas, atm, ctrl, dt, cout)

  {

  #pragma omp for nowait

      for (unsigned int k = 0; k < _vSortedGrid.cells.size(); k++) {

        r = _vSortedGrid.cells[k].row;
        c = _vSortedGrid.cells[k].col;

        gpp = 0 ;
        npp = 0 ;
        root_alloc = 0 ;
        stem_alloc = 0 ;
        leaf_alloc = 0 ;
        root_mass = 0 ;
        stem_mass = 0 ;
        leaf_mass = 0 ;
        root_decay = 0 ;
        leaf_fall = 0 ;

        for (j = 0; j < _Nsp - 1; j++) {
          // grow forest up to Nsp -1 because Nsp is bare soil

          if (_species[j]._fraction->matrix[r][c] < RNDOFFERR)
            //if there are no trees of teh species there is nothign to grow
            continue;

          alpha = _species[j].alpha; //Canopy quantum efficiency  (gC J-1)
          wue = _species[j].beta; //canopy water use efficiency (gC m-1)
          par = atm.getIncomingShortWave()->matrix[r][c] * dt * 0.47; //dt to convert watts to joules. Assume 47% of incoming solar radiation is par
          E = _species[j]._Transpiration->matrix[r][c] * dt; //total amount of transpiration for the time period (m)
          lai = _species[j]._LAI->matrix[r][c];
          forestAge = _species[j]._AGE->matrix[r][c];
          airTemp = atm.getTemperature()->matrix[r][c];
          optTemp = _species[j].TempOpt;
          maxTemp = _species[j].TempMax;
          minTemp = _species[j].TempMin;
          Wc = bas.getParamWc()->matrix[r][c];
          Wp = bas.getParamWp()->matrix[r][c];
          gsmax = _species[j].gsmax;
          //theta_wp = _species[j].WiltingPoint;
          theta_wp1 = getWiltingPointVWC1(j)->matrix[r][c];
          theta_wp2 = getWiltingPointVWC2(j)->matrix[r][c];
          theta_wp3 = getWiltingPointVWC3(j)->matrix[r][c];

          theta = bas.getSoilMoist1()->matrix[r][c]; // moisture in soil L1 at time t
          theta2 = bas.getSoilMoist2()->matrix[r][c];
          theta3 = bas.getSoilMoist3()->matrix[r][c];
          froot1 = _species[j]._rootfrac1->matrix[r][c];
          froot2 = _species[j]._rootfrac2->matrix[r][c];
          froot3 = 1-froot1-froot2;

          //psi_ae = bas.getPsiAE()->matrix[r][c];
          BeerK = _species[j].KBeers;

          fc1 = bas.getFieldCapacityL1()->matrix[r][c];
          fc2 = bas.getFieldCapacityL2()->matrix[r][c];
          fc3 = bas.getFieldCapacityL3()->matrix[r][c];

          UsableTheta = max<REAL8>(0,min<REAL8>(1,(theta-theta_wp1)/(fc1-theta_wp1)))*froot1 +
          max<REAL8>(0,min<REAL8>(1,(theta2-theta_wp2)/(fc2-theta_wp2)))*froot2 +
          max<REAL8>(0,min<REAL8>(1,(theta3-theta_wp3)/(fc3-theta_wp3)))*froot3;

          //      if (UsableTheta > bas.getFieldCapacity()->matrix[r][c])
          //UsableTheta = 1;

          Wr = /*_species[j]._fraction->matrix[r][c] **/UsableTheta;
          //TODO: URGENT: improve competition for water. no competition now*/

          fa = Calculate_fa(_species[j].MaxAge, forestAge);
          ft = Calculate_ft(airTemp, maxTemp, minTemp, optTemp);

          fw = Calculate_fw(_species[j]._CanopyConductance->matrix[r][c],
            gsmax, Wr, Wc, Wp);

          _species[j]._GPP->matrix[r][c] = sqrtl(alpha * par * wue * E) * fa* ft / dt ; // * fw;
          _species[j]._NPP->matrix[r][c] = _species[j]._GPP->matrix[r][c] * _species[j].GPP2NPP;

          if (_species[j].vegtype == 2){
            // CTEM model uses light control on allocation rather than temperature
            ft = expl(-BeerK * lai) ;
            fw = Wr;//1 / (1 + powl(psi_ae/_species[j].lwp_d, _species[j].lwp_c));
          }

          // Dynamic allocation:
          // calculated in all cases, but only used if veg_dyn = 1
	  // (or veg_dyn == 3 and vegtype != 0)
          if(_species[j].vegtype == 1)
            GrowGrass(j, r, c, dt, ctrl.toggle_veg_dyn);
          else
            GrowTrees(j, r, c, dt, fa, ft, fw,
              atm.getMinTemperature()->matrix[r][c], UsableTheta,
              ctrl.toggle_veg_dyn);

          // Vegetation-summed values
          gpp += _species[j]._fraction->matrix[r][c]*_species[j]._GPP->matrix[r][c];
          npp += _species[j]._fraction->matrix[r][c]*_species[j]._NPP->matrix[r][c];
          root_mass += _species[j]._fraction->matrix[r][c]*_species[j]._RootMass->matrix[r][c];
          stem_mass += _species[j]._fraction->matrix[r][c]*_species[j]._StemMass->matrix[r][c];
          leaf_mass += _species[j]._fraction->matrix[r][c]*_species[j]._LeafMass->matrix[r][c];
          root_alloc += _species[j]._fraction->matrix[r][c]*_species[j]._Del_RootMass->matrix[r][c];
          stem_alloc += _species[j]._fraction->matrix[r][c]*_species[j]._Del_StemMass->matrix[r][c];
          leaf_alloc += _species[j]._fraction->matrix[r][c]*_species[j]._Del_LeafMass->matrix[r][c];
          root_decay += _species[j]._fraction->matrix[r][c]*_species[j]._RootDecay->matrix[r][c];
          leaf_fall += _species[j]._fraction->matrix[r][c]*_species[j]._LeafFall->matrix[r][c];


        } // end loop on Species
        // if(npp > RNDOFFERR)
        //         cout << (root_alloc+stem_alloc+leaf_alloc)/npp << endl ;
        bas.setGPP_all(r, c, gpp);
        bas.setNPP_all(r, c, npp);
        bas.setRootAlloc_all(r, c, root_alloc);
        bas.setStemAlloc_all(r, c, stem_alloc) ;
        bas.setLeafAlloc_all(r, c, leaf_alloc);
        bas.setRootMass_all(r, c, root_mass);
        bas.setStemMass_all(r, c, stem_mass);
        bas.setLeafMass_all(r, c, leaf_mass);
        bas.setRootDecay_all(r, c, root_decay);
        bas.setLeafFall_all(r, c, leaf_fall);

      } // end loop on cells
    }//end omp parallel

    return EXIT_SUCCESS;
  }
