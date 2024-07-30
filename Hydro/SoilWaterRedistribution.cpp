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
 * SoilWaterRedistribution.cpp
 *
 *  Created on: Jul 22, 2015
 *      Author: marco
 */

#define ARMA_NO_DEBUG //disables armadillo bound checks for speed optimization
//#include <armadillo>
#include"Basin.h"

//using namespace arma;

void Basin::SoilWaterRedistribution(Control &ctrl, const double &F, double &theta1,
				    double &theta2, double &theta3, double &pond,
				    double &gw1, double &gw2, double &gw3, double &leak,  double dt,
				    int r, int c) {

	double theta_r1 = _theta_rL1->matrix[r][c];
	double theta_r2 = _theta_rL2->matrix[r][c];
	double theta_r3 = _theta_rL3->matrix[r][c];
	double thetafc1 = _fieldcapL1->matrix[r][c];
	double thetafc2 = _fieldcapL2->matrix[r][c];
	double thetafc3 = _fieldcapL3->matrix[r][c];
	double poros1 = _porosityL1->matrix[r][c];
	double poros2 = _porosityL2->matrix[r][c];
	double poros3 = _porosityL3->matrix[r][c];
	double Ks1 = _KsatL1->matrix[r][c] * _KvKsL1->matrix[r][c];
	double Ks2 = _KsatL2->matrix[r][c] * _KvKsL2->matrix[r][c];
	double Ks3 = _KsatL3->matrix[r][c] * _KvKsL3->matrix[r][c];
	double fLeak = _bedrock_leak->matrix[r][c];

	//depth of soil layers
	double depth = _soildepth->matrix[r][c];
	double d1 = _depth_layer1->matrix[r][c];
	double d2 = _depth_layer2->matrix[r][c];
	double d3 = depth - d1 - d2;

	//double  x[3] = {};

	double V1 = theta1*d1;
	double V2 = theta2*d2;
	double V3 = theta3*d3;
	double V1_n, V2_n, V3_n;
	
	//x[0] = L1;
	//x[1] = L2;
	//x[2] = L3;

	double a1 = dt*Ks1/(poros1-theta_r1);
	double a2 = dt*Ks2/(poros2-theta_r2);
	double a3 = dt*Ks3*fLeak/(poros3-theta_r3);

	// for Ks-lim case
	double h1 = dt*Ks1 ;
	double h2 = dt*Ks2 ;
	double h3 = dt*Ks3*fLeak ;
	double theta1_n, theta2_n, theta3_n ;

	double exc1 = 0;
	double drg1 = 0;
	double drg2 = 0;
	double drg3 = 0;

	// == Gravitational drainage -------------------------------------------------

	// -- First layer + updating the layer below
	if(V1/d1 > thetafc1){
		if(ctrl.sw_vertlim and h1 < d1){
			// in this case, the formula "simplifies"
			// (Ks disappears here but appears when updating V1, through h1)
			theta1_n = std::max<double>(thetafc1,
				((poros1-theta_r1)*theta1+theta_r1)/(poros1-theta_r1+1));
	    	V1_n = V1 + (theta1_n-theta1)*h1 ; 
		} else {
			V1_n =( V1 + a1* theta_r1) / (1 + a1/d1);
	  		//check if too much drainage
	  		if(V1_n/d1 < thetafc1)
	    		V1_n = thetafc1 * d1;		
		}
	  
	  	drg1 = V1 - V1_n;
	  	V2 += drg1;
	  	V2_n = V2;
	}

	// -- Second layer + updating the layer below
	if(V2/d2 > thetafc2){
		if(ctrl.sw_vertlim and h2 < d2){
			// in this case, the formula "simplifies"
			// (Ks disappears here but appears when updating V2, through h2)
			theta2_n = std::max<double>(thetafc2,
				((poros2-theta_r2)*theta2+theta_r2)/(poros2-theta_r2+1));
	    	V2_n = V2 + (theta2_n-theta2)*h2 ; 
		} else {
	  		V2_n =(V2 + a2* theta_r2) / (1 + a2/d2);
	  		//check if too much drainage
	  		if(V2_n/d2 < thetafc2)
	    		V2_n = thetafc2 * d2;
	    }

	  	drg2 = V2 - V2_n;
	  	V3 += drg2;
	  	V3_n = V3;
	}

	// -- Third layer
	if(V3/d3 > thetafc3){
		if(ctrl.sw_vertlim and h3 < d3){
			// in this case, the formula "simplifies"
			// (Ks disappears here but appears when updating V3, through h3)
			theta3_n = std::max<double>(thetafc3,
				((poros3-theta_r3)*theta3+theta_r3)/(poros3-theta_r3+1));
	    	V3_n = V3 + (theta3_n-theta3)*h3 ; 
		} else {
	  		V3_n = (V3 + a3* theta_r3) / (1 + a3/d3);
	  		//check if too much drainage
	  		if(V3_n/d3 < thetafc3)
	    		V3_n = thetafc3 * d3;
	    }

	  	drg3 = V3 - V3_n;
	}


	theta1 = V1_n/d1;
	theta2 = V2_n/d2;
	theta3 = V3_n/d3;

	// -- Check if it creates over-filling -> cascading adjustment

	// -- L3
	if(theta3 > poros3){
	  drg2 -= (theta3 - poros3) * d3;
	  theta2 += (theta3 - poros3) * d3/d2;
	  theta3 = poros3;
	}
	// -- L2
	if(theta2>poros2){
	  drg1 -= (theta2 - poros2) * d2;
	  theta1 += (theta2 - poros2) * d2/d1;
	  theta2 = poros2;
	}
	// -- L1
	if(theta1>poros1){
	  exc1 = (theta1 - poros1) * d1;
	  pond += exc1;
	  theta1 = poros1;
	}

	// Internal  fluxes
	if(exc1 > RNDOFFERR){
	  _FluxInfilt->matrix[r][c] = max<REAL8>(0.0, _FluxInfilt->matrix[r][c] - exc1/dt);
	  if(ctrl.sw_trck)
	    _FluxSrftoL1->matrix[r][c] = max<REAL8>(0.0, _FluxSrftoL1->matrix[r][c] - exc1/dt);
	}
	if(drg1 > RNDOFFERR){
	  _FluxPercolL2->matrix[r][c] += drg1 /dt ;
	  if(ctrl.sw_trck)
	    _FluxL1toL2->matrix[r][c] += drg1 / dt ;
	}
	if(drg2 > RNDOFFERR){
	  _FluxPercolL3->matrix[r][c] += drg2 / dt ;
	  if(ctrl.sw_trck)
	    _FluxL2toL3->matrix[r][c] += drg2 / dt ;
	}

	// -- Bedrock leakage
	leak = std::max<double>(0, drg3/dt);

	// -- Added gravitational water
	// (matrices are updated in SolveSurfaceFluxes.cpp)
	_FluxRecharge->matrix[r][c] += \
	(std::max<double>(0,	max<double>(0,(theta1-thetafc1)*d1)-gw1)+
	std::max<double>(0,	max<double>(0,(theta2-thetafc2)*d2)-gw2)+
	std::max<double>(0,	max<double>(0,(theta3-thetafc3)*d3)-gw3))/dt;

	gw1 = max<double>(0,(theta1 - thetafc1) * d1);
	gw2 = max<double>(0,(theta2 - thetafc2) * d2);
	gw3 = max<double>(0,(theta3 - thetafc3) * d3);
}
