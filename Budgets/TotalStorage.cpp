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
 * TotalStorage.cpp
 *
 *  Created on: Mar 18, 2010
 *      Author: Marco Maneta
 */

#include "Budget.h"

void Budget::TotalStorage( const grid *Canopy,
			   const grid *Snow,
			   const grid *Ponding,
			   const grid *Channel,
			   //const grid *Vadose,
			   const grid *SoilL1,
			   const grid *SoilL2,
			   const grid *SoilL3,
			   //const grid *GravWater,
			   const grid *GrndWater,
			   const grid *ProotzoneL1,
			   const grid *ProotzoneL2,
			   const grid *ProotzoneL3,
			   const Basin *b)
{
  canopy = AccountStorages(Canopy, b);
  snowpack = AccountStorages(Snow, b);
  ponding = AccountStorages(Ponding, b);
  channel = AccountStorages(Channel, b);
  //vadose = AccountStorages(Vadose, b);
  soilL1 = AccountStorages(SoilL1, b);
  soilL2 = AccountStorages(SoilL2, b);
  soilL3 = AccountStorages(SoilL3, b);
  //gravwater = AccountStorages(GravWater, b);
  grndwater = AccountStorages(GrndWater, b);
  vadose = soilL1 + soilL2 + soilL3 ;//+ grndwater;
  // Root zone storage: sums contributions of respective layers.
  // These fractions do not represent root fraction, but pondered average
  // of 0 and 1 between species fractions
  rootzone = AccountStorages(SoilL1, ProotzoneL1, b) +
    AccountStorages(SoilL2, ProotzoneL2, b) +
    AccountStorages(SoilL3, ProotzoneL3, b) ;
}


void Budget::TotalStorage_tracers(UINT4 n,
	const grid *Canopy, const grid *C_Canopy,
			       const grid *Snow, const grid *C_Snow,
			       const grid *Ponding, const grid *C_Ponding,
			       const grid *Channel, const grid *C_Channel,
			       const grid *SoilL1, const grid *C_SoilL1,
			       const grid *ProotzoneL1,
			       const grid *SoilL2, const grid *C_SoilL2,
			       const grid *ProotzoneL2,
			       const grid *SoilL3, const grid *C_SoilL3,
			       const grid *ProotzoneL3,
			       const grid *GWater, const grid *C_GWater,
			       const Basin *b)//, const Control *ctrl)
{
  //cout << d2HTot << " "<< d2HsoilL1 << " " << d2HsoilL2 << " " <<
	// d2HsoilL3 << " " << d2Hgrndwater << endl;
  //cout << d2Hcanopy << " "<< d2Hsnowpack << " " << d2Hponding <<
	// " " << d2Hchannel << endl;

  canopy_trc[n] = AccountTrckStorages(Canopy, C_Canopy, b);
	snowpack_trc[n] = AccountTrckStorages(Snow, C_Snow, b);
  ponding_trc[n] = AccountTrckStorages(Ponding, C_Ponding, b);
  channel_trc[n] = AccountTrckStorages(Channel, C_Channel, b);
  soilL1_trc[n] = AccountTrckStorages(SoilL1, C_SoilL1, b);
  soilL2_trc[n] = AccountTrckStorages(SoilL2, C_SoilL2, b);
  soilL3_trc[n] = AccountTrckStorages(SoilL3, C_SoilL3, b);
  grndwater_trc[n] = AccountTrckStorages(GWater, C_GWater, b);

  // For BasinCSummary.txt
  //cout << d2Hsnowpack << endl;
  Ccanopy[n] = AccountTrckStorages2(Canopy, C_Canopy, b);
  Csnowpack[n] = AccountTrckStorages2(Snow, C_Snow, b);
  Cponding[n] = AccountTrckStorages2(Ponding, C_Ponding, b);
  Cchannel[n] = AccountTrckStorages2(Channel, C_Channel, b);
  CsoilL1[n] = AccountTrckStorages2(SoilL1, C_SoilL1, b);
  CsoilL2[n] = AccountTrckStorages2(SoilL2, C_SoilL2, b);
  CsoilL3[n] = AccountTrckStorages2(SoilL3, C_SoilL3, b);
  Cgrndwater[n] = AccountTrckStorages2(GWater, C_GWater, b);
  //cout << d2Hsnowpack << endl;
  Cvadose[n] = AccountTrckVadose(SoilL1, C_SoilL1,
				SoilL2, C_SoilL2,
				SoilL3, C_SoilL3,
				//GWater, GWater_d2H,
				b);

  Crootzone[n] = AccountTrckRootZone(SoilL1, C_SoilL1, ProotzoneL1,
				    SoilL2, C_SoilL2, ProotzoneL2,
				    SoilL3, C_SoilL3, ProotzoneL3,
				    //GWater, GWater_d2H,
				    b);

  Ctot[n] = AccountTrckDomain(Canopy, C_Canopy,
			     Snow, C_Snow,
			     Ponding, C_Ponding,
					 Channel, C_Channel,
			     SoilL1, C_SoilL1,
			     SoilL2, C_SoilL2,
			     SoilL3, C_SoilL3,
			     //GWater, GWater_d2H,
			     b);

  //cout << d2HTot << " "<< d2HsoilL1 << " " << d2HsoilL2 << " " <<
	// d2HsoilL3 << " " << d2Hgrndwater << endl;
  //cout << d2Hcanopy << " "<< d2Hsnowpack << " " << d2Hponding << " " <<
	// d2Hchannel << endl;

}
