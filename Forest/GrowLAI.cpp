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
 *    Marco Maneta
 *******************************************************************************/
/*
 * GrowLAI.cpp
 *
 *  Created on: Jul 1, 2010
 *      Author: Marco.Maneta
 */

#include "Forest.h"

int Forest::GrowLAI(UINT4 spec, UINT4 row, UINT4 col, REAL8 dt, 
	REAL8 T, REAL8 WatUsable, int veg_dyn){

	REAL8 SLA = _species[spec].SLA;
	REAL8 tp_ltf = 0; //leaf turnover factor due to temperature stress
	REAL8 wt_ltf = 0; //leaf turnover factor due to water stress
	REAL8 lai_new, lai_decay, lai_alloc, lai_excess ;

	REAL8 beta1 =  _species[spec].LeafTurnoverColdStressShpParam;
	REAL8 beta2 =  _species[spec].LeafTurnoverWaterStressShpParam;
	REAL8 Tcold = _species[spec].ColdStressTemp;
	REAL8 maxtemprate = _species[spec].MaxLeafTurnoverColdStress;
	REAL8 maxwaterrate = _species[spec].MaxLeafTurnoverWaterStress;

	tp_ltf = Calculate_leaf_turnover_TempStress(maxtemprate, beta1, Tcold, T);
	wt_ltf = Calculate_leaf_turnover_WaterStress(maxwaterrate, beta2, WatUsable);

	lai_decay = (_species[spec].LeafTurnover + tp_ltf + wt_ltf) * dt * \
				_species[spec]._LAI->matrix[row][col] ;
	lai_alloc = _species[spec]._Del_LeafMass->matrix[row][col] * dt * SLA ;

	// Leaf fall cannot result in more than 95% loss of LAI in one go
	if(lai_decay - lai_alloc > 0.95*_species[spec]._LAI->matrix[row][col])
			lai_decay = 0.95*_species[spec]._LAI->matrix[row][col] + lai_alloc ;

	_species[spec]._LeafFall->matrix[row][col] = lai_decay / (SLA*dt) ;

	// Update locally
	lai_new = _species[spec]._LAI->matrix[row][col] + lai_alloc - lai_decay ;
	//	Conversely, limit LAI with parameterized maximum, and "excess alloc"
	// for stem and root redistribution in GrowTree.cpp
	if(lai_new > _species[spec].LAImax) {
		lai_excess = lai_new - _species[spec].LAImax ;
		lai_new = _species[spec].LAImax ;
		_species[spec]._Del_LeafMass->matrix[row][col] -= lai_excess / (SLA*dt) ;
		_species[spec]._Del_StemMass->matrix[row][col] += lai_excess / (2*SLA*dt);
		_species[spec]._Del_RootMass->matrix[row][col] += lai_excess / (2*SLA*dt);
	}

	_species[spec]._LeafMass->matrix[row][col] = lai_new / SLA ;

	// Finally, pdate vegetation state object only in fully dynamic mode,
	// or in "partially"-dynamics mode (i.e. if not evergreen)
	if(veg_dyn == 1 or (veg_dyn == 3 && _species[spec].vegtype != 0)) // -- TEMPORARY TEST (all dynamic except evergreen species)!!
	  _species[spec]._LAI->matrix[row][col] = lai_new ;

	return EXIT_SUCCESS;

}
