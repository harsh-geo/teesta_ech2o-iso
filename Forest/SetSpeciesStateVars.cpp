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
* SetGroveProportions.cpp
*
*  Created on: Jun 17, 2010
*      Author: marco
*/

#include "Forest.h"

int Forest::SetStateVarsTabs(Basin &bas, Control &ctrl){

	int r, c, id = -1;
	REAL8 frac = 0;
	REAL8 stemdens = 0;
	REAL8 lai = 0;
	REAL8 age = 0;
	REAL8 basal = 0;
	REAL8 height = 0;
	REAL8 roots = 0;
	REAL8 stems = 0;
	REAL8 leaves = 0;
	REAL8 D, gamma, phi;

	grid *tableFrac = new grid(ctrl.path_BasinFolder + ctrl.fn_proptable, "table");
	grid *tableStemDens = new grid(ctrl.path_BasinFolder + ctrl.fn_StemDenstable, "table");
	grid *tableLAI = new grid(ctrl.path_BasinFolder + ctrl.fn_LAItable, "table");
	grid *tableAGE = new grid(ctrl.path_BasinFolder + ctrl.fn_AGEtable, "table");
	grid *tableBasalArea = new grid(ctrl.path_BasinFolder + ctrl.fn_BasalAreatable, "table");
	grid *tableHeight = new grid(ctrl.path_BasinFolder + ctrl.fn_Heighttable, "table");
	grid *tableRootDens = new grid(ctrl.path_BasinFolder + ctrl.fn_RootMasstable, "table");

	if(_Nsp < tableFrac->c ){ //works because the table has one extra column with species ID and NSP is +1 because of bare soil
		cout << "ERROR: number of species in config.ini (" << _Nsp <<
		") less than species in table " << ctrl.fn_proptable <<
		" (" << tableFrac->c << ")" << endl;
		throw(EXIT_FAILURE);
	}
	if(_Nsp > tableFrac->c){
		cout << "ERROR: number of species in config.ini (" << _Nsp <<
		") larger than species provided in table " << ctrl.fn_proptable <<
		" (" << tableFrac->c << ")" << endl;
		throw(EXIT_FAILURE);
	}

	for(UINT4 i = 0; i < tableFrac->r; i++)
	{
		for(UINT4 j = 0; j < tableFrac->c; j++)
		{

			if (j == 0)
			{
				id = (int)tableFrac->matrix[i][j];
				continue;
			}
			else{
				frac = tableFrac->matrix[i][j];
				lai =  tableLAI->matrix[i][j];
				basal = tableBasalArea->matrix[i][j];
				age = tableAGE->matrix[i][j];
				height = tableHeight->matrix[i][j];
				stemdens = tableStemDens->matrix[i][j];
				roots = tableRootDens->matrix[i][j];
			}
			for (unsigned int k = 0; k < _vSortedGrid.cells.size() ; k++)
			{
				r = _vSortedGrid.cells[k].row;
				c = _vSortedGrid.cells[k].col;

				if(_patches->matrix[r][c] == id){
					_species[j-1]._fraction->matrix[r][c] = frac;

        			if(ctrl.toggle_veg_dyn!=2){
						// If veg_dyn = 2, LAI has already been intialized
						_species[j-1]._LAI->matrix[r][c] = lai;
					}
					//needed to initialize green and total lai of grass
					if(_species[j-1].vegtype==1)
						_species[j-1]._grassLAI_g->matrix[r][c] = _species[j-1]._LAI->matrix[r][c];
				
					_species[j-1]._AGE->matrix[r][c] = age;
					_species[j-1]._BasalArea->matrix[r][c] = basal;
					_species[j-1]._Height->matrix[r][c] = height;
					_species[j-1]._StemDensity->matrix[r][c] = stemdens;

					// Initial root mass (gC m-2)
					_species[j-1]._RootMass->matrix[r][c] = roots;
					// Initial stem biomass
					if(_species[j-1].vegtype !=1 ){
						D = 2 * powl(height / PI, 0.5);
						gamma = _species[j-1].WoodDensity;
						phi = _species[j-1].TreeShapePar;
						// From Bossel et al., 1986 (TreeDyn3) * stem density
						_species[j-1]._StemMass->matrix[r][c] = \
										gamma * PI * 0.25 * phi * D * D * height * stemdens;
					}
					// Initial leaf biomass: 
					_species[j-1]._LeafMass->matrix[r][c] = \
								_species[j-1]._LAI->matrix[r][c] / _species[j-1].SLA ;

				}

			}

			// needed to initialize green and total lai of grass
			if(_species[j-1].vegtype==1)
				*_species[j-1]._grassLAI_g = *_species[j-1]._LAI;

		}
	}

	// Further loop on cells and species-1 :
	// -> calculate percentage of bare soil
	// -> calculate vegetation summed biomass

	for (UINT4 k = 0; k < _vSortedGrid.cells.size() ; k++)
	{
		r = _vSortedGrid.cells[k].row;
		c = _vSortedGrid.cells[k].col;

		// // Initialize to zeros
		roots = 0;
		stems = 0;
		leaves = 0;
		// bas.setRootMass_all(r, c, root_mass);
		// bas.setStemMass_all(r, c, stem_mass);
		// bas.setLeafMass_all(r, c, leaf_mass);

		_species[_Nsp-1]._fraction->matrix[r][c] = 1;

		// cout << r << ", " << c << ": [" ;

		// cout << bas.getRootMass_all()->matrix[r][c] << "," ;
		// cout << bas.getStemMass_all()->matrix[r][c] << "," ;
		// cout << bas.getLeafMass_all()->matrix[r][c] << "," ;
		for(UINT4 j = 0; j < tableFrac->c - 1; j++) {
			//cout << _species[j]._Height->matrix[r][c] << "," ;
			roots += _species[j]._RootMass->matrix[r][c]*_species[j]._fraction->matrix[r][c] ;
			stems += _species[j]._StemMass->matrix[r][c]*_species[j]._fraction->matrix[r][c] ;
			leaves += _species[j]._LeafMass->matrix[r][c]*_species[j]._fraction->matrix[r][c] ;
			// Bare soil fraction: substract species fractions
			_species[_Nsp-1]._fraction->matrix[r][c] -= _species[j]._fraction->matrix[r][c];

		}
		// bas.setRootMass_all(r, c, roots);
		// bas.setStemMass_all(r, c, stems);
		// bas.setLeafMass_all(r, c, leaves);
		// cout << bas.getRootMass_all()->matrix[r][c] << "," ;
		// cout << bas.getStemMass_all()->matrix[r][c] << "," ;
		// cout << bas.getLeafMass_all()->matrix[r][c] << "," ;
	 	// cout << _species[_Nsp-1]._fraction->matrix[r][c] << "]" << endl;

		if(_species[_Nsp-1]._fraction->matrix[r][c] < 0){
			cerr << "Proportion of species is larger than 1 in cell row: " << r << " col: " << c << endl;
			exit(EXIT_FAILURE);

		}

	}
	if (tableFrac)
	delete tableFrac;
	if (tableStemDens)
	delete tableStemDens;
	if (tableLAI)
	delete tableLAI;
	if (tableAGE)
	delete tableAGE;
	if (tableBasalArea)
	delete tableBasalArea;
	if (tableHeight)
	delete tableHeight;
	if (tableRootDens)
	delete tableRootDens;

	return EXIT_SUCCESS;
}
