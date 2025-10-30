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
* CalcInitialVegetationState.cpp
*
*  Created on: Feb 2nd, 2022
*      Author: Sylvain Kuppel
*/

#include "Basin.h"


int Basin::CalcInitialVegetationState(){

  UINT4 r, c;
  UINT4 s, nsp;
  REAL8 roots, stems, leaves;
  REAL8 p = 0;

  nsp = fForest->getNumSpecies();

  #pragma omp parallel default(none)		\
  private(s,r,c,roots,stems,leaves,p)	\
  shared(nsp)
  {
    #pragma omp for nowait

    for (UINT4 j = 0; j < _vSortedGrid.cells.size(); j++)
    {
      r = _vSortedGrid.cells[j].row;
      c = _vSortedGrid.cells[j].col;

      roots = 0;
      stems = 0;
      leaves = 0;

      for (s = 0; s < nsp; s++) {

        if (s == nsp - 1)  //if this is bare ground set fracs to 0
          continue;

        // average over species is made using the vegetated fraction sum (p_veg<=1)
        p = fForest->getPropSpecies(s, r, c);

        roots += p * getRootMass(s)->matrix[r][c];
        stems += p * getStemMass(s)->matrix[r][c];
        leaves += p * getLeafMass(s)->matrix[r][c];

      }
      // Summed biomass values
      _RootMass_all->matrix[r][c] = roots;
      _StemMass_all->matrix[r][c] = stems;
      _LeafMass_all->matrix[r][c] = leaves;

    } // for
  } //end omp parallel block
  return EXIT_SUCCESS;

}
