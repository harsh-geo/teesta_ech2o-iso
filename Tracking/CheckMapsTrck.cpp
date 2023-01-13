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
 * CheckMapsTrck.cpp
 *
 *  Created on: Nov 14, 2016
 *      Author: Sylvain Kuppel
 */

#include "Tracking.h"

void Tracking::CheckMapsTrck(Control &ctrl, Basin &bsn) {

  UINT4 r, c;
  UINT4 j = 0;
  bool excep_thrown = false; //  poor man way to rethrow exception outside omp pragma
  UINT4 length = bsn.getSortedGrid().cells.size();
#pragma omp parallel for			\
  default(shared) private(r,c,j)
  for (j = 0; j < length; j++) {
    r = bsn.getSortedGrid().cells[j].row;
    c = bsn.getSortedGrid().cells[j].col;
    try {
      if(ctrl.sw_trck)
        for (unsigned int k = 0; k < _Ntrc; k++){
	          if (getsnowpackTracers(k)->matrix[r][c] == getsnowpackTracers(k)->nodata) {
	             string e("Initial "+_TracerList[k]+" map in snowpack contains no data values inside the valid domain...\n");
	             throw e;
             }
	           if (getpondingTracers(k)->matrix[r][c] == getpondingTracers(k)->nodata) {
	              string e("Initial "+_TracerList[k]+" map in ponding contains no data values inside the valid ponding domain...\n");
	               throw e;
               }
	           if (getsoilTracersL1(k)->matrix[r][c] ==getsoilTracersL1(k)->nodata) {
	              string e("Initial "+_TracerList[k]+" map in layer 1 contains no data values inside the valid domain...\n");
	               throw e;
              }
	           if (getsoilTracersL2(k)->matrix[r][c] ==getsoilTracersL2(k)->nodata) {
	              string e("Initial "+_TracerList[k]+" map in layer 2 contains no data values inside the valid domain...\n");
	              throw e;
              }
	            if (getsoilTracersL3(k)->matrix[r][c] == getsoilTracersL3(k)->nodata) {
	               string e("Initial "+_TracerList[k]+" map in layer 3 contains no data values inside the valid domain...\n");
	                throw e;
              }
	/*if (getd2Hgroundwater()->matrix[r][c] == getd2Hgroundwater()->nodata) {
	  string e("Initial d2H map in groundwater contains no data values inside the valid domain...\n");
	  throw e;}*/
      }

    } catch (string &e) {
      cout << e;
      cout << "In row " << r << " col " << c << endl;
    }

  }

  if (excep_thrown)
    throw;
}
