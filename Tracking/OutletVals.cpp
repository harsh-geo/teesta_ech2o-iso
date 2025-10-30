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
 * OutletVals.cpp
 *
 *  Created on: Mar 1, 2018
 *      Author: Sylvain Kuppel
 */

#include "Basin.h"

void Tracking::OutletVals(Basin &bsn, Control &ctrl, int mode, int r, int c)
{

  // loop on _tracers --------------------------------------------
	for (unsigned int k = 0; k < _Ntrc; k++){

    if (mode == 0){ // Initialization

      _tracers[k]._OvlndOutput.cells.clear();
      _tracers[k]._Gw1trOutput.cells.clear();
      _tracers[k]._Gw2trOutput.cells.clear();
      _tracers[k]._Gw3trOutput.cells.clear();

    } else if (mode == 1){ // Active mode

      //_tracers[k]._GwtrOutput.cells.push_back(cell(r, c, _d2Hgroundwater->matrix[r][c]));
      _tracers[k]._Gw1trOutput.cells.push_back(cell(r, c, _tracers[k]._soilL1->matrix[r][c]));
      _tracers[k]._Gw2trOutput.cells.push_back(cell(r, c, _tracers[k]._soilL2->matrix[r][c]));
      _tracers[k]._Gw3trOutput.cells.push_back(cell(r, c, _tracers[k]._soilL3->matrix[r][c]));
      if(ctrl.sw_channel and bsn.getChannelWidth()->matrix[r][c] > 0)
        _tracers[k]._OvlndOutput.cells.push_back(cell(r, c, _tracers[k]._channel->matrix[r][c]));
      else
        _tracers[k]._OvlndOutput.cells.push_back(cell(r, c, _tracers[k]._ponding->matrix[r][c]));
    }

  } // end loop tracers

}
