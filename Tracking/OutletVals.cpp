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

  if (mode == 0){ // Initialization
    if(ctrl.sw_2H){
      _d2HOvlndOutput.cells.clear();
      _d2HGw1trOutput.cells.clear();
      _d2HGw2trOutput.cells.clear();
      _d2HGw3trOutput.cells.clear();
    }
    if(ctrl.sw_18O){
      _d18OOvlndOutput.cells.clear();
      _d18OGw1trOutput.cells.clear();
      _d18OGw2trOutput.cells.clear();
      _d18OGw3trOutput.cells.clear();
    }
    if(ctrl.sw_Cl){
      _cClOvlndOutput.cells.clear();
      _cClGw1trOutput.cells.clear();
      _cClGw2trOutput.cells.clear();
      _cClGw3trOutput.cells.clear();
    }
    if(ctrl.sw_Age){
      _AgeOvlndOutput.cells.clear();
      _AgeGw1trOutput.cells.clear();
      _AgeGw2trOutput.cells.clear();
      _AgeGw3trOutput.cells.clear();
    }
  }

  else if (mode == 1){ // Active mode

    // Deuterium
    if(ctrl.sw_2H){
      //_d2HGwtrOutput.cells.push_back(cell(r, c, _d2Hgroundwater->matrix[r][c]));
      _d2HGw1trOutput.cells.push_back(cell(r, c, _d2Hsoil1->matrix[r][c]));
      _d2HGw2trOutput.cells.push_back(cell(r, c, _d2Hsoil2->matrix[r][c]));
      _d2HGw3trOutput.cells.push_back(cell(r, c, _d2Hsoil3->matrix[r][c]));
      if(ctrl.sw_channel and bsn.getChannelWidth()->matrix[r][c] > 0)
        _d2HOvlndOutput.cells.push_back(cell(r, c, _d2Hchannel->matrix[r][c]));
      else
        _d2HOvlndOutput.cells.push_back(cell(r, c, _d2Hponding->matrix[r][c]));
    }
    // Oxygen 18
    if(ctrl.sw_18O){
      //_d18OGwtrOutput.cells.push_back(cell(r, c, _d18Ogroundwater->matrix[r][c]));
      _d18OGw1trOutput.cells.push_back(cell(r, c, _d18Osoil1->matrix[r][c]));
      _d18OGw2trOutput.cells.push_back(cell(r, c, _d18Osoil2->matrix[r][c]));
      _d18OGw3trOutput.cells.push_back(cell(r, c, _d18Osoil3->matrix[r][c]));
      if(ctrl.sw_channel and bsn.getChannelWidth()->matrix[r][c] > 0)
        _d18OOvlndOutput.cells.push_back(cell(r, c, _d18Ochannel->matrix[r][c]));
      else
        _d18OOvlndOutput.cells.push_back(cell(r, c, _d18Oponding->matrix[r][c]));
    }
    // Chloride
    if(ctrl.sw_Cl){
      //_cClGwtrOutput.cells.push_back(cell(r, c, _cClgroundwater->matrix[r][c]));
      _cClGw1trOutput.cells.push_back(cell(r, c, _cClsoil1->matrix[r][c]));
      _cClGw2trOutput.cells.push_back(cell(r, c, _cClsoil2->matrix[r][c]));
      _cClGw3trOutput.cells.push_back(cell(r, c, _cClsoil3->matrix[r][c]));
      if(ctrl.sw_channel and bsn.getChannelWidth()->matrix[r][c] > 0)
        _cClOvlndOutput.cells.push_back(cell(r, c, _cClchannel->matrix[r][c]));
      else
        _cClOvlndOutput.cells.push_back(cell(r, c, _cClponding->matrix[r][c]));
    }
    // Age
    if(ctrl.sw_Age){
      //_AgeGwtrOutput.cells.push_back(cell(r, c, _Agegroundwater->matrix[r][c]));
      _AgeGw1trOutput.cells.push_back(cell(r, c, _Agesoil1->matrix[r][c]));
      _AgeGw2trOutput.cells.push_back(cell(r, c, _Agesoil2->matrix[r][c]));
      _AgeGw3trOutput.cells.push_back(cell(r, c, _Agesoil3->matrix[r][c]));
      if(ctrl.sw_channel and bsn.getChannelWidth()->matrix[r][c] > 0)
	_AgeOvlndOutput.cells.push_back(cell(r, c, _Agechannel->matrix[r][c]));
      else
	_AgeOvlndOutput.cells.push_back(cell(r, c, _Ageponding->matrix[r][c]));
    }
  }
}
