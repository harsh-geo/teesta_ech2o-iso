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
 * AdvanceVegForcing.cpp
 *
 *  Created on: Dec 7, 2018
 *  Revised on: May 4, 2026
 *      Author: Sylvain Kuppel
 */

#include "Forest.h"

int Forest::AdvanceVegForcing(Control &ctrl){

  for(UINT4 i = 0; i < _Nsp - 1; i++){
    UpdateVegForcing(_species[i].ifLAI, *_species[i]._LAI) ;
    if(ctrl.toggle_fRWU > 1)
      UpdateVegForcing(_species[i].ifKroot, *_species[i]._RootProfile) ;
  }
  return EXIT_SUCCESS;
  
}
