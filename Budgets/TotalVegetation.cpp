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
 * TotalVegetationState.cpp
 *
 *  Created on: Jan 31, 2022
 *      Author: Sylvain Kuppel
 */

#include "Budget.h"

void Budget::TotalGPP(const grid* map, const Basin *b)
{
  gpp += AccountVegFluxes(map, b);
}
void Budget::TotalNPP(const grid* map, const Basin *b)
{
  npp += AccountVegFluxes(map, b);
}
void Budget::TotalRootAlloc(const grid* map, const Basin *b)
{
  root_alloc += AccountVegFluxes(map, b);
}
void Budget::TotalStemAlloc(const grid* map, const Basin *b)
{
  stem_alloc += AccountVegFluxes(map, b);
}
void Budget::TotalLeafAlloc(const grid* map, const Basin *b)
{
  leaf_alloc += AccountVegFluxes(map, b);
}
void Budget::TotalRootMass(const grid* map, const Basin *b)
{
  root_mass = AccountStorages(map, b);
}
void Budget::TotalStemMass(const grid* map, const Basin *b)
{
  stem_mass = AccountStorages(map, b);
}
void Budget::TotalLeafMass(const grid* map, const Basin *b)
{
  leaf_mass = AccountStorages(map, b);
}
void Budget::TotalRootDecay(const grid* map, const Basin *b)
{
  root_decay += AccountVegFluxes(map, b);
}
void Budget::TotalLeafFall(const grid* map, const Basin *b)
{
  leaf_fall += AccountVegFluxes(map, b);
}
