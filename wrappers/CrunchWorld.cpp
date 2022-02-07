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
 * CrunchWorld.cpp
 *
 *  Created on: Jul 30, 2010
 *      Author: Marco.Maneta
 */

#include "Sativa.h"

int CrunchWorld(){

	if(oControl)
		delete oControl;
	if(oBasin)
		delete oBasin;
	if(oAtmosphere)
		delete oAtmosphere;
	if(oBudget)
		delete oBudget;
	if(oReport)
		delete oReport;

	if(ofSummary.is_open())
		ofSummary.close();
	if(ofVegSummary.is_open())
	  ofVegSummary.close();
	// Tracking summary files
	if(ofd2HSummary.is_open())
	  ofd2HSummary.close();
	if(ofd18OSummary.is_open())
	  ofd18OSummary.close();
	if(ofcClSummary.is_open())
	  ofcClSummary.close();
	if(ofAgeSummary.is_open())
	  ofAgeSummary.close();

	return EXIT_SUCCESS;
}
