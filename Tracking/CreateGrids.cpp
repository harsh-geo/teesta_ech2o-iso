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
 * CreateGrids.cpp
 *
 *  Created on: Dec 22, 2022
 *      Author: marco
 */

 #include "Tracer.h"

 int Tracer::CreateGrids(grid *base){

   try{
      /*state variables initialized with the base map*/
      _air = new grid (*base);
      _canopy_sum = new grid (*base);
      _snowpack = new grid (*base);
      _snowmelt = new grid (*base);
      _ponding = new grid (*base);
      _channel = new grid (*base);
      _infilt = new grid (*base);
      _exfilt = new grid (*base);
      _soilL1 = new grid (*base);
      _soilL2 = new grid (*base);
      _soilL1L2 = new grid (*base);
      _soilL3 = new grid (*base);
      _soilAv = new grid (*base);
      _GWall = new grid (*base);
      _GWtop = new grid (*base);
      _evapS_sum = new grid (*base);
      _evapI_sum = new grid (*base);
      _evapT_sum = new grid (*base);
      _GW1toChn = new grid (*base);
      _GW2toChn = new grid (*base);
      _GW3toChn = new grid (*base);
      _SrftoChn = new grid (*base);
      _recharge = new grid (*base);
      _leakage = new grid (*base);
      _FLattoSrf = new grid (*base);
      _FLattoChn = new grid (*base);
      _FLattoGW1 = new grid (*base);
      _FLattoGW2 = new grid (*base);
      _FLattoGW3 = new grid (*base);

      _soilMW1 = new grid (*base);
      _soilMW2 = new grid (*base);
      _soilTB1 = new grid (*base);
      _soilTB2 = new grid (*base);

   } catch(const exception& e){

 		cerr << "Failed allocate memory for Tracer grid object \n" << e.what() << endl;
 		exit(EXIT_FAILURE);
 	}

 	return EXIT_SUCCESS;

}


// int TracerVeg::CreateGridsVeg(Basin &bsn){
//
//     try{
//        /*state variables initialized with the base map*/
//        _canopy = new grid (*base);
//        _evapS = new grid (*base);
//        _evapI = new grid (*base);
//        _evapT = new grid (*base);
//
//     }
// }
