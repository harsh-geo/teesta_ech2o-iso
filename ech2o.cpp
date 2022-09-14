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
 * sativa.cpp
 *
 *  Created on: Feb 19, 2010
 *      Author: Marco Maneta
 */

/*
 * main.cpp
 *
 *  Created on: May 21, 2009
 *      Author: Marco Maneta
 */
#include <time.h>
#include "Sativa.h"

float report_time = 0; //resets to zero when Report_interval time interval passes
float reportMap_time = 0; //resets to zero when ReportMap_interval time interval passes
float map_era = 0; //flag when maps starts to be reported
int ncTs_init = 1 ; // to indicate NetCDF initialization
int ncMaps_init = 1 ; // to indicate NetCDF initialization
float advance_climate = 0; // resets to zero when Clim_input_tstep passess

time_t start, theend;
int main(int argc, char* argv[]) {
# ifdef _OPENMP
  printf("Compiled by an OpenMP-compliant implementation.\n");
# endif
//feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);

  try {
    time(&start);
    Splash(argc, argv);
    CreateWorld(argv);

    while (oControl->current_t_step <= oControl->endtime) {

      //cout << "\nstart time step " << oControl->current_ts_count << "\n";

      if (oControl->current_t_step >= oControl->starttime) {

  // Ecohydrological computing for each time step
       SolveTimeStep();

  // Domain-wide budgets + mass balance error(s)
       CalculateBudgets();

  // Report to splash screen
       Report2Screen();

	// Report time series
    // (only from a certain time step, e.g. to avoid spinup reporting)
       report_time += oControl->dt;
       //if report time overdue
      if (report_time >= oControl->report_times) { 
       	  //Report2Ts(); //report results*/
      if(oControl->MapTsOutputType == "netcdf"){
        Report2ncTs(ncTs_init); //report results arrays in in nc
        ncTs_init = 0 ;
      }
      if(oControl->MapTsOutputType == "pcraster")
        Report2Ts(); //report results
      report_time = 0; //reset the counter
    }

	// Report maps 

  // (only from a certain time step, e.g. to avoid spinup map reporting)
    if (oControl->current_t_step >= oControl->reportMap_start) {
	  if(map_era == 0){ // starts the first map report
      if(oControl->MapTsOutputType == "netcdf")
        Report2ncMaps(ncMaps_init); //report results arrays in in nc
      if(oControl->MapTsOutputType == "pcraster")      
	      Report2Maps(); //report results
	    map_era = 1;
	  } else { // next map reports at reportMap_times intervals
     reportMap_time += oControl->dt;
	    if (reportMap_time >= oControl->reportMap_times) { //if report time overdue
       if(oControl->MapTsOutputType == "netcdf")
          Report2ncMaps(ncMaps_init); //report results in nc
        if(oControl->MapTsOutputType == "pcraster") 
          Report2Maps(); //report results
	      reportMap_time = 0; //reset the counter
	    }
	  }
    ncMaps_init = 0 ;
	}

	cout << "\nEnd time step " << oControl->current_ts_count;
	cout << "\nSimulation time " << oControl->current_t_step
  << " seconds (" << oControl->current_t_step / 86400
  << " days)\n\n";
      } // end of if for skipping time steps

      oControl->AdvanceTimeStep();

      advance_climate += oControl->dt;
      if (advance_climate >= oControl->BC_dt) {
       oAtmosphere->AdvanceClimateMaps(*oControl);

       if(oControl->toggle_veg_dyn==2)
         oBasin->AdvanceLAIMaps();

       advance_climate = 0;
     }

   }

 } catch (...) {
  cerr
  << "Something bad happened that I cannot really handle until I have a better exception management"
  << endl;
  CrunchWorld();
  return 0;
}

CrunchWorld();
time(&theend);
int tot_sec = difftime(theend, start);

int dd = tot_sec / 86400;
tot_sec = tot_sec % 86400;
int hh = tot_sec / 3600;
tot_sec = tot_sec % 3600;
int mm = tot_sec / 60;
tot_sec = tot_sec % 60;
int ss = tot_sec;
printf("\nTotal run time elapsed:  %i (days) %02i:%02i:%02i (hh:mm:ss)\n", dd,
  hh, mm, ss);

return 0;

}
