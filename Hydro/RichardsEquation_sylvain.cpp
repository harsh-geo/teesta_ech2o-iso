/*
 * RichardsEquation.cpp
 *
 *  Created on: Nov 3, 2020
 *      Author: marco
 */

//#define ARMA_NO_DEBUG //disables armadillo bound checks for speed optimization
#include <armadillo>
#include "Basin.h"
using namespace arma;

colvec phi_from_head(const colvec &h, const colvec &bc_lambda){
        // Kirchoff transform of permeability function phi = integral_-inf^h k(s)ds

	colvec phi(h);
	phi.elem(find(h < 0)) = arma::exp( bc_lambda.elem(find(h < 0)) % h.elem(find(h < 0)) ) / bc_lambda.elem(find(h < 0));
	phi.elem( arma::find(h >= 0) ) = (1 / bc_lambda.elem(find(h >= 0)) + h.elem(find(h >= 0)));
	return phi;
}

colvec head_from_phi(const colvec &phi, const colvec &bc_lambda){


    uvec pos_a = arma::find(phi < (1 / bc_lambda));
    uvec pos_b = arma::find(phi >= (1 / bc_lambda));

	colvec a = arma::log(bc_lambda % phi) / bc_lambda;
    colvec h = phi - (1 / bc_lambda);
    h.elem(pos_a) = a.elem(pos_a);

    return h;
}

colvec theta_from_phi(const colvec &phi,
		const colvec &bc_lambda,
		const colvec &theta_r,
		const colvec &theta_s){
    colvec h = head_from_phi(clamp(phi, 1e-14, phi.max()), bc_lambda);
    colvec theta = theta_s;
    colvec a = theta_r + (theta_s - theta_r) % exp(bc_lambda % h);
    theta.elem(find(h < 0)) = a.elem(find(h < 0));
    return theta;
}

colvec theta_from_head(const colvec &h,
		const colvec &theta_r,
		const colvec &theta_s,
		const colvec &bc_lambda){
    colvec theta = theta_r + (theta_s - theta_r) % exp(bc_lambda % h);
    return theta;
}

colvec head_from_theta(const colvec &theta,
		const colvec &theta_r,
		const colvec &theta_s,
		const colvec &bc_lambda){

    colvec h =  log( (theta - theta_r) /  (theta_s - theta_r) ) / bc_lambda;

    return h;
}


colvec C(const colvec &phi,
		const colvec &theta_r,
		const colvec &theta_s,
		const colvec &bc_lambda){
    //"""returns transformed capacitance""" suk and al
    colvec a = bc_lambda % (theta_s - theta_r);
    colvec C = a;
    C.elem(find( phi >= (1 / bc_lambda))).zeros();
    return C;
}

double C_surf(const double &h, const double &bc_lambda){
	if (h >= 0)
		return 1;
	else
		return 1 / expl(bc_lambda * h);
}

colvec B(const colvec &internode_phi,
		const colvec &internode_Ksat,
		const colvec &internode_lambda){
    //"""Operator B to switch from gravitiy driving flow in unsaturated and saturated conditions"""
    colvec tmp = internode_Ksat % internode_lambda % internode_phi;
    colvec B = internode_Ksat;
    B.elem(find(internode_phi < (1/internode_lambda))) = tmp.elem(find(internode_phi < (1/internode_lambda)));
    return B;
}

colvec q_ds(const colvec &phi,
		const colvec &Ksat,
		const colvec &bc_lambda,
		const double &slope){
    //"""calculates kinematic lateral flow out of soil column"""
    colvec tmp =  Ksat % bc_lambda % phi;

    colvec qds = Ksat;
    qds.elem(find( phi < (1/bc_lambda) )) = tmp.elem(find( phi < (1/bc_lambda) ));
    qds = qds * sin(atan(slope));

    return qds;
}

colvec Ks_H(const colvec &Ksat){
    //"""returns interblock saturated hydraulic conductivity using harmonic mean"""
    colvec KH = 2 * Ksat % shift(Ksat, -1) / (Ksat + shift(Ksat, -1));

    //# drop mean KH from the bottom boundary
    return KH.head( KH.n_elem - 1 );
}

colvec internode_ave(const colvec &arr){

    colvec temp = (arr + shift(arr, -1)) * 0.5;
    return temp.head(temp.n_elem-1);
}

mat create_Gplus(unsigned int num_nodes, const colvec &internode_distance){
    mat Gplus = diagmat(-ones(num_nodes)) + diagmat(ones((num_nodes - 1)), 1);
    Gplus = Gplus % repelem( (1 / internode_distance), 1, Gplus.n_cols);

    return Gplus;
}

mat create_Gminus(unsigned int num_nodes, const colvec &internode_distance){
    mat Gminus = diagmat(-ones(num_nodes - 1), -1) + diagmat(ones((num_nodes)));

    Gminus = Gminus % repelem((1 / shift(internode_distance,1)), 1, Gminus.n_cols);
    Gminus.row(0) *= 1;

    return Gminus;
}

mat create_diff_op(unsigned int num_nodes){
    mat D = diagmat(-ones(num_nodes)) + diagmat(ones((num_nodes - 1)), -1);
//    D(0,0)=0;
//    D = join_horiz(D, zeros(num_nodes));
//    D(D.n_rows - 1, D.n_cols - 1) = 1;

    return D;
}

colvec pad(const colvec &vec, unsigned int n=1, string type="constant", string side="both", double val = 0){

	colvec temp = ones(vec.size()+n*2) * val;
	temp.subvec(n, n+vec.size()-1) = vec;
	if (type.compare(string("edge")) == 0){
		    	temp.head(n) = repelem(vec.head(1), n, 1);
		    	temp.tail(n) = repelem(vec.tail(1), n, 1);
	}

	if (side.compare(string("right")) == 0){
		temp = ones(vec.size()+n) * val;
	    temp.head(vec.size()) = vec;
	    if (type.compare(string("edge")) == 0)
	    	temp.tail(n) = repelem(vec.tail(1), n, 1);
	}
	else if (side.compare(string("left")) == 0){
		temp = ones(vec.size()+n) * val;
	    temp.tail(vec.size()) = vec;
	    if (type.compare(string("edge")) == 0)
	    	temp.head(n) = repelem(vec.head(1), n, 1);
	}

	return temp;

}

REAL8 q_ovlnd_out(const REAL8 &h, const REAL8 &slope, const REAL8 &n, const REAL8 &dt, const REAL8 &_dx){

	//return h/dt;
	if(h<=0)
		return 0;
	else
		//return (sqrt(slope) * powl(h, 2./3))/n * h;
		return std::min<REAL8>(sqrt(slope)/n * powl(h, 5./3), h/dt);

}

void Basin::RichardsEquation(Control &ctrl, double &f,
		double &F,
		double &theta,
		double &theta2,
		double &theta3,
		double &pond,
		double &fSchan,
		double &gw,
		double &leak,
		double dt,
		int r,
		int c,
		int d) //time step
{

  	bool lat_ok; // 1 if there is a cell downstream, 0 otherwise
	UINT4 num_nodes = 4; // Number of layers
	UINT4 rind = r;
	UINT4 cind = c;
	//REAL8 deltax = _dx;
	REAL8 slope = _slope->matrix[r][c];
	REAL8 leakance = _bedrock_leak->matrix[r][c];
	REAL8 topsoil_ksat = _KsatL1->matrix[r][c];
	//REAL8 rand_rough = _random_roughness->matrix[r][c] * 100; //random rough is required in cm
	REAL8 mannings_n=0;
    REAL8 Schannel = 0;
    REAL8 Schannel_init = _Schannel->matrix[r][c] ;

    REAL8 qc = 0; // water transfered from the subsurface system to the channel (seepage) !! UNIT !! m^2.s-1
    REAL8 qall = 0; //lateral inflows to channel - !! UNIT !! m^2.s-1
    REAL8 Qij1 = _Disch_upstreamBC->matrix[r][c]; //new discharge from the upstream boundary - m^3.s-1
    REAL8 Qk1 = 0; //new discharge out of the cell - m^3.s-1
    REAL8 Si1j1 = 0; //storage in channel at the end of time step - m^3

	if(ctrl.toggle_hydrologic_engine == 2)
		mannings_n= _Manningn->matrix[r][c];
	 
	double fc3 = _fieldcapL3->matrix[r][c];

	colvec thetan = { theta, theta2, theta3 };
	colvec thetan1 = thetan;

	// calculate vertical distance between nodes and add ghost nodes for BC
	colvec deltaz = {1., _depth_layer1->matrix[r][c],//1=normalisation
			_depth_layer2->matrix[r][c],
	        (_soildepth->matrix[r][c] -
	        		_depth_layer1->matrix[r][c] -
					_depth_layer2->matrix[r][c])};


	colvec dz_ghost_nodes = pad(deltaz.tail(num_nodes - 1), 1, string("edge"), string("right"));
	colvec internode_distance = (dz_ghost_nodes + shift(dz_ghost_nodes, 1)) * 0.5;
	internode_distance(0) = dz_ghost_nodes(0) * 0.5;
	internode_distance.tail(1) = dz_ghost_nodes.tail(1);

	double thetar1 = _theta_rL1->matrix[r][c];
	double thetar2 = _theta_rL2->matrix[r][c];
	double thetar3 = _theta_rL3->matrix[r][c];

	colvec thetar = {thetar1, thetar2, thetar3};
//	colvec thetar = ones<colvec>(num_nodes - 1) * _theta_rL1->matrix[r][c];
	
	double ef_poros1 = _porosityL1->matrix[r][c];
  	double ef_poros2 = _porosityL2->matrix[r][c];
  	double ef_poros3 = _porosityL3->matrix[r][c];
	
	colvec thetas = {ef_poros1, ef_poros2, ef_poros3};
//	colvec thetas = ones<colvec>(num_nodes - 1) * _porosityL1->matrix[r][c];
	colvec bclmbda = ones<colvec>(num_nodes) *_BClambda->matrix[r][c];
	//colvec ghost_nodes = pad(bclmbda, 1, "edge");
	colvec internode_lambda = pad(internode_ave(bclmbda), 1, string("edge"), string("right"));

	colvec Ksat = ones<colvec>(thetan.size()) * _KsatL1->matrix[r][c] * _KvKs->matrix[r][c];
	//padd Ksat to include bottom ghost node
	Ksat = pad(Ksat, 1, "edge", "right");
	colvec internode_ksat = pad(internode_ave(Ksat), 1, "edge", "right");

	internode_ksat.head(1) = topsoil_ksat;
	internode_ksat.tail(1) *= leakance;


    // Calculate interblock hydraulic conductivity
    mat Kbarplus = diagmat(internode_ksat);
    mat Kbarminus = diagmat(pad(internode_ksat, 1, "constant", "left", 0).head(num_nodes));


    // Calculate vertical distance between nodes
    colvec dzplus = internode_distance;
    colvec dzminus = shift(internode_distance, 1);
    dzminus(0)=1;

    // # Generate gradient operators
    mat Gplus = create_Gplus(num_nodes, internode_distance);
    mat Gminus = create_Gminus(num_nodes, internode_distance);

    // # Generate differential operator for Kbar
    mat D = create_diff_op(num_nodes);

	//calculate heads excluding the overland node
    colvec h = head_from_theta(thetan, thetar, thetas, bclmbda.tail(num_nodes-1));
	//add overland flow head
	h = pad(h, 1, "edge", "left");
	h(0) = pond;
	colvec phi = phi_from_head(h, bclmbda);


	colvec aug_thetan = zeros(num_nodes);
	aug_thetan.tail(num_nodes-1) = thetan;
	aug_thetan(0) = h(0);

	colvec aug_thetan1 = aug_thetan;

	//REAL8 hn = as_scalar(h(0));
	REAL8 hn1 = as_scalar(h(0)) ; //hn;

	// generate a zero-padded augmented version of phi with one element at the end (right)
	colvec aug_phi = pad(phi, 1, string("constant"), "right");

	// zero vector to hold vertical water fluxes
	colvec qz(num_nodes, fill::zeros);
	colvec q_perc(num_nodes, fill::zeros);
	colvec q_cap(num_nodes, fill::zeros);

	colvec Cs(num_nodes, fill::zeros);

	colvec q_ups = _matGWupstreamBC.tube(r,c);
	q_ups /= deltaz;

	colvec q_gw(num_nodes - 1, fill::zeros);//m2/s
	q_gw = q_ds(phi.tail(num_nodes-1),
			Ksat.tail(num_nodes-1),
			bclmbda.tail(num_nodes-1),
			slope);
	q_gw.insert_rows(0,1);

	if(ctrl.toggle_hydrologic_engine == 2  && 
		!(ctrl.sw_channel && _channelwidth->matrix[r][c] > 0))
		q_gw(0) = q_ovlnd_out(hn1, slope, mannings_n, dt, _dx);

	colvec BCplus(num_nodes, fill::zeros);
	colvec BCminus(num_nodes, fill::zeros);

	colvec delta_phi(size(phi), fill::zeros);

	BCminus.head(1) = _incident_water_depth->matrix[r][c]/dt;
//	BCminus.head(1) = phi.head(1);

	// start Picard iteration

	unsigned int k = 0;

	do{

		// Calculate capacitance (dpsi/dthedta) ?? dtheta/dh right ?
		Cs.tail(num_nodes-1) = C(phi.tail(num_nodes-1), thetar, thetas, bclmbda.tail(num_nodes-1));
		Cs(0) = C_surf(hn1, as_scalar(bclmbda(0)));

/*		aug_phi.tail(num_nodes-1)=phi.tail(num_nodes-1);
		aug_phi.head(1)=0;*/		
		aug_phi.subvec(0, phi.size()-1) = phi;		
		aug_phi.tail(1) = phi.tail(1); //bcplus;

		BCplus.head(1) = 0;
		BCplus.tail(1) = phi.tail(1);


		internode_ksat.head(1) = /*5.98259e-06;//*/topsoil_ksat;
//		if(qz(0) > 0)
//		{
//			// wetted fraction of cell as per Maneta et al. 2008 from Jetten and de Roo 2001
//			REAL8 a = powl(1.406 * rand_rough, -0.942);
//			REAL8 fpa = std::max<double>(1 - expl(-a * hn1 * 100), 0);
//			internode_ksat.head(1) *= fpa;
//		}
		Kbarplus = diagmat(internode_ksat);
		Kbarminus = diagmat(pad(internode_ksat, 1, "constant", "left", 0).head(num_nodes));

		mat lhs = ((1/dt) * diagmat(Cs) -
				repelem((1/deltaz), 1, num_nodes) %
		        (Kbarplus * Gplus -
		        Kbarminus * Gminus));

		colvec rhs = ((1/deltaz) %
				(
					(Kbarplus * ((Gplus * phi) + BCplus/dzplus)) -
		                (Kbarminus * (Gminus * phi) - BCminus) +//Diffusion  
		                (D*B(internode_ave(aug_phi), internode_ksat, internode_lambda))//Gravity
				) - (q_gw-q_ups)/_dx - (aug_thetan1 - aug_thetan)/dt);//kinematic wave - dtheta/dt
				
				

		//	delta_phi = solve(lhs.submat(1,1,3,3), rhs.tail(num_nodes-1));
		//		delta_phi=pad(delta_phi, 1, "constant", "left", 0);
		delta_phi = solve(lhs, rhs);

		phi+=delta_phi;
		//calculate overland flow pressure
		hn1 = as_scalar(head_from_phi(/*clamp(phi, 1e-14, phi.max())*/phi, bclmbda)(0));

		// calculate soil moisture at current tension states
		thetan1 = theta_from_phi(phi.tail(num_nodes-1), bclmbda.tail(num_nodes-1), thetar, thetas);
		aug_thetan1.tail(num_nodes - 1) = thetan1;
		aug_thetan1(0) = hn1;

		if(ctrl.toggle_hydrologic_engine == 2  && 
		!(ctrl.sw_channel && _channelwidth->matrix[r][c] > 0))
		    q_gw(0) = q_ovlnd_out(hn1, slope, mannings_n, dt, _dx);

		q_gw.tail(num_nodes-1) = q_ds(phi.tail(num_nodes-1),
				Ksat.tail(num_nodes-1),
				bclmbda.tail(num_nodes-1),
				slope);


		k++;

	}while(norm(delta_phi, "inf") > ctrl.closure_tolerance && k < MAX_ITER);
	if(k>=MAX_ITER)
		cout << "chit" << endl;


		//Update vertical fluxes
    qz = -(Kbarplus * ((Gplus * phi) + BCplus/dzplus) - B(internode_ave(aug_phi), internode_ksat, internode_lambda));
	q_perc = B(internode_ave(aug_phi), internode_ksat, internode_lambda);
	q_cap =  Kbarplus * ((Gplus * phi) + BCplus/dzplus);
	
/*cout<<"percol = "<<B(internode_ave(aug_phi), internode_ksat, internode_lambda)<<endl;
exit(0);*/

//update moisture
	thetan1 = theta_from_phi(phi.tail(num_nodes-1), bclmbda.tail(num_nodes-1), thetar, thetas);
	theta = thetan1(0);
	theta2 = thetan1(1);
	theta3 = thetan1(2);

	// Update recharge and infilt Right moment ?? YES !
	// Before infilt and soil water redist and then gw rooting so gw-= not at the same moment than the recharge
	_FluxInfilt->matrix[r][c] += q_perc(0)/_dx;
   	gw = max<double>(0,(theta3 - fc3) * deltaz(3));
    _FluxRecharge->matrix[r][c] += \
      max<double>(0, max<double>(0,(theta3 - fc3) * deltaz(3))- gw)/dt;
      	leak = as_scalar(qz.tail(1));

	if(ctrl.sw_channel && _channelwidth->matrix[r][c] > 0){
		// Supposing stream cells have all their runoff locally ending into
		// the stream (same pixel), so that lateral surface connectivity is 
		// from the stream only, and q_gw --> 0
		q_gw(0) = 0 ;
	} else {
		if(ctrl.toggle_hydrologic_engine == 2){
			pond = hn1;
		} else{
			REAL8 pnd = hn1 > 0 ? hn1 : 0;
			q_gw(0) = pnd * _dx / dt;
			//pond = hn1 > 0 ? 0 : hn1;
			pond = abs(hn1) ;
			//qall = fSchan * _dx / dt; //ponding * _dx / dt;
		}
	}

    //channel fill up (gw, pond if present...) + routing
    // assuming this routing is distinct from Richards' management
    // of surface (non-stream) runoff
    if (ctrl.sw_channel && _channelwidth->matrix[r][c] > 0) {

    	// Seepage flow
		qc = _KsatL3->matrix[r][c] * gw	* (1 - expl(-_chGWparam->matrix[r][c] * gw)) ;

    	if(ctrl.sw_channel_infilt){
    		// If channel infilt, whatever is left on the surface
    		// (ponding + stream) is now stream + seepage !
    		Schannel = pond + qc*dt / _dx; //ponding or fraction of channel ?*/
    	} else {
    		// Not stream infilt, so pond is non-stream pond leftover
    		Schannel = _Schannel->matrix[r][c] + pond + qc*dt / _dx; //ponding or fraction of channel ?*/;
    	}

		if(ctrl.sw_lat_exit==0 && d==5){
			// If "pit" pixel and no lateral exit allowed --> river storage piles up 
			// (unlikely situation ,except for a dam?)
			Qk1 = 0 ;
			Si1j1 = Qij1*dt + Schannel * _dx * _dx ; // no need for qall
		//	q_gw(0) = 0 ;
		//	_Schannel->matrix[r][c]  = _matGWupstreamBC.tube(r, c)(0) + fSchan ; // no need for qall 
			// _matGWupstreamBC.tube(r, c)(0) concerne le runoff, pas stream
      	} else {
      		// all other cases --> stream flows out
			//qall = ponding * _dx / dt;
			qall = Schannel * _dx / dt; //ponding * _dx / dt;
			KinematicWave(Qk1, Si1j1, Qij1, qall, dt, r, c);
    	}
	  
	  	_FluxGWtoChn->matrix[r][c] = qc / _dx ;	// in m.s-1
      	_FluxSrftoChn->matrix[r][c] = abs(hn1) / dt ; // in m.s-1 //std::max<double>(0.0,(Qk1 - (Qij1 + qc*_dx))*dtdx/_dx);
      	// Accumulated fluxes
      	_AccGWtoChn->matrix[r][c] += _FluxGWtoChn->matrix[r][c] * dt ;
      	_AccSrftoChn->matrix[r][c] += _FluxSrftoChn->matrix[r][c] * dt ;

	  	hn1 = 0;
	  	Schannel = 0;
	}

    // Update ponding and water contents
    if (ctrl.sw_channel && _channelwidth->matrix[r][c] > 0) {
    	// Channel cell 
      _Schannel->matrix[r][c] = Si1j1 / (_dx * _dx) ; 
      // Assuming all ponding end up in the local channel
      // (see above)
      _ponding->matrix[r][c] = 0.0 ; //Si1j1 / (_dx * _dx);
    } else {
    	// Non-channel cell
       _Schannel->matrix[r][c] = 0.0;
   	   // Cell with lateral outflow allowed
      if(ctrl.sw_lat_exit || (ctrl.sw_lat_exit==0 && d!=5)){
      	if(ctrl.toggle_hydrologic_engine == 2){
			_ponding->matrix[r][c] = pond ;
      	} else
      		_ponding->matrix[r][c] = 0.0 ;
      }
      // No lateral output from catchment (lat_exit == 0): keep ponding at outlet
	  if(ctrl.sw_lat_exit == 0 && d == 5)
	  	_ponding->matrix[r][c] = pond ;
	}
		
	// -- Update downstream
    lat_ok = 0;
	rind = r + rr(d);
	cind = c + cc(d);

	if(d==5 && ctrl.sw_lat_exit){
		_GwtrOutput.cells.push_back(cell(r, c, sum(q_gw.tail(num_nodes-1) % deltaz.tail(num_nodes-1)) * _dx ));
		_OvlndOutput.cells.push_back(cell(r, c, q_gw(0) * _dx));
	}
	else{
		lat_ok = 1
	}

	// Check there is downstream cell
    if(lat_ok){
      // Add the previously calculated *discharge* (not elevation) to the downstream cell
      _matGWupstreamBC.tube(rind, cind) += q_gw % deltaz; //m3/s
	  _Disch_upstreamBC->matrix[rind][cind] += Qk1; //channel flow stuff
	  _ponding->matrix[rind][cind] += ctrl.toggle_hydrologic_engine != 2 ? abs(hn1) : q_gw(0)*dt/_dx ; // je pense que q_gw(0)*dt marche aussi // q_ovld * dt;
      //_ponding->matrix[rind][cind] += pond;
      // Input water for downstream cells (additive)
      _FluxLattoSrf->matrix[rind][cind] += ctrl.toggle_hydrologic_engine != 2 ? abs(hn1) / dt : q_gw(0) / _dx;
      _FluxLattoChn->matrix[rind][cind] += Qk1 / (_dx*_dx) ; //q_gw(0) /_dx ;
      _FluxLattoGW->matrix[rind][cind] += q_gw(3) / _dx;
      //_FluxLattoGW1->matrix[rind][cind] += q_gw(1) / _dx;
      //_FluxLattoGW2->matrix[rind][cind] += q_gw(2) / _dx;
      //_FluxLattoGW3->matrix[rind][cind] += q_gw(3) / _dx;
      // Accumulated fluxes
      _AccLattoSrf->matrix[rind][cind] += _FluxLattoSrf->matrix[rind][cind] * dt ;
      _AccLattoChn->matrix[rind][cind] += _FluxLattoChn->matrix[rind][cind] * dt;
      _AccLattoGW->matrix[rind][cind] += _FluxLattoGW->matrix[rind][cind] * dt;
    }
    
    if(ctrl.sw_lat_exit){
      // Outgoing water (outside of lat_ok because can be 0)
      _FluxSrftoLat->matrix[r][c] = ctrl.toggle_hydrologic_engine != 2 ? abs(hn1) / dt : q_gw(0) / _dx;
      //_FluxGW1toLat->matrix[r][c] = q_gw(1)/ _dx ; //sum over three layers for gw to lat ?
      //_FluxGW2toLat->matrix[r][c] = q_gw(2) / _dx ; //sum over three layers for gw to lat ?
      //_FluxGW3toLat->matrix[r][c] = q_gw(3) / _dx ; //sum over three layers for gw to lat ?
      _FluxGWtoLat->matrix[r][c] =  q_gw(3) / _dx ; //sum over three layers for gw to lat ?
      _FluxChntoLat->matrix[r][c] = Qk1 / (_dx*_dx) ;
      // Accumulated outgoing water
      _AccSrftoLat->matrix[r][c] += _FluxSrftoLat->matrix[r][c] * dt ;
      _AccGWtoLat->matrix[r][c] += _FluxGWtoLat->matrix[r][c] * dt ;
      _AccChntoLat->matrix[r][c] += _FluxChntoLat->matrix[r][c] * dt ;
    }

	// Save river discharge
	_Disch_old->matrix[r][c] = Qk1 ; //q_gw(0) * _dx;
	Qk1 = 0 ;

	// Accumulated fluxes except evaporationS, leakage
	_FluxPercolL2->matrix[r][c]=q_perc(1);
	_FluxPercolL3->matrix[r][c]=q_perc(2);
	_FluxL2toL1->matrix[r][c]=q_cap(1);
	_FluxL3toL2->matrix[r][c]=q_cap(2);
	//net vertical flux to implement

	_NetFluxL1->matrix[r][c]=qz(1);
	_NetFluxL2->matrix[r][c]=qz(2);
	_NetFluxL3->matrix[r][c]=qz(3);


    _AccInfilt->matrix[r][c] += _FluxInfilt->matrix[r][c] * dt;
    _AccPercolL2->matrix[r][c] += _FluxPercolL2->matrix[r][c] * dt;
    _AccPercolL3->matrix[r][c] += _FluxPercolL3->matrix[r][c] * dt;
	_AccNetFluxL1->matrix[r][c] += _NetFluxL1->matrix[r][c] * dt;
	_AccNetFluxL2->matrix[r][c] += _NetFluxL2->matrix[r][c] * dt;
    _AccNetFluxL3->matrix[r][c] += _NetFluxL3->matrix[r][c] * dt;
    _AccRecharge->matrix[r][c] += _FluxRecharge->matrix[r][c] * dt;
    
    //_AccExfilt->matrix[r][c] += _FluxExfilt->matrix[r][c] * dt;
    _AccL2toL1->matrix[r][c] += _FluxL2toL1->matrix[r][c] * dt;
    _AccL3toL2->matrix[r][c] += _FluxL3toL2->matrix[r][c] * dt;
    _AccEvaporationT->matrix[r][c] += _Transpiration_all->matrix[r][c] *dt;
    _AccEvaporationI->matrix[r][c] += _EvaporationI_all->matrix[r][c] *dt;

/*if(d==5){
cout<<"GWupstream = "<<_matGWupstreamBC.tube(r,c)(1)+_matGWupstreamBC.tube(r,c)(2+_matGWupstreamBC.tube(r,c)(3))<<" dischupstream = "<<_matGWupstreamBC.tube(r,c)(0)<<" schannel_init = "<<Schannel_init<<" Recharge = "<<gw<<" channel = "<<_Schannel->matrix[r][c]<< "ovland output = "<<sum(q_gw.tail(num_nodes-1) % deltaz.tail(num_nodes-1)) * _dx <<" gwtroutput = "
<<q_gw(0) * _dx<<" sum = "<<gw/dt+_Schannel->matrix[r][c]+q_gw(0) * _dx+sum(q_gw.tail(num_nodes-1) % deltaz.tail(num_nodes-1)) * _dx-_matGWupstreamBC.tube(r,c)(0)-+_matGWupstreamBC.tube(r,c)(2)-+_matGWupstreamBC.tube(r,c)(3)-+_matGWupstreamBC.tube(r,c)(1)-Schannel_init<<endl;
exit(0);}*/
}



