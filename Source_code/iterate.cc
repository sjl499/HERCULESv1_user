//SJL: 11/15
/*
Function that iterates to find the equilibrium structure in the HERCULES code
*/

#include "header.h"

namespace {

//Check that the final pressure and thermal profile give one valid density per layer
void validate_final_density_EOS(planet& p, const parameters& params)
{
  std::vector<double> var=std::vector<double>(2,0.0);
  std::vector<std::string> var_in=std::vector<std::string>(2,"");
  std::vector<std::string> var_out=std::vector<std::string>(1,"rho");
  std::vector<double> Mint_material_save=p.Mint_material;

  //Calculate the material mass coordinates needed by M-S thermal profiles
  bool flag_mass_profile=false;
  for (int count=0; count<p.Nmaterial; ++count){
    if (p.thermo_profiles[count].flag_type==1){
      flag_mass_profile=true;
      break;
    }
  }
  if (flag_mass_profile){
    p.calc_Mint_material();
  }

  //Repeat each final density request in strict EOS mode without changing the structure
  for (int count=0; count<p.Nlayer; ++count){
    int material=p.flag_material[count];
    var[0]=0.5*(p.press[count]+
		((count==(p.Nlayer-1)) ? p.pcore : p.press[count+1]));

    switch(p.thermo_profiles[material].flag_type)
      {
      case 0:
	{
	  var_in[0]="p";
	  var_in[1]="";
	  break;
	}
      case 1:
	{
	  var_in[0]="p";
	  var_in[1]="S";
	  if ((count==(p.Nlayer-1))||
	      (p.flag_material[count]!=p.flag_material[count+1])){
	    var[1]=p.thermo_profiles[material].calc_S_flag1(
	      0.5*(p.Mint_material[count]+1.0));
	  }
	  else {
	    var[1]=p.thermo_profiles[material].calc_S_flag1(
	      0.5*(p.Mint_material[count]+p.Mint_material[count+1]));
	  }
	  break;
	}
	      default:
		{
		  throw std::runtime_error("Unknown thermal profile flag "+
					   std::to_string(p.thermo_profiles[material].flag_type)+
					   " for material "+std::to_string(material));
		}
	      }

    p.materials[material].calc_var(var,var_in,var_out,false,params.flag_verbosity);
  }

  //Restore cached output values so validation does not alter the final structure
  p.Mint_material=Mint_material_save;
}

}


void iterate(planet& p, parameters& params)
{
  if (((params.flag_run_mode==0)&&(params.flag_verbosity!=0))||((params.flag_run_mode!=0)&&(params.flag_verbosity>1))) {
    std::cout << "Iterating" << std::endl;
  }

  //print the pre-iteration structure
  //EDIT FOR ODYSSEY
  if (params.flag_run_mode==0){
    std::ostringstream temp_ostring;
    temp_ostring << 0;
    
    //calculate the pressure 
    p.press[0]=p.pmin;
    for (int count=1; count<p.Nlayer; ++count){
      p.press[count]=p.press[count-1]+p.real_rho[count-1]*(p.Ulayers[count]-p.Ulayers[count-1]);
    }

    //and find the core potential and pressure
    p.Ucore=p.calc_V(0.0, 0);
    p.pcore=p.press[p.Nlayer-1]+p.real_rho[p.Nlayer-1]*(p.Ucore-p.Ulayers[p.Nlayer-1]);

    //write the structure
    write_binary_structure(p, params, temp_ostring.str(), params.flag_output_format,false);
  }

  //set up the column headings for main iteration
  if (((params.flag_run_mode==0)&&(params.flag_verbosity!=0))||((params.flag_run_mode!=0)&&(params.flag_verbosity>1))){
    std::cout << "\t Main Iteration # \t convergence \t a \t aspect \t ellipticity \t l \t omega_rot \t Mass error \t AM error " << std::endl;
  }
  
  //set up the counters and convergence test
  int counter=0;
  double converge=1E99;
  std::vector<double> Ulayers_old;

  //Initialise a vector of new xi 
  std::vector< std::vector<double> > xi_new;
  xi_new.resize(p.Nlayer);
  for (int i=0; i<p.Nlayer; ++i){
    xi_new[i].resize(p.Nmu);
  }
  
  ////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////////////////////////////
  //Iteration to find the final stucture
  ////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////////////////////////////
  //iterate until reach max iterations or convergence
  double X, X_temp, dXdxi;
  double xi_step;
  double xi_old;
  int xi_counter=0;
  while ((converge>params.toll) && (counter<params.nint_max))
    {
    ++counter;
    Ulayers_old=p.Ulayers;
    
    ////////////////////////////////////////////////////////////////////////////////////
    //1) Loop to find the new equipotential surfaces
    ///////////////////////////////////////////////////////////////////////////////////
    //loop over all the layers
    for (int l=0; l<p.Nlayer; ++l){
      //loop over the point is a layer
      for (int i=0; i<p.Nmu; ++i){
	//Reset the shape-iteration criteria for this surface point
	xi_counter=0;
	double xi_update=0.0;
	double xi_residual=0.0;
	bool made_xi_update=false;
	//Records whether X already describes the final value of xi
	bool final_X_is_current=false;
	const double U_scale=std::max(std::abs(p.Ulayers[l]),1.0);
	if (!std::isfinite(U_scale)){
	  std::ostringstream error;
	  error << "Invalid equipotential scale for layer " << l
		<< " and mu index " << i;
	  throw iteration_convergence_error(error.str());
	}

	//Initialise xi with the current density surface
	xi_new[l][i]=p.layers[l].xi[i];
	  
	//Loop until the equipotential residual has converged
	while (xi_counter<params.xi_nint_max){
	  //Calculate the residual at the current shape point
	  X=p.calc_X(xi_new[l][i]*p.layers[l].a, i, l);
	  if (!std::isfinite(X)){
	    std::ostringstream error;
	    error << "Shape iteration became non-finite for layer " << l
		  << " and mu index " << i << " after " << xi_counter
		  << " steps";
	    throw iteration_convergence_error(error.str());
	  }
	  xi_residual=std::abs(X)/U_scale;
	  if (xi_residual<=params.xi_residual_toll){
	    //No Newton update was made, so X already describes final xi
	    final_X_is_current=true;
	    break;
	  }

	  //Find dXdxi using a second-order finite-difference approximation
	  const double xi_current=xi_new[l][i];
	  const double dxi=params.dxi;
	  if (((xi_current-dxi)>=0.0)&&((xi_current+dxi)<=1.0)){
	    //Use a centred difference away from the physical boundaries
	    const double X_plus=p.calc_X((xi_current+dxi)*p.layers[l].a, i, l);
	    const double X_minus=p.calc_X((xi_current-dxi)*p.layers[l].a, i, l);
	    dXdxi=(X_plus-X_minus)/(2.0*dxi);
	  }
	  else if ((xi_current+2.0*dxi)<=1.0){
	    //Use a forward difference close to xi=0
	    const double X_plus=p.calc_X((xi_current+dxi)*p.layers[l].a, i, l);
	    const double X_plus2=p.calc_X((xi_current+2.0*dxi)*p.layers[l].a, i, l);
	    dXdxi=(-3.0*X+4.0*X_plus-X_plus2)/(2.0*dxi);
	  }
	  else if ((xi_current-2.0*dxi)>=0.0){
	    //Use a backward difference close to xi=1
	    const double X_minus=p.calc_X((xi_current-dxi)*p.layers[l].a, i, l);
	    const double X_minus2=p.calc_X((xi_current-2.0*dxi)*p.layers[l].a, i, l);
	    dXdxi=(3.0*X-4.0*X_minus+X_minus2)/(2.0*dxi);
	  }
	  else if ((xi_current+dxi)<=1.0){
	    //Retain a bounded first-order estimate if dxi is unusually large
	    X_temp=p.calc_X((xi_current+dxi)*p.layers[l].a, i, l);
	    dXdxi=(X_temp-X)/dxi;
	  }
	  else if ((xi_current-dxi)>=0.0){
	    //Retain a bounded first-order estimate if dxi is unusually large
	    X_temp=p.calc_X((xi_current-dxi)*p.layers[l].a, i, l);
	    dXdxi=(X-X_temp)/dxi;
	  }
	  else{
	    std::ostringstream error;
	    error << "Cannot form a bounded shape derivative for layer " << l
	          << " and mu index " << i;
	    throw iteration_convergence_error(error.str());
	  }
	  if ((!std::isfinite(dXdxi))||(dXdxi==0.0)){
	    std::ostringstream error;
	    error << "Invalid shape derivative for layer " << l
		  << " and mu index " << i << " after " << xi_counter
		  << " steps";
	    throw iteration_convergence_error(error.str());
	  }

	  //Use Newton-Raphson to calculate the new xi value
	  xi_step=-X/dXdxi;
	  xi_old=xi_new[l][i];
	  xi_new[l][i]+=xi_step;
	  if (!std::isfinite(xi_new[l][i])){
	    std::ostringstream error;
	    error << "Shape iteration became non-finite for layer " << l
		  << " and mu index " << i << " after " << (xi_counter+1)
		  << " steps";
	    throw iteration_convergence_error(error.str());
	  }

	  //Record the scaled update to diagnose a stalled Newton iteration
	  xi_update=std::abs((xi_new[l][i]-xi_old)*(p.layers[l].a/p.amax));
	  made_xi_update=true;
	  ++xi_counter;
	}

	//A final evaluation is only required when the last Newton update changed xi,
	//or when xi_nint_max prevented the loop from evaluating the residual
	if (!final_X_is_current){
	  X=p.calc_X(xi_new[l][i]*p.layers[l].a, i, l);
	  if (!std::isfinite(X)){
	    std::ostringstream error;
	    error << "Shape iteration became non-finite for layer " << l
		  << " and mu index " << i << " after " << xi_counter
		  << " steps";
	    throw iteration_convergence_error(error.str());
	  }
	}

	//Use the current residual for convergence diagnostics in either path
	xi_residual=std::abs(X)/U_scale;
	if ((xi_residual>params.xi_residual_toll)&&(params.flag_verbosity>1)){
	  std::cout << "Shape iteration reached xi_nint_max for layer " << l
		    << " and mu index " << i << ": residual " << xi_residual
		    << " exceeds xi_residual_toll " << params.xi_residual_toll;
	  if (made_xi_update){
	    std::cout << "; final scaled update " << xi_update;
	    if (xi_update<=params.xi_toll){
	      std::cout << " is at or below xi_toll " << params.xi_toll;
	    }
	  }
	  else {
	    std::cout << "; no Newton update was made";
	  }
	  std::cout << std::endl;
	}
      }
    } //out of xi while loop

    ////////////////////////////////////////////////////////////////////////////////////
    //2) Set equipotential surfaces as new density surfaces and calculate planet properties
    ///////////////////////////////////////////////////////////////////////////////////
    //Assign the new xi to the xi vectors in each layer
    for (int count=0; count<p.Nlayer; ++count){
      p.layers[count].xi=xi_new[count];
      //assign the new b values
      p.layers[count].b=xi_new[count][p.Nmu-1]*p.layers[count].a;
    }

    //find the new planetary aspect
    p.aspect=xi_new[0][p.Nmu-1];

    //Recalculate the mass and volume of each of the layers and total mass
    for (int count=0; count<p.Nlayer; ++count){
      p.layers[count].calc_Mbar(p.Plegendre);
      //std::cout << "Mbar " << p.layers[count].Mbar << std::endl;
      p.layers[count].calc_M();
    }
    p.calc_Mtot();

    //Recalculate the precalc values and J's, etc.
    for (int count=0; count<p.Nlayer; ++count){
      //precompute values
      p.layers[count].precalc_Nbar(p.Plegendre);
      p.layers[count].precalc_Kbar(p.Plegendre); 
      
      //body constants 
      p.layers[count].calc_Js(p.Plegendre);
    }

    //For a fixed rotation rate, update the AM for the new shape
    if ((params.flag_Mconc==0)&&(params.flag_Lconc==0)){
      for (int count=0; count<p.Nlayer; ++count){
	p.layers[count].calc_I(p.Plegendre);
      }
      p.calc_Ltot();
    }

    //calculate the new equatorial gravity
    for (int count=0; count<p.Nlayer; ++count){
      p.Ulayers[count]=p.calc_V(p.layers[count].a, 0);
      p.Ulayers[count]+=p.calc_Q(p.layers[count].a, 0, count);
    }


    ////////////////////////////////////////////////////////////////////////////////////
    //3) Second major section to iterate to conserve mass and AM
    ///////////////////////////////////////////////////////////////////////////////////

    ////////////////////////////////////////////////
    //Select mass conservation option
    if (params.flag_Mconc==0){
      //do nothing, your job here is done
      if (params.flag_Lconc!=0){
	if (params.flag_verbosity!=0){
	  std::cerr << "Lconc!=0 and Mconc=0 combination not yet programmed"  << std::endl;
	}
	std::exit(1);
      }
    }

    ////////////////////////////////////////////////
    //More advanced Mconc options
    else if (params.flag_Mconc==1 || params.flag_Mconc==2){
      //for these flags we scale either the density or the radius to conserve mass
      
      ////////////////////////////////////////////////////////////////////////////////////
      //4) Loop until the pressure and rotation profile converges
      ///////////////////////////////////////////////////////////////////////////////////

       //set up the column headings for mass iteration
      if (((params.flag_run_mode==0)&&(params.flag_verbosity!=0))||((params.flag_run_mode!=0)&&(params.flag_verbosity>1))){
	std::cout << "\t\t Mass/AM Iteration # \t convergence \t p_core \t a \t omega_rot \t edge corot \t AM error " << std::endl;
      }

      //Need to iterate until the change in central pressure is small
      int counter_M=0;
      double converge_M=1E99;
      double pcore_old=0.0, omega_rot_old=0.0;
      std::vector<double> var_rhocalc=std::vector<double>(2,0.0);
      std::vector<std::string> var_in_rhocalc=std::vector<std::string>(2,"");
      std::vector<std::string> var_out_rhocalc=std::vector<std::string>(5,"");
      var_out_rhocalc[0]="rho";
      while ((converge_M>params.toll) && (counter_M<params.xi_nint_max))
	{
	  ++counter_M;

	  ////////////////////////////////////////////////////////////////////////////////////
	  //4a) Find the pressure in the planet and the corresponding density

	  //In these flags we first must calculate the pressure to find the density
	  p.press[0]=p.pmin;
	  for (int count=1; count<p.Nlayer; ++count){
	    p.press[count]=p.press[count-1]+p.real_rho[count-1]*(p.Ulayers[count]-p.Ulayers[count-1]);
	  }

	  //and find the core potential and pressure
	  p.Ucore=p.calc_V(0.0, 0);
	  p.pcore=p.press[p.Nlayer-1]+p.real_rho[p.Nlayer-1]*(p.Ucore-p.Ulayers[p.Nlayer-1]);

	  //Now use the pressure and thermal profile to recalculate the density
	  //Do separately for each layer to allow layers to have different thermal profiles
	  int Ntemp=0;
	  for (int kk=0; kk<p.Nmaterial; ++kk){
	    switch(p.thermo_profiles[kk].flag_type)
	      {
	      case 0://If the thermal profile is given as a rho-p relation as the EOS
		{
		  //Pressure is calculated as the average of the two neighbouring zone
		  var_in_rhocalc[0]="p";
		  var_in_rhocalc[1]="";
		  if (kk==(p.Nmaterial-1)){
		      for (int count=Ntemp; count<Ntemp+p.material_lay[kk]-1; ++count){
			var_rhocalc[0]=0.5*(p.press[count]+p.press[count+1]);
			p.real_rho[count]=p.materials[p.flag_material[count]].calc_var(
			  var_rhocalc,var_in_rhocalc,var_out_rhocalc,
			  true,params.flag_verbosity)[0];
		      }
		      var_rhocalc[0]=0.5*(p.press[p.Nlayer-1]+p.pcore);
		      p.real_rho[p.Nlayer-1]=p.materials[p.flag_material[p.Nlayer-1]].calc_var(
			var_rhocalc,var_in_rhocalc,var_out_rhocalc,
			true,params.flag_verbosity)[0];
		    }
		  else {
		    for (int count=Ntemp; count<Ntemp+p.material_lay[kk]; ++count){
		      var_rhocalc[0]=0.5*(p.press[count]+p.press[count+1]);
		      p.real_rho[count]=p.materials[p.flag_material[count]].calc_var(
			var_rhocalc,var_in_rhocalc,var_out_rhocalc,
			true,params.flag_verbosity)[0];
		    }
		  }

		  Ntemp+=p.material_lay[kk];
		  break;
		}
	      case 1: //If the profiles are given as M-S relations
		{

		  // // XXXXXX
		  // // Currently forcing this function to test before read in
		  // if ((counter==1)&(counter_M==1)){
		  //   p.thermo_profiles.resize(p.Nmaterial);
		  //   p.thermo_profiles.at(0).m.resize(3,1.0);
		  //   p.thermo_profiles.at(0).m[0]=0.0;
		  //   p.thermo_profiles.at(0).m[1]=0.5;
		  //   p.thermo_profiles.at(0).S.resize(3,5.0E3);
		  //   p.thermo_profiles.at(0).S[0]=4.0E3;
		  //   p.thermo_profiles.at(0).S[1]=7.0E3;


		  //   p.thermo_profiles.at(1).m.resize(3,1.0);
		  //   p.thermo_profiles.at(1).m[0]=0.0;
		  //   p.thermo_profiles.at(1).m[1]=0.5;
		  //   p.thermo_profiles.at(1).S.resize(3,1.5E3);

		  //   if (kk==0){
		  //     std::string GEOS_fo_fname="/Users/vq21447/Dropbox/Research/Code_repository/EOS/Gadget_EOS_forsterite.txt";
		  //     p.materials[0].flag_EOS=2;
		  //     p.materials[0].read_EOSfile(GEOS_fo_fname, "");
		  //   }
		  //   else {
		  //     std::string GEOS_Fe_fname="/Users/vq21447/Dropbox/Research/Code_repository/EOS/Gadget_Fe_EOS.txt";
		  //     p.materials[1].flag_EOS=2;
		  //     p.materials[1].read_EOSfile(GEOS_Fe_fname, "");
		  //   }
		  // }

		  // //XXXXXXX

		  
		  var_in_rhocalc[0]="p";
		  var_in_rhocalc[1]="S";

		  p.calc_Mint_material();
		  if (kk==(p.Nmaterial-1)){
		    for (int count=Ntemp; count<Ntemp+p.material_lay[kk]-1; ++count){
		      
		      var_rhocalc[0]=0.5*(p.press[count]+p.press[count+1]);
		      
		      if (p.flag_material[count]==p.flag_material[count+1]){
			var_rhocalc[1]=p.thermo_profiles.at(p.flag_material[count]).calc_S_flag1(0.5*(p.Mint_material[count]+p.Mint_material[count+1]));
		      }
		      else {
			var_rhocalc[1]=p.thermo_profiles.at(p.flag_material[count]).calc_S_flag1(0.5*(p.Mint_material[count]+1.0));
		      }
		      p.real_rho[count]=p.materials.at(p.flag_material[count]).calc_var(
			var_rhocalc,var_in_rhocalc,var_out_rhocalc,
			true,params.flag_verbosity)[0];
		    }

		    var_rhocalc[0]=0.5*(p.press[p.Nlayer-1]+p.pcore);
		    var_rhocalc[1]=p.thermo_profiles.at(p.flag_material[p.Nlayer-1]).calc_S_flag1(0.5*(p.Mint_material[p.Nlayer-1]+1.0));
		    p.real_rho[p.Nlayer-1]=p.materials.at(p.flag_material[p.Nlayer-1]).calc_var(
		      var_rhocalc,var_in_rhocalc,var_out_rhocalc,
		      true,params.flag_verbosity)[0];
		
		  }
		  else {
		    for (int count=Ntemp; count<Ntemp+p.material_lay[kk]; ++count){
		      var_rhocalc[0]=0.5*(p.press[count]+p.press[count+1]);
		      if (p.flag_material[count]==p.flag_material[count+1]){
			var_rhocalc[1]=p.thermo_profiles.at(p.flag_material[count]).calc_S_flag1(0.5*(p.Mint_material[count]+p.Mint_material[count+1]));
		      }
		      else {
			var_rhocalc[1]=p.thermo_profiles.at(p.flag_material[count]).calc_S_flag1(0.5*(p.Mint_material[count]+1.0));
		      }
		      p.real_rho[count]=p.materials.at(p.flag_material[count]).calc_var(
			var_rhocalc,var_in_rhocalc,var_out_rhocalc,
			true,params.flag_verbosity)[0];
		    }
		
		    
		  }

		  Ntemp+=p.material_lay[kk];
		  break;
		}
	      default:
		{
		  throw std::runtime_error("Unknown thermal profile flag "+
					   std::to_string(p.thermo_profiles[kk].flag_type)+
					   " for material "+std::to_string(kk));
		}
	      }
	  }
	  
	  //Distribute the density over the layers
	  p.layers[0].rho=p.real_rho[0];
	  for (int count=1; count<p.Nlayer; ++count){
	    p.layers[count].rho=p.real_rho[count]-p.real_rho[count-1];
	  }

	  
	  ////////////////////////////////////////////////////////////////////////////////////
	  //4a) Mass conservation by scaling density
	  
	  //Now these conservation options split
	  if (params.flag_Mconc==1){
	    //In this case we now scale the densities to give the total mass
	    //There is a separate scaling factor for each material layer
	    std::vector<double> rho_scale;
	    std::vector<int>::iterator pos;
	    double temp_denominator, temp_numerator;
	    int inside=0, outside=0;
	    rho_scale.resize(p.Nmaterial);
	    //loop over all materials
	    for (int count=0; count<p.Nmaterial; ++count)
	      {
		//find the zones inside of the material
		pos=std::find(p.flag_material.begin(), p.flag_material.end(), count+1);
		inside=std::distance(p.flag_material.begin(), pos);
		
		//Now find the mass of all the material in the range for that material
		temp_numerator=p.M_materials[count];
		//loop over all layers and calculate the numerator
		for (int i=0; i<p.Nlayer; ++i){
		  if (p.flag_material[i]<count){
		    if (inside==p.layers.size()) {
		      temp_numerator+=-rho_scale[p.flag_material[i]]*p.layers[i].rho*
			(p.layers[outside].Vol);
		    }
		    else {
		      temp_numerator+=-rho_scale[p.flag_material[i]]*p.layers[i].rho*
			(p.layers[outside].Vol-p.layers[inside].Vol);
		    }
		  }
		}
		
		//loop to find the denominator
		temp_denominator=0.0;
		for (int i=outside; i<inside; ++i){
		  if (inside==p.layers.size()) {
		    temp_denominator+=p.layers[i].rho*p.layers[i].Vol;
		  }
		  else {
		    temp_denominator+=p.layers[i].rho*(p.layers[i].Vol-p.layers[inside].Vol);
		  }
		}
		//calculate the scaling factor
		rho_scale[count]=temp_numerator/temp_denominator;
		
		//Move inside to outside
		outside=inside;
	      }

	    //Now use the scales to scale the density of each layer
	    for (int count=0; count<p.Nlayer; ++count){
	      p.layers[count].rho=p.layers[count].rho*rho_scale[p.flag_material[count]];
	    }
	    
	    //recalculate the real_rho
	    double temp=0.0;
	    for (int count=0; count<p.Nlayer; ++count){
	      //sum over the layers to find the 'real' density
	      temp+=p.layers[count].rho;
	      p.real_rho[count]=temp;
	    }
	    
	  }

	  ////////////////////////////////////////////////////////////////////////////////////
	  //4b) Mass conservation by scaling radius
	  
	  else {
	    //In this case we change the radii to conserve mass
	    //There is a separate scaling factor for each material layer
	    std::vector<double> a_scale;
	    std::vector<int>::iterator pos;
	    double temp_denominator, temp_numerator;
	    int inside=0, outside=0;
	    a_scale.resize(p.Nmaterial);
	    //loop over all materials
	    for (int count=p.Nmaterial-1; count>=0; --count)
	      {
		//find the zones inside of the material
		pos=std::find(p.flag_material.begin(), p.flag_material.end(), count+1);
		inside=std::distance(p.flag_material.begin(), pos);
		pos=std::find(p.flag_material.begin(), p.flag_material.end(), count);
		outside=std::distance(p.flag_material.begin(), pos);
		
		
		//Now find the mass of all the material in the range for that material
		temp_numerator=p.M_materials[count];
		//loop over all layers and calculate the numerator
		if (inside==p.layers.size()) {
		  //Do nothing the mass is the entire numerator
		}
		else {
		  for (int i=0; i<inside; ++i){
		    temp_numerator+=a_scale[count+1]*p.layers[i].rho*p.layers[inside].Vol;
		  }  
		}
		
		//loop to find the denominator
		temp_denominator=0.0;
		for (int i=0; i<outside; ++i){
		  temp_denominator+=p.layers[i].rho*p.layers[outside].Vol;
		}
		for (int i=outside; i<inside; ++i){
		  temp_denominator+=p.layers[i].rho*p.layers[i].Vol;
		}
		//calculate the scaling factor
		a_scale[count]=temp_numerator/temp_denominator;
	      }
	    
	    //Now use the scales to scale the radius of each layer
	    for (int count=0; count<p.Nlayer; ++count){
	      p.layers[count].a=p.layers[count].a*pow(a_scale[p.flag_material[count]], (1.0/3.0));
	      p.layers[count].b=p.layers[count].xi[p.Nmu-1]*p.layers[count].a;
	    }
	    p.amax=p.layers[0].a;
	    

	    //check to see if the radii are crossing and if they are correct
	    for (int count=1; count<p.Nlayer; ++count){
	      if (p.layers[count].a >= p.layers[count-1].a)
		{
		  //std::cerr << "radii crossing " << count << " " << p.layers[count].a << " " << p.layers[count-1].a << std::endl;
		  for (int i=0; i<count; ++i){
		    p.layers[i].a=p.layers[i].a+1.005*(p.layers[count].a-p.layers[count-1].a);
		    //std::cerr << "radii crossing " << count << " " << p.layers[count].a << " " << p.layers[count-1].a << std::endl;
		    //std::exit(5);
		  }
		}
	    }

	    //Ensure there isn't a large gap between layers
	    int temp_int=p.Nlayer-1;
	    //for all layer boundaries
	    for (int count=p.Nmaterial-1; count>=1; --count){
	      //test to see if the gap over the material interface is too large compared 
	      temp_int-=p.material_lay[count];
	      double dif_bnd, dif_upper;
	      dif_bnd=p.layers[temp_int].a-p.layers[temp_int+1].a; //boundary gap
	      dif_upper=p.layers[temp_int-1].a-p.layers[temp_int].a; //normal gap for next layer
	      if (dif_bnd>1.05*dif_upper)
		{
		  //If the gap is large then move material in outer layers inwards
		  for (int i=0; i<=temp_int; ++i){
		    p.layers[i].a=p.layers[i].a-(dif_bnd-dif_upper);
		  }
		}
	    }

	    //reassign the b and amax
	    for (int count=0; count<p.Nlayer; ++count){
	      p.layers[count].b=p.layers[count].xi[p.Nmu-1]*p.layers[count].a;
	    }
	    p.amax=p.layers[0].a;
	    
	      
	  } //out of split for different options for mass conservation
	  
	  ////////////////////////////////////////////////////////////////////////////////////
	  //4c) Redefine the properties of the planet
	  
	  //now recalculate the planetary properties
	  for (int count=0; count<p.Nlayer; ++count){
	    p.layers[count].calc_Mbar(p.Plegendre);
	    //std::cout << "Mbar " << p.layers[count].Mbar << std::endl;
	    p.layers[count].calc_M();
	  }
	  //total mass
	  p.calc_Mtot();
	  
	  //Recalculate the precalc values and J's, I's etc.
	  for (int count=0; count<p.Nlayer; ++count){
	    //precompute values
	    p.layers[count].precalc_Nbar(p.Plegendre);
	    p.layers[count].precalc_Kbar(p.Plegendre); 
	    //body constants
	    p.layers[count].calc_I(p.Plegendre);    
	    p.layers[count].calc_Js(p.Plegendre);
	  }

	  //For a fixed rotation rate, calculate the AM of the updated structure
	  if (params.flag_Lconc==0){
	    p.calc_Ltot();
	  }

	  //calculate the new equatorial gravity
	  for (int count=0; count<p.Nlayer; ++count){
	    p.Ulayers[count]=p.calc_V(p.layers[count].a, 0);
	    p.Ulayers[count]+=p.calc_Q(p.layers[count].a, 0, count);
	  }

	  ////////////////////////////////////////////////////////////////////////////////////////
	  //4d) Do the AM conservation

	  //index of last corotating layer defined here for printing purposes
	  int ind_orb=0;

	  //////////////////////////////
	  //if no AM conserve just do nothing
	  if (params.flag_Lconc==0){
	    //Do nothing the omega will not change 

	  }

	  //////////////////////////////
	  //else find the omega_rot that conserves AM
	  else if (params.flag_Lconc==1){
	    //We need to iterate to conserve AM
	 
	    //Sum the contributions to the moment of inertia
	    double temp_I1=0.0;
	    for (int count=0; count<p.Nlayer; ++count){
	      temp_I1+=p.layers[count].I;
	    }

	    //find the new omega_rot and assign to all the corotating shells
	    p.omega_rot=(p.Ltot_tar)/temp_I1;
	    for (int count=0; count<p.Nlayer; ++count){
	      p.layers[count].omega=p.omega_rot;
	    }

	    //calculate the new AM of the planet
	    p.calc_Ltot();
	    
	    //Finally then update the equatorial potentials
	    for (int count=0; count<p.Nlayer; ++count){
	      p.Ulayers[count]=p.calc_V(p.layers[count].a, 0);
	      p.Ulayers[count]+=p.calc_Q(p.layers[count].a, 0, count);
	    }
	    
	  }
	  else {
	    std::cerr << "Error in input. Unrecognised Lconc flag" << std::endl;
	    std::exit(1);
	  }
	 
	  
	  ////////////////////////////////////////////////////////////////////////////////////////
	  //4e) Calculate the convergence and loop

	  converge_M=std::abs((pcore_old-p.pcore)/p.pcore);

	  pcore_old=p.pcore;
	  omega_rot_old=p.omega_rot;

	  if (((params.flag_run_mode==0)&&(params.flag_verbosity!=0))||((params.flag_run_mode!=0)&&(params.flag_verbosity>1))){
	    std::cout << "\t \t \t" << counter_M << "\t" << converge_M << "\t" << pcore_old << "\t" << p.amax << "\t" << omega_rot_old << "\t" << ind_orb << "\t" << (p.Ltot-p.Ltot_tar)/p.Ltot_tar << std::endl;
	  }
	}
	if ((!std::isfinite(converge_M))||(converge_M>params.toll)){
	  throw iteration_convergence_error("Mass/AM iteration did not converge");
	}

    }
    else {
      std::cerr << "Error in input. Unrecognised Mconc flag" << std::endl;
      std::exit(1);
    }
    
    
    ////////////////////////////////////////////////////////////////////////////////////////
    //Calculate the convergence
    std::vector<double> temp_U;
    temp_U=VecDoub::VecSubtract(p.Ulayers,Ulayers_old);
    converge=VecDoub::VecSum(temp_U)/(p.Nlayer*p.Ulayers[0]);
    converge=std::abs(converge);
    if (((params.flag_run_mode==0)&&(params.flag_verbosity!=0))||((params.flag_run_mode!=0)&&(params.flag_verbosity>1))){
      std::cout << "\t "<< counter <<"\t" << converge << "\t" << p.amax << "\t" << p.aspect << "\t" << sqrt(1.0-pow(p.aspect,2.0)) << "\t" << sqrt(pow(p.aspect, -2.0)-1) << "\t" << p.omega_rot << "\t" << (p.Mtot-p.Mtot_tar)/p.Mtot_tar << "\t" << (p.Ltot-p.Ltot_tar)/p.Ltot_tar << std::endl;
    }

    //If wanted print the structure after each iteration
    if (params.flag_iter_print==1){
      //calculate the mass and AM distribution
      p.calc_Mout();
      p.calc_Lout();
      p.calc_Js();
      
      //Print out file
      std::ostringstream temp_ostring;
      temp_ostring<<counter; 
      bool flag_final_EOS=!((converge>params.toll)&&(counter<params.nint_max));
      write_binary_structure(p, params, temp_ostring.str(),
			     params.flag_output_format,flag_final_EOS);
    }
    
	    }
  
	if ((!std::isfinite(converge))||(converge>params.toll)){
	  throw iteration_convergence_error("Main structure iteration did not converge");
	}

	//For fixed-density structures, update the pressure profile for the final shape
	if (params.flag_Mconc==0){
	  p.press[0]=p.pmin;
	  for (int count=1; count<p.Nlayer; ++count){
	    p.press[count]=p.press[count-1]+p.real_rho[count-1]*
	      (p.Ulayers[count]-p.Ulayers[count-1]);
	  }

	  //Find the core potential and pressure for the final shape
	  p.Ucore=p.calc_V(0.0, 0);
	  p.pcore=p.press[p.Nlayer-1]+p.real_rho[p.Nlayer-1]*
	    (p.Ucore-p.Ulayers[p.Nlayer-1]);
	}

  //Require a unique in-range density calculation for the final structure
  validate_final_density_EOS(p,params);

  //If not selected to print each iteration print the final structure
  if ((params.flag_iter_print!=1)&(params.flag_run_mode==0)){
    p.calc_Mout();
    p.calc_Lout();
    p.calc_Js();
    std::string temp_name="final";
    write_binary_structure(p, params, temp_name, params.flag_output_format,true);
  }


  // for (int i=0; i<p.Nlayer; i++){
  //   std::cout << i << "\t"<< p.press[i] << "\t" << p.layers.at(i).rho  << "\t" << p.real_rho[i] << "\t" << std::endl;
  // }
}
