//SJL: 10/15
/*
Function that sets up the HERCULES model before iteration
*/

#include "header.h"

namespace {

//Interpolate values sampled on radii ordered from the surface towards the centre
std::vector<double> interpolate_descending_radius(
  const std::vector<double>& source_radius,
  const std::vector<double>& source_values,
  const std::vector<double>& target_radius)
{
  if ((source_radius.size()!=source_values.size())||
      (source_radius.empty())){
    throw std::domain_error("Invalid restart radial-interpolation arrays");
  }

  //A single source surface can only initialise one target surface
  if (source_radius.size()==1){
    if (target_radius.size()!=1){
      throw std::domain_error("Cannot resample a one-layer material in a restart");
    }
    if ((!std::isfinite(source_radius[0]))||(!std::isfinite(source_values[0]))||
        (!std::isfinite(target_radius[0]))){
      throw std::domain_error("Non-finite restart radial-interpolation value");
    }
    return source_values;
  }

  //Check that the input and output radii progress from the surface inwards
  for (int ind=1; ind<static_cast<int>(source_radius.size()); ++ind){
    if ((!std::isfinite(source_radius[ind]))||
        (source_radius[ind]>=source_radius[ind-1])){
      throw std::domain_error("Restart material radii are not strictly decreasing");
    }
  }
  for (int ind=0; ind<static_cast<int>(target_radius.size()); ++ind){
    if ((!std::isfinite(target_radius[ind]))||
        ((ind>0)&&(target_radius[ind]>target_radius[ind-1]))){
      throw std::domain_error("Restart target material radii are not ordered");
    }
  }

  //interpolate_linear uses increasing coordinate arrays, so reverse the radial order
  std::vector<double> source_radius_increasing(
    source_radius.rbegin(),source_radius.rend());
  std::vector<double> source_values_increasing(
    source_values.rbegin(),source_values.rend());
  std::vector<double> target_radius_increasing(
    target_radius.rbegin(),target_radius.rend());
  std::vector<double> values_increasing=interpolate_linear(
    source_radius_increasing,source_values_increasing,target_radius_increasing);

  return std::vector<double>(values_increasing.rbegin(),values_increasing.rend());
}

//Check that material boundaries in the start and current structures correspond
void validate_restart_material_layout(const planet& read_p, const planet& p)
{
  if ((p.Nmaterial<=0)||(read_p.Nmaterial!=p.Nmaterial)){
    throw std::domain_error(
      "Restart requires the same positive number of materials as the start file");
  }
  if ((read_p.material_lay.size()<static_cast<size_t>(p.Nmaterial))||
      (p.material_lay.size()<static_cast<size_t>(p.Nmaterial))||
      (read_p.flag_material.size()!=static_cast<size_t>(read_p.Nlayer))||
      (p.flag_material.size()!=static_cast<size_t>(p.Nlayer))){
    throw std::domain_error("Invalid restart material layout");
  }

  int read_start=0;
  int target_start=0;
  for (int material=0; material<p.Nmaterial; ++material){
    int read_count=read_p.material_lay[material];
    int target_count=p.material_lay[material];
    if ((read_count<=0)||(target_count<=0)||
        (read_start+read_count>read_p.Nlayer)||
        (target_start+target_count>p.Nlayer)){
      throw std::domain_error("Invalid number of layers in restart material");
    }
    for (int ind=0; ind<read_count; ++ind){
      if (read_p.flag_material[read_start+ind]!=material){
        throw std::domain_error("Start-file material ordering does not match input");
      }
    }
    for (int ind=0; ind<target_count; ++ind){
      if (p.flag_material[target_start+ind]!=material){
        throw std::domain_error("Input material ordering is invalid for restart");
      }
    }
    read_start+=read_count;
    target_start+=target_count;
  }
  if ((read_start!=read_p.Nlayer)||(target_start!=p.Nlayer)){
    throw std::domain_error("Restart material layers do not span the full planet");
  }
}

}


void initialisation(planet& p, parameters& param)
{
  if (param.flag_verbosity!=0){
    std::cout << "Initialising " <<  std::endl;
  }
  //Read in the input data from the input file
  //This also reads in the EOS data
  read_input(p, param);
  
  //Initialise the planet depending on start flag
  ////////////////////////////////////////////////////////////////////////
  //1) Start from concentric spheroids
  ////////////////////////////////////////////////////////////////////////
  if (param.flag_start==0 || param.flag_start==2){
    if (param.flag_start==2 && param.flag_Mconc==0){
      std::cerr << "Error in input. Constant material-density initialization "
		<< "requires mass conservation." << std::endl;
      std::exit(1);
    }

    //Initialise the major properties with constant rotation
    p.initialise_ellipsoids(param);
    //Test as to whether to conserve AM
    if (param.flag_Lconc==0)
      {
	
	for (int count=p.Nlayer-1; count>=0; --count){
	  p.layers[count].omega=p.omega_rot;
	}
	//Calculate the AM of the initial fixed-rotation structure
	p.calc_Ltot();
	if (param.flag_verbosity!=0){
	  std::cout << "\t \t Constant rotation with omega = " << p.omega_rot << std::endl;
	}
      }
    else if (param.flag_Lconc==1)
      {
	//Here we assume that the whole body is corotating
	double temp=0.0;
	for (int count=p.Nlayer-1; count>=0; --count){
	  temp+=p.layers[count].I;
	}
	p.omega_rot=p.Ltot/temp;
	for (int count=p.Nlayer-1; count>=0; --count){
	  p.layers[count].omega=p.omega_rot;
	}
	if (param.flag_verbosity!=0){
	  std::cout << "\t \t AM conservation selected"  << std::endl;
	}
      }
    else {
      // Print an error and exit
      if (param.flag_verbosity!=0){
	std::cerr << "Error in input. Unrecognised L conservation flag" << std::endl;
      }
      std::exit(1);
    }
    
  }
  ////////////////////////////////////////////////////////////////////////
  //1) Start from an output file
  ////////////////////////////////////////////////////////////////////////
  else if (param.flag_start==1){
    // Print the initialisation
    if (param.flag_verbosity!=0){
      std::cout << "\t Initialisation by reading start file " << param.start_file <<  " - format flag " << param.flag_format_start_file << std::endl;
    }

    
    //Create new planet and paramter file to read in file
    planet read_p;
    parameters read_param;
    std::string temp_str=param.start_file;
    int temp_int=param.flag_format_start_file;
    read_param.flag_verbosity=1*param.flag_verbosity; //set verbosity
    read_binary_structure(read_p, read_param, temp_str, temp_int);

    //std::cout << param.flag_version << "\t" << read_param.flag_version << std::endl;


    //Check that material boundaries have the same physical meaning
    validate_restart_material_layout(read_p,p);

    {
      //attribute the necessary components to the structure
      p.omega_rot=read_p.omega_rot;
      p.amax=read_p.amax;
      p.aspect=read_p.aspect;

      //Set up the current calculation's mu grid when it differs from the start file
      bool interpolate_mu=(read_p.Nmu!=p.Nmu);
      if (interpolate_mu){
	if ((read_p.Nmu<2)||(p.Nmu<2)){
	  throw std::domain_error("At least two mu points are required for restart interpolation");
	}
	for (int ind=0; ind<p.Nmu; ++ind){
	  p.mu[ind]=static_cast<double>(ind)/(p.Nmu-1);
	}
	if (param.flag_verbosity!=0){
	  std::cout << "\t Start file Nmu is " << read_p.Nmu
		    << "; using input Nmu " << p.Nmu << std::endl;
	}
      }
      else {
	p.mu=read_p.mu;
      }

	//Check whether the requested material grids differ from the start file
	bool layer_counts_differ=(read_p.Nlayer!=p.Nlayer);
	for (int material=0; material<p.Nmaterial; ++material){
	  if (read_p.material_lay[material]!=p.material_lay[material]){
	    layer_counts_differ=true;
	  }
	}
	//Relayer when the grid changes or when explicitly requested by the input file
	bool interpolate_layers=(layer_counts_differ||(param.flag_force_relayer==1));
	if (interpolate_layers&&(param.flag_verbosity!=0)){
	  if (layer_counts_differ){
	    std::cout << "\t Start file layer counts differ; resampling each material"
		      << std::endl;
	  }
	  else {
	    std::cout << "\t Forced relayer requested; resampling each material"
		      << std::endl;
	  }
      }

      //Use the shape and physical state from the start file, but use the
      //harmonic resolution selected for the present calculation
      if ((read_p.kmax!=p.kmax)&&(param.flag_verbosity!=0)){
	std::cout << "\t Start file kmax is " << read_p.kmax
		  << "; using input kmax " << p.kmax << std::endl;
      }
	//When no relayering is needed, retain the start-file radial grid and state
	if (!interpolate_layers){
	  p.real_rho=read_p.real_rho;
	  p.press=read_p.press;
	  p.dpdr=read_p.dpdr;
	}
      for (int count=0; count<p.Nlayer; ++count){
	if (!interpolate_layers){
	  p.layers[count]=read_p.layers[count];
	  p.layers[count].mu=p.mu;
	  if (interpolate_mu){
	    p.layers[count].xi=interpolate_linear(
	      read_p.layers[count].mu,read_p.layers[count].xi,p.mu);
	  }
	}
	p.layers[count].Nmu=p.Nmu;
	p.layers[count].kmax=p.kmax;
	p.layers[count].Js.assign(p.kmax+1,0.0);
	p.layers[count].Nbar_mu.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
	p.layers[count].Kbar_mu.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
	p.layers[count].Nbar_integrand.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
	p.layers[count].Kbar_integrand.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
      }

	//When relayering, make an evenly spaced radial grid in each material
      if (interpolate_layers){
	int read_start=0;
	int target_start=0;
	for (int material=0; material<p.Nmaterial; ++material){
	  int read_count=read_p.material_lay[material];
	  int target_count=p.material_lay[material];
	  std::vector<double> source_radius(read_count);
	  std::vector<double> source_density(read_count);
	  std::vector<double> source_pressure(read_count);
	  std::vector<double> source_dpdr(read_count);
	  std::vector<double> source_omega(read_count);
	  std::vector<double> target_radius(target_count);
	  for (int ind=0; ind<read_count; ++ind){
	    source_radius[ind]=read_p.layers[read_start+ind].a;
	    source_density[ind]=read_p.real_rho[read_start+ind];
	    source_pressure[ind]=read_p.press[read_start+ind];
	    source_dpdr[ind]=read_p.dpdr[read_start+ind];
	    source_omega[ind]=read_p.layers[read_start+ind].omega;
	  }

	  //A one-layer material is represented by its outermost source surface
	  if (target_count==1){
	    target_radius[0]=source_radius[0];
	  }
	  else {
	    for (int ind=0; ind<target_count; ++ind){
	      double fraction=static_cast<double>(ind)/(target_count-1);
	      target_radius[ind]=source_radius[0]+fraction*
		(source_radius[read_count-1]-source_radius[0]);
	    }
	  }

	  std::vector<double> target_density=interpolate_descending_radius(
	    source_radius,source_density,target_radius);
	  std::vector<double> target_pressure=interpolate_descending_radius(
	    source_radius,source_pressure,target_radius);
	  std::vector<double> target_dpdr=interpolate_descending_radius(
	    source_radius,source_dpdr,target_radius);
	  std::vector<double> target_omega=interpolate_descending_radius(
	    source_radius,source_omega,target_radius);

	  //Interpolate the shape first in mu, then between radial surfaces
	  std::vector< std::vector<double> > source_xi(
	    p.Nmu,std::vector<double>(read_count,0.0));
	  for (int ind=0; ind<read_count; ++ind){
	    std::vector<double> xi_at_current_mu=read_p.layers[read_start+ind].xi;
	    if (interpolate_mu){
	      xi_at_current_mu=interpolate_linear(read_p.layers[read_start+ind].mu,
						   xi_at_current_mu,p.mu);
	    }
	    for (int ind_mu=0; ind_mu<p.Nmu; ++ind_mu){
	      source_xi[ind_mu][ind]=xi_at_current_mu[ind_mu];
	    }
	  }

	  for (int ind=0; ind<target_count; ++ind){
	    int target_ind=target_start+ind;
	    p.real_rho[target_ind]=target_density[ind];
	    p.press[target_ind]=target_pressure[ind];
	    p.dpdr[target_ind]=target_dpdr[ind];
	    p.layers[target_ind].a=target_radius[ind];
	    p.layers[target_ind].omega=target_omega[ind];
	    p.layers[target_ind].mu=p.mu;
	    p.layers[target_ind].xi.assign(p.Nmu,0.0);
	  }
	  for (int ind_mu=0; ind_mu<p.Nmu; ++ind_mu){
	    std::vector<double> target_xi=interpolate_descending_radius(
	      source_radius,source_xi[ind_mu],target_radius);
	    for (int ind=0; ind<target_count; ++ind){
	      p.layers[target_start+ind].xi[ind_mu]=target_xi[ind];
	    }
	  }
	  for (int ind=0; ind<target_count; ++ind){
	    int target_ind=target_start+ind;
	    p.layers[target_ind].b=p.layers[target_ind].a*
	      p.layers[target_ind].xi[p.Nmu-1];
	  }

	  read_start+=read_count;
	  target_start+=target_count;
	}

	//Convert the interpolated cumulative density into spheroid density increments
	for (int count=0; count<p.Nlayer; ++count){
	  p.layers[count].rho=p.real_rho[count]-
	    ((count==0) ? 0.0 : p.real_rho[count-1]);
	}
      }

      //now precompute the various parameters
      p.precalc_Plegendre();
      for (int count=0; count<p.Nlayer; ++count){
	//precompute values
	p.layers[count].calc_Mbar(p.Plegendre);
	p.layers[count].calc_M();
	p.layers[count].precalc_Nbar(p.Plegendre);
	p.layers[count].precalc_Kbar(p.Plegendre); 
	
	//body constants
	p.layers[count].calc_I(p.Plegendre);    
	p.layers[count].calc_Js(p.Plegendre);
      }

      p.calc_Mtot();
      p.calc_Ltot();
      
    }
  }
  else {
    // Print an error and exit
    if (param.flag_verbosity!=0){
      std::cerr << "Error in input. Unrecognised start flag" << std::endl;
    }
    std::exit(1);
  }

  //std::cout << "Counter " << p.Nlayer  << std::endl;

  for (int count=0; count<p.Nlayer; ++count){
    //std::cout << "Classic " << count << std::endl;
    p.Ulayers[count]=p.calc_V(p.layers[count].a, 0);
    //std::cout << "Timber " << count << std::endl;
    p.Ulayers[count]+=p.calc_Q(p.layers[count].a, 0, count);
    //std::cout << "Lacing" << std::endl;
  }
  //std::cout << "Sled" << std::endl;
  if (param.flag_verbosity!=0){
    std::cout << "\t Initialisation complete" <<std::endl;
  }
}
