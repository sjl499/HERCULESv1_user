//SJL: 10/15
/*
Function that sets up the HERCULES model before iteration
*/

#include "header.h"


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
  if (param.flag_start==0){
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


    //Test to see if the number of layers is the same
    if (read_p.Nlayer==p.Nlayer){
      //attribute the necessary components to the structure
      p.omega_rot=read_p.omega_rot;
      p.amax=read_p.amax;
      p.aspect=read_p.aspect;
      p.real_rho=read_p.real_rho;
      p.press=read_p.press;
      p.dpdr=read_p.dpdr;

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

      //Use the shape and physical state from the start file, but use the
      //harmonic resolution selected for the present calculation
      if ((read_p.kmax!=p.kmax)&&(param.flag_verbosity!=0)){
	std::cout << "\t Start file kmax is " << read_p.kmax
		  << "; using input kmax " << p.kmax << std::endl;
      }
      for (int count=0; count<p.Nlayer; ++count){
	p.layers[count]=read_p.layers[count];
	p.layers[count].mu=p.mu;
	if (interpolate_mu){
	  p.layers[count].xi=interpolate_linear(
	    read_p.layers[count].mu,read_p.layers[count].xi,p.mu);
	}
	p.layers[count].Nmu=p.Nmu;
	p.layers[count].kmax=p.kmax;
	p.layers[count].Js.assign(p.kmax+1,0.0);
	p.layers[count].Nbar_mu.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
	p.layers[count].Kbar_mu.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
	p.layers[count].Nbar_integrand.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
	p.layers[count].Kbar_integrand.assign(p.kmax+1,std::vector<double>(p.Nmu,0.0));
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

    else {
      if (param.flag_verbosity!=0){
	std::cerr << "Error in input. Start file not compatable. Needs to be coded." << std::endl;
      }
      std::exit(1);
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
