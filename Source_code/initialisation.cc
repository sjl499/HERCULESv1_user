//SJL: 10/15
/*
Function that sets up the HERCULES model before itteration
*/

#include "header.h"


void initialisation(planet& p, parameters& param)
{
  if (param.flag_verbosity!=0){
    std::cout << "Intialising " <<  std::endl;
  }
  //Read in the input data from the input file
  //This also reads in the EOS data
  read_input(p, param);

  //std::cout <<param.flag_start << "\t" << param.flag_verbosity << std::endl;
  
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
    read_binary_structure(read_p, read_param, temp_str, temp_int);

    // std::cout << "Hmmm " << std::endl;
    
    // read_param.~parameters();
    // std::cout << "Hmmm " << std::endl;

    // read_p.~planet();
    // std::cout << "Hmmm " << std::endl;

    std::cout<< "Henry " << read_p.Nlayer << " " << read_param.thermo_var_output[0] <<std::endl;
    std::cout << &read_p << " " << &p << std::endl;
    std::cout << &read_param << " " << &param << std::endl;

    //Test to see if the number of layers and mu are the same
    if ((read_p.Nlayer==p.Nlayer) && (read_p.Nmu==p.Nmu)){
      //attribute the necessary components to the structure
      p.omega_rot=read_p.omega_rot;
      p.amax=read_p.amax;
      p.aspect=read_p.aspect;
      p.real_rho=read_p.real_rho;
      p.press=read_p.press;
      p.dpdr=read_p.dpdr;
      p.mu=read_p.mu;

      //for the layers assign the whole layer and correct kmax
      for (int count=0; count<p.Nlayer; ++count){
	p.layers[count].kmax=p.kmax;
	p.layers[count]=read_p.layers[count];
	if (&p.layers[count]==&read_p.layers[count]){
	  std::cout<<"matching location" << std::endl;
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

      std::cout << "Lobster " << p.layers.at(p.Nlayer-1).kmax << std::endl;

      p.calc_Mtot();

      std::cout << "Carbs " << p.Mtot << std::endl;
      p.calc_Ltot();

      std::cout << "Crabs " << p.Ltot << std::endl;
      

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
