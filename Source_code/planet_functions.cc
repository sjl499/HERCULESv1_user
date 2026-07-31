//SJL: 11/15 
/*
Function for the planet class in HERCULES
 */

#include "header.h"

//Constuctor and desctructor
       //planet::planet(){
       //}
// planet::~planet(){
//   for (int count=0;count<Nlayer;++count){
//     layers[count].~concentric_layer();
//   }
//   for (int count=0;count<Nmaterial;++count){
//     materials[count].~EOS();
//     thermo_profiles[count].~thermo_profile();
//   }
// }

////////////////////////////////////////////////////
//Function to precompute the array of Legendre polynomials
void planet::precalc_Plegendre()
{
  for (int k=0; k<(kmax+1); ++k){
    for (int i=0; i<Nmu-1; ++i){
      Plegendre[k][i]=boost::math::legendre_p(2*k,mu[i]);
    }						
    Plegendre[k][Nmu-1]=1.0;
  }
}

////////////////////////////////////////////////////
//Function to initialise a planet with ellipsoidal shells
void planet::initialise_ellipsoids(parameters& params)
{

  if (params.flag_verbosity!=0){
    std::cout<< "\t Initialising with ellipsoids"  << std::endl;

    //define the mu points to use
  //For now assume linearly spaced in mu
    std::cout<< "\t \t Using evenly spaced mu points"  << std::endl;
  }
  for (int count=0; count<Nmu; ++count){
    mu[count]=static_cast<double>(count)/(Nmu-1);
  }

  //Now precompute the Legendre polynomials at the mu points
  precalc_Plegendre();

  //Loop over each layer to set raddi, omega
  double Vtot=0.0;
  int counter=Nlayer-1;
  double temp_r=0.0; //Temp array to work outwards in radii
  double Deltar;
  
  //loop over each material
  for (int i=Nmaterial-1; i>=0; --i){
    Deltar=(layers[counter-material_lay[i]+1].a-temp_r)/material_lay[i]; //radius gap between layers
    //Then loop over each layer in a material
    for (int count=counter; count>=counter-material_lay[i]+1; --count){
      //calcuate the equatorial and polar radii
      temp_r+=Deltar;
      layers[count].a=temp_r;
      layers[count].b=temp_r*aspect;
      
      //set up the raay of mu and xi's
      layers[count].mu=mu;
      for (int i=0; i<Nmu; ++i){
	layers[count].xi[i]=layers[count].b/(sqrt(pow(layers[count].a*mu[i],2.0)+pow(layers[count].b,2.0)-pow(layers[count].b*mu[i],2.0)));
      }
      
      //Calculate the volume
      layers[count].Vol=(4.0*M_PI/3.0)*layers[count].b*pow(layers[count].a,2.0); 
      Vtot+=layers[count].Vol;
      
      //set constant rotation
      layers[count].omega=omega_rot;
      
      //set the Nmu, kmax
      layers[count].Nmu=Nmu;
      layers[count].kmax=kmax;

    }
    counter-=material_lay[i];
  }

  //Assign the densities depending on the Mconc flag
  double temp_M;
  if (params.flag_Mconc==0){
    //For constant density assign the density and reassign the masses

    //Loop over to assign the density and mass to layers
    temp_M=0.0;
    for (int i=0; i<Nlayer; ++i){
      layers[i].rho=ref_rho;
      layers[i].M=layers[i].Vol*ref_rho;
      temp_M+=layers[i].M;
    }
    Mtot=temp_M;
  }
  
  else if ((params.flag_Mconc==1 || params.flag_Mconc==2) && params.flag_start==2){
    //Assign constant absolute density to each material layer
    double rho_outside=0.0;
    int outside=0;
    for (int count=0; count<Nmaterial; ++count){
      //Find the index of the layer on the inside of the material
      std::vector<int>::iterator pos;
      pos=std::find(flag_material.begin(), flag_material.end(), count+1);
      int inside=std::distance(flag_material.begin(), pos);

      //Find the volume occupied by this material
      double Vinside=(inside==static_cast<int>(layers.size()))
	? 0.0 : layers[inside].Vol;
      double Vmaterial=layers[outside].Vol-Vinside;
      if (!std::isfinite(Vmaterial) || Vmaterial<=0.0 ||
	  !std::isfinite(M_materials[count]) || M_materials[count]<=0.0){
	std::cerr << "Error in input. Invalid material mass or volume for "
	  << "constant material-density initialization." << std::endl;
	std::exit(1);
      }

      //Find the absolute density and its contrast with the outer material
      double rho_material=M_materials[count]/Vmaterial;
      double rho_increment=rho_material-rho_outside;

      //Set zero density increments inside this material layer
      for (int i=outside; i<inside; ++i){
	layers[i].rho=0.0;
	layers[i].M=0.0;
      }

      //Assign the material density contrast to the outermost spheroid
      layers[outside].rho=rho_increment;
      layers[outside].M=layers[outside].Vol*rho_increment;

      //Move inside to the next material layer
      rho_outside=rho_material;
      outside=inside;
    }
  }

  else if (params.flag_Mconc==1 || params.flag_Mconc==2){
    //Assign the density of layers depending on the mass of each material layer
    //Note in this section M is a proxy for volume
    std::vector<double> rho_materials;
    rho_materials.resize(Nmaterial);
    std::vector<int>::iterator pos;
    double temp_V;
    int inside=0, outside=0;
    for (int count=0; count<Nmaterial; ++count){
      //Find the index of the layer on the outside of the material
      pos=std::find(flag_material.begin(), flag_material.end(), count+1);
      inside=std::distance(flag_material.begin(), pos);
      
      //Now find the mass of all the material in the range for that material
      temp_M=M_materials[count];
      //loop over all layers and add mass if nesc.
      for (int i=0; i<Nlayer; ++i){
	if (flag_material[i]<count){
	  if (inside==layers.size()) {
	    temp_M+=-rho_materials[flag_material[i]]*(layers[outside].Vol);
	  }
	  else {
	    temp_M+=-rho_materials[flag_material[i]]*(layers[outside].Vol-layers[inside].Vol);
	  }
	}
      }
      
      //find the volume within a material
      temp_V=0.0;
      for (int i=outside; i<inside; ++i){
	if (inside==layers.size()) {
	  temp_V+=layers[i].Vol;
	}
	else {
	  temp_V+=layers[i].Vol-layers[inside].Vol;
	}
      }
      
      //Then find the density
      rho_materials[count]=temp_M/temp_V;
      
      //Loop over to assign the density and mass to layers
      for (int i=outside; i<inside; ++i){
	layers[i].rho=rho_materials[count];
	layers[i].M=layers[i].Vol*rho_materials[count];
      }
      
      //Move inside to outside
      outside=inside;
    }
  }
  else {
    std::cerr << "Error in input. Unrecognised Mconc flag." << std::endl;
    std::exit(1);
  }
  
  
  //Loop over the layers to assign real density
  double temp=0.0;
  for (int count=0; count<Nlayer; ++count){
    //sum over the layers to find the 'real' density
    temp+=layers[count].rho;
    real_rho[count]=temp;
  }

  if (params.flag_verbosity!=0){
    std::cout<< "\t \t Min density " << real_rho[0] << "(SI)" << std::endl;
    std::cout<< "\t \t Max density " << real_rho[Nlayer-1] << "(SI)" << std::endl;
  }

  //Calculate the precalc values and J's, I's etc.
  for (int count=0; count<Nlayer; ++count){
    //precompute values
    layers[count].calc_Mbar(Plegendre);
    layers[count].precalc_Nbar(Plegendre);
    layers[count].precalc_Kbar(Plegendre); 

    //body constants
    layers[count].calc_I(Plegendre);    
    layers[count].calc_Js(Plegendre);

    /*
    //////TEST///////
    //Test the Js
    double temp_l;
    std::cout << "testing Js" <<std::endl;
    for (int k=0; k<(kmax+1); ++k){
      temp_l=pow(aspect, -2)-1.0;
      std::cout << (layers[count].Js[k]-3.0*pow(-1, 1+k)*pow((temp_l/(1.0+temp_l)),k)/((2.0*k+1.0)*(2.0*k+3.0)))/(3.0*pow(-1, 1+k)*pow((temp_l/(1.0+temp_l)),k)/((2.0*k+1.0)*(2.0*k+3.0))) << std::endl;
      //std::cout << k*2 << " " << layers[count].Js[k] << std::endl;
      //std::cout << pow(-1, 1+k) << std::endl;
    }
    std::cout << "testing Js over" <<std::endl;
    */
  }

  //Calculate the angular momentum and mass distribution
  calc_Mout();
  calc_Lout();
  calc_Js();
  calc_Mint_material();

}

//////////////////////////////////////////////////////
//Function to calculate the gravitational potential at a single point
double planet::calc_V(double calc_r, int ind_mu)
{
  
  //Initialise the potential
  double V=0.0;
  //loop over all the layers and test which regime 
  for (int i=0; i<Nlayer; ++i){
    if (calc_r>=layers[i].a){
      //std::cout << "RegIV" << std::endl;
      V+=layers[i].calc_VRegIV(Plegendre, calc_r, ind_mu );
    }
    else if (calc_r<=layers[i].b){
      //std::cout << "RegI" << std::endl;
      V+=layers[i].calc_VRegI(Plegendre, calc_r, ind_mu );
    }
    else {
      //std::cout << "RegII" << std::endl;
      V+=layers[i].calc_VRegII(Plegendre, calc_r, ind_mu);
    }
  }

  return V;
}

//////////////////////////////////////////////////////
//Function to calculate the rotational potential at a single point
double planet::calc_Q(double calc_r, int ind_mu, int ind_layer)
{
  //Initialise the potential
  double Q=0.0;

  Q=(pow(calc_r,2.0)*pow(layers[ind_layer].omega,2)*(1.0-Plegendre[1][ind_mu]))/3.0;

  return Q;
  
}

//////////////////////////////////////////////////////
//Function to calculate the value of the iterative equation
 double planet::calc_X(double calc_r, int ind_mu, int ind_layer)
 {
   double X;
   double temp;
   //gravitational potential
   X=calc_V(calc_r, ind_mu);
   //rotational potential
   temp=calc_Q(calc_r, ind_mu, ind_layer);
   X+=temp;
   //subtract potential needed
   X-=Ulayers[ind_layer];
   
   return X;
 }


///////////////////////////////////////////////////////
//Function to calculate the mass of the planet from the layers
void planet::calc_Mtot()
{
  double temp_Mtot=0.0;

  for (int count=0; count<Nlayer; ++count){
    temp_Mtot+=layers[count].M;
    }
  Mtot=temp_Mtot;
}

///////////////////////////////////////////////////////
//Function to calculate the AM of the planet
void planet::calc_Ltot()
{
  double temp_Ltot=0.0;

  //No angular momentum for a planet with no layers
  if (Nlayer==0){
    Ltot=0.0;
    return;
  }

  //Loop over all layers other than the innermost layer
  for (int count=0; count<Nlayer-1; ++count){
    //Use density-independent moments of inertia to avoid division by small density increments
    temp_Ltot+=real_rho[count]*(layers[count].Ibar-layers[count+1].Ibar)*layers[count].omega;
  }
  //Add the angular momentum of the innermost layer
  temp_Ltot+=real_rho[Nlayer-1]*layers[Nlayer-1].Ibar*layers[Nlayer-1].omega;
  
  Ltot=temp_Ltot;
}


///////////////////////////////////////////////////////
//Function to calculate the mass beyond the equatorial radii of each layer
void planet::calc_Mout()
{
  //loop over all the layers
  //Outermost layer is easy
  Mout[0]=0.0;
  for (int count=1; count<Nlayer; ++count){
    Mout[count]=0.0;
    //loop over all layers outside the current layer
    for (int i=0; i<count; ++i){
      //Find the value of mu_c by looping over all mu to find mu above it
      double mu_c=0.0;
      int ind_mu_c=0;
      while ((layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)))>(layers[count].a/layers[i].a)){
	++ind_mu_c;
      }
      ind_mu_c-=1;
      //now linearly interpolate to find mu_c and xi_c
      if (ind_mu_c==Nmu-2){
	mu_c=mu[ind_mu_c]+((layers[count].a/layers[i].a)-layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)))
	  *(mu[ind_mu_c+1]-mu[ind_mu_c])/
	  (- layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)));
      }
      else {
	mu_c=mu[ind_mu_c]+((layers[count].a/layers[i].a)-layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)))
	  *(mu[ind_mu_c+1]-mu[ind_mu_c])/
	  (layers[i].xi[ind_mu_c+1]*sqrt(1-pow(mu[ind_mu_c+1],2.0)) - layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)));
      }
      
      //Integrate Kbar to find the first term
      std::vector<double> integrand_extra(2);
      double Mout_temp=0.0;
      integrand_extra[0]=layers[i].Kbar_integrand[0][ind_mu_c];
      integrand_extra[1]=pow((layers[count].a/layers[i].a)/(sqrt(1-pow(mu_c,2.0))),3.0);
      
      //add the second term and multiply by constants
      Mout_temp=pow(layers[i].a,3.0)*(layers[i].Kbar_mu[0][ind_mu_c]+integrate(integrand_extra, (mu_c-mu[ind_mu_c]), 0, 1));
      Mout_temp-=pow(layers[count].a,3.0)*mu_c/(sqrt(1-pow(mu_c,2.0)));
      Mout[count]+=Mout_temp*layers[i].rho*4.0*M_PI/3.0;
    }

    //std::cout << "Mass outside " << layers[count].a << "\t" << Mout[count] << std::endl;
  }
}


///////////////////////////////////////////////////////
//Function to calculate the AM beyond the equatorial radii of each layer
void planet::calc_Lout()
{
  //loop over all the layers
  //Outermost layer is easy
  Lout[0]=0.0;
  for (int count=1; count<Nlayer; ++count){
    Lout[count]=0.0;
    //loop over all layers outside the current layer
    for (int i=0; i<count; ++i){
      //Find the value of mu_c by looping over all mu to find mu above it
      //Also calculate the integrand for each point 
      double mu_c=0.0;
      int ind_mu_c=0;
      std::vector<double> integrand;
      integrand.resize(Nmu);
      while ((layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)))>(layers[count].a/layers[i].a)){
	integrand[ind_mu_c]=(1-pow(mu[ind_mu_c],2.0))*
	  (pow(layers[i].xi[ind_mu_c]*layers[i].a,5.0)-
	   pow(std::max(layers[i+1].xi[ind_mu_c]*layers[i+1].a,(layers[count].a/sqrt(1-pow(mu[ind_mu_c],2.0)))),5.0));
	++ind_mu_c;
      }
      ind_mu_c-=1;
      //now linearly interpolate to find mu_c
      if (ind_mu_c==Nmu-2){
	mu_c=mu[ind_mu_c]+((layers[count].a/layers[i].a)-layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)))
	  *(mu[ind_mu_c+1]-mu[ind_mu_c])/
	  (-layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)));
      }
      else {
	mu_c=mu[ind_mu_c]+((layers[count].a/layers[i].a)-layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)))
	  *(mu[ind_mu_c+1]-mu[ind_mu_c])/
	  (layers[i].xi[ind_mu_c+1]*sqrt(1-pow(mu[ind_mu_c+1],2.0)) - layers[i].xi[ind_mu_c]*sqrt(1-pow(mu[ind_mu_c],2.0)));
      }
      
      //Integrate to find the first term
      std::vector<double> integrand_extra(2);
      double Lout_temp=0.0;
      integrand_extra[0]=integrand[ind_mu_c];
      integrand_extra[1]=0.0;
      
      //Integrate and multiply by constants
      Lout_temp=(integrate(integrand, 1.0/(Nmu-1), 0, ind_mu_c)+integrate(integrand_extra, (mu_c-mu[ind_mu_c]), 0, 1));
      Lout[count]+=Lout_temp*real_rho[i]*layers[i].omega*4.0*M_PI/5.0;

    }

  }
  
}


///////////////////////////////////////////////////////
//Function to calculate the gravitational moments of the whole body
void planet::calc_Js()
{
  for (int k=0; k<kmax+1; ++k){
    Js[k]=0.0;
    for (int i=0; i<Nlayer; ++i){
      Js[k]+=layers[i].M*pow(layers[i].a,2.0*k)*layers[i].Js[k];
    }
    Js[k]/=(Mtot*pow(amax, 2.0*k));
  }
}


///////////////////////////////////////////////////////
//Function to calculate the fraction of a material outwards in each layer
void planet::calc_Mint_material()
{
  
  int inside=0, outside=0;
  std::vector<int>::iterator pos;
  double M_materials_temp=0.0;

  //Loop over each material
  for (int i=0; i<Nmaterial; i++)
    {
      //Find the extent of each material
      pos=std::find(flag_material.begin(), flag_material.end(), i+1);
      inside=std::distance(flag_material.begin(), pos);
      pos=std::find(flag_material.begin(), flag_material.end(), i);
      outside=std::distance(flag_material.begin(), pos);

      //Check that the material contains at least one layer
      if (outside>=inside){
	throw std::domain_error("Invalid material range in calc_Mint_material");
      }

      //Run between the inside and outside and find the total mass
      M_materials_temp=0.0;
      for (int j=outside; j<inside; j++){
	//Use zero enclosed volume for the inner boundary of the central layer
	double inner_V=0.0;
	if (j<Nlayer-1){
	  inner_V=layers[j+1].Vol;
	}
	M_materials_temp+=(layers[j].Vol-inner_V)*real_rho[j];
      }

      //Check that the total material mass can be used for normalisation
      if ((!std::isfinite(M_materials_temp))||(M_materials_temp<=0.0)){
	throw std::domain_error("Invalid material mass in calc_Mint_material");
      }

      //Now go through and find the integrated mass
      Mint_material[outside]=0.0;
      for (int j=outside+1; j<inside; j++){
	Mint_material[j]=Mint_material[j-1]+
	  (layers[j-1].Vol-layers[j].Vol)*real_rho[j-1]/M_materials_temp;
      }
    }

  // for (int i=0; i<Nlayer; ++i){
  //   std::cout << i << "\t" << Mint_material[i] << std::endl;
  // }
  
}

///////////////////////////////////////////////////////////////
//Function to write planer to binary
void planet::write_binary(std::ofstream& file, int flag_file_format,
			  std::vector<std::string> thermo_var_output,
			  bool flag_final_EOS, int flag_verbosity)
{
  if (flag_file_format==1){
    //write out the size constraining parameters
    file.write ((char*)&Nmu, sizeof (int));
    file.write ((char*)&Nlayer, sizeof (int));
    file.write ((char*)&Nmaterial, sizeof (int));
    file.write ((char*)&kmax, sizeof (int));

    //write single parameter values
    file.write ((char*)&Mtot, sizeof(double));
    file.write ((char*)&Ltot, sizeof(double));
    file.write ((char*)&omega_rot, sizeof(double));
    file.write ((char*)&pmin, sizeof(double));
    file.write ((char*)&amax, sizeof(double));
    file.write ((char*)&aspect, sizeof(double));
    file.write ((char*)&ref_rho, sizeof(double));
    file.write ((char*)&Mtot_tar, sizeof(double));
    file.write ((char*)&Ltot_tar, sizeof(double));
    file.write ((char*)&Ucore, sizeof(double));
    file.write ((char*)&pcore, sizeof(double));

    //write the vectors
    file.write (reinterpret_cast<const char*>(&real_rho[0]), Nlayer*sizeof (real_rho[0]));
    file.write (reinterpret_cast<const char*>(&press[0]), Nlayer*sizeof (press[0]));
    file.write (reinterpret_cast<const char*>(&dpdr[0]), Nlayer*sizeof(dpdr[0]));
    file.write (reinterpret_cast<const char*>(&mu[0]), Nmu*sizeof(mu[0]));
    file.write (reinterpret_cast<const char*>(&Ulayers[0]), Nlayer*sizeof(Ulayers[0]));
    file.write (reinterpret_cast<const char*>(&Mint_material[0]), Nlayer*sizeof(Mint_material[0]));
    file.write (reinterpret_cast<const char*>(&flag_material[0]), Nlayer*sizeof(flag_material[0]));
    file.write (reinterpret_cast<const char*>(&M_materials[0]), Nmaterial*sizeof(M_materials[0]));
    file.write (reinterpret_cast<const char*>(&material_lay[0]), Nmaterial*sizeof(material_lay[0]));
    file.write (reinterpret_cast<const char*>(&Mout[0]), Nlayer*sizeof(Mout[0]));
    file.write (reinterpret_cast<const char*>(&Lout[0]), Nlayer*sizeof(Lout[0]));
    file.write (reinterpret_cast<const char*>(&Js[0]), (kmax+1)*sizeof(Js[0]));

    //loop over all the layers and print
    for (int count=0; count<Nlayer; ++count){
      layers[count].write_binary(file, flag_file_format);
    }

    //loop over all the material and print the input files
    for (int count=0; count<Nmaterial; ++count){
      materials[count].write_binary(file, flag_file_format);
    }

    //loop over all the material and print the thermal profile details if used
    for (int count=0; count<Nmaterial; ++count){
      thermo_profiles[count].write_binary(file, flag_file_format);
    }


    //Find what other thermodynamic parameters need to be printed
    int write_var=0;
    std::vector<double> var=std::vector<double>(2,0.0);
    std::vector<std::string> var_in=std::vector<std::string>(2,"");
    std::vector<std::string> var_out=std::vector<std::string>(1,"");
    double ans=0.0;
    
    //Temperature
    for (int count=0; count<thermo_var_output.size(); ++count){
      if ((thermo_var_output[count]==std::string("T"))||(thermo_var_output[count]=="t")||
	  (thermo_var_output[count]=="temperature")||(thermo_var_output[count]=="Temperature")||
	  (thermo_var_output[count]=="temp")||(thermo_var_output[count]=="Temp")){
	write_var=1;
	break;
      }
      else {
	write_var=0;
      }
    }

    if (write_var==1){
      var_in[0]="p";
      var_in[1]="rho";
      var_out[0]="T";
	
      for (int count=0; count<Nlayer-1; ++count){
	var[0]=0.5*(press[count]+press[count+1]);
	var[1]=real_rho[count];
	ans=materials[flag_material[count]].calc_var(var,var_in,var_out,
						   !flag_final_EOS,flag_verbosity)[0];
	file.write ((char*)&ans, sizeof (double));
      }
      //last layer values
      var[0]=0.5*(press[Nlayer-1]+pcore);
      var[1]=real_rho[Nlayer-1];
      ans=materials[flag_material[Nlayer-1]].calc_var(var,var_in,var_out,
						      !flag_final_EOS,flag_verbosity)[0];
      file.write ((char*)&ans, sizeof (double));
      
    }

    //Entropy
    for (int count=0; count<thermo_var_output.size(); ++count){
      if ((thermo_var_output[count]=="S")||(thermo_var_output[count]=="s")||
	  (thermo_var_output[count]=="entropy")||(thermo_var_output[count]=="Entropy")){
	write_var=1;
	break;
      }
      else {
	write_var=0;
      }
    }
    if (write_var==1){
      var_in[0]="p";
      var_in[1]="rho";
      var_out[0]="S";
	
      for (int count=0; count<Nlayer-1; ++count){
	var[0]=0.5*(press[count]+press[count+1]);
	var[1]=real_rho[count];
	ans=materials[flag_material[count]].calc_var(var,var_in,var_out,
						   !flag_final_EOS,flag_verbosity)[0];
	file.write ((char*)&ans, sizeof (double));
      }
      //and the core values
      var[0]=0.5*(press[Nlayer-1]+pcore);
      var[1]=real_rho[Nlayer-1];
      ans=materials[flag_material[Nlayer-1]].calc_var(var,var_in,var_out,
						      !flag_final_EOS,flag_verbosity)[0];
      file.write ((char*)&ans, sizeof (double));
    }


    //Internal energy
    for (int count=0; count<thermo_var_output.size(); ++count){
      if ((thermo_var_output[count]=="U")||(thermo_var_output[count]=="u")||
	  (thermo_var_output[count]=="E")||(thermo_var_output[count]=="e")||
	  (thermo_var_output[count]=="internal energy")||(thermo_var_output[count]=="Inernal energy")){
	write_var=1;
	break;
      }
      else {
	write_var=0;
      }
    }
    if (write_var==1){
      var_in[0]="p";
      var_in[1]="rho";
      var_out[0]="E";
	
      for (int count=0; count<Nlayer-1; ++count){
	var[0]=0.5*(press[count]+press[count+1]);
	var[1]=real_rho[count];
	ans=materials[flag_material[count]].calc_var(var,var_in,var_out,
						   !flag_final_EOS,flag_verbosity)[0];
	file.write ((char*)&ans, sizeof (double));
      }
      //and the core values
      var[0]=0.5*(press[Nlayer-1]+pcore);
      var[1]=real_rho[Nlayer-1];
      ans=materials[flag_material[Nlayer-1]].calc_var(var,var_in,var_out,
						      !flag_final_EOS,flag_verbosity)[0];
      file.write ((char*)&ans, sizeof (double));
      
    }

    
  }
  else{
    //write out the size constraining parameters
    file.write ((char*)&Nmu, sizeof (int));
    file.write ((char*)&Nlayer, sizeof (int));
    file.write ((char*)&Nmaterial, sizeof (int));
    file.write ((char*)&kmax, sizeof (int));

    //write single parameter values
    file.write ((char*)&Mtot, sizeof(double));
    file.write ((char*)&Ltot, sizeof(double));
    file.write ((char*)&omega_rot, sizeof(double));
    file.write ((char*)&pmin, sizeof(double));
    file.write ((char*)&amax, sizeof(double));
    file.write ((char*)&aspect, sizeof(double));
    file.write ((char*)&ref_rho, sizeof(double));
    file.write ((char*)&Mtot_tar, sizeof(double));
    file.write ((char*)&Ltot_tar, sizeof(double));
    file.write ((char*)&Ucore, sizeof(double));
    file.write ((char*)&pcore, sizeof(double));

    //write the vectors
    file.write (reinterpret_cast<const char*>(&real_rho[0]), Nlayer*sizeof (real_rho[0]));
    file.write (reinterpret_cast<const char*>(&press[0]), Nlayer*sizeof (press[0]));
    file.write (reinterpret_cast<const char*>(&dpdr[0]), Nlayer*sizeof(dpdr[0]));
    file.write (reinterpret_cast<const char*>(&mu[0]), Nmu*sizeof(mu[0]));
    file.write (reinterpret_cast<const char*>(&Ulayers[0]), Nlayer*sizeof(Ulayers[0]));
    file.write (reinterpret_cast<const char*>(&flag_material[0]), Nlayer*sizeof(flag_material[0]));
    file.write (reinterpret_cast<const char*>(&M_materials[0]), Nmaterial*sizeof(M_materials[0]));
    file.write (reinterpret_cast<const char*>(&Mout[0]), Nlayer*sizeof(Mout[0]));
    file.write (reinterpret_cast<const char*>(&Lout[0]), Nlayer*sizeof(Lout[0]));
    file.write (reinterpret_cast<const char*>(&Js[0]), (kmax+1)*sizeof(Js[0]));

    //loop over all the layers and print
    for (int count=0; count<Nlayer; ++count){
      layers[count].write_binary(file, 0);
    }

    //loop over all the material and print the input files
    for (int count=0; count<Nmaterial; ++count){
      materials[count].write_binary(file, 0);
    }

  }

  return;
  
}



///////////////////////////////////////////////////////////////
//Function to read planet from binary
void planet::read_binary(std::ifstream& file, int flag_file_format, std::vector<std::string> thermo_var_output)
{

  if (flag_file_format==1){
    //read in the size defining parameters
    file.read ((char*)&Nmu, sizeof (int));
    file.read ((char*)&Nlayer, sizeof (int));
    file.read ((char*)&Nmaterial, sizeof (int));
    file.read ((char*)&kmax, sizeof (int));

    //read single parameter values
    file.read ((char*)&Mtot, sizeof(double));
    file.read ((char*)&Ltot, sizeof(double));
    file.read ((char*)&omega_rot, sizeof(double));
    file.read ((char*)&pmin, sizeof(double));
    file.read ((char*)&amax, sizeof(double));
    file.read ((char*)&aspect, sizeof(double));
    file.read ((char*)&ref_rho, sizeof(double));
    file.read ((char*)&Mtot_tar, sizeof(double));
    file.read ((char*)&Ltot_tar, sizeof(double));
    file.read ((char*)&Ucore, sizeof(double));
    file.read ((char*)&pcore, sizeof(double));

  
    // //resize and read the vectors
    real_rho.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&real_rho[0]), Nlayer*sizeof(double)); 
    press.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&press[0]), Nlayer*sizeof(double));
    dpdr.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&dpdr[0]), Nlayer*sizeof(double));
    mu.resize(Nmu);
    file.read (reinterpret_cast<char*>(&mu[0]), Nmu*sizeof(double));
    Ulayers.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&Ulayers[0]), Nlayer*sizeof(double));
    Mint_material.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&Mint_material[0]), Nlayer*sizeof(double));
    flag_material.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&flag_material[0]), Nlayer*sizeof(int));
    M_materials.resize(Nmaterial);
    file.read (reinterpret_cast<char*>(&M_materials[0]), Nmaterial*sizeof(double));
    material_lay.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&material_lay[0]), Nmaterial*sizeof(int));
    Mout.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&Mout[0]), Nlayer*sizeof(double));
    Lout.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&Lout[0]), Nlayer*sizeof(double));
    Js.resize(kmax+1);
    file.read (reinterpret_cast<char*>(&Js[0]), (kmax+1)*sizeof(double));


    //loop over all the layers and read
    layers.resize(Nlayer);
    for (int count=0; count<Nlayer; ++count){
      layers[count].read_binary(file, flag_file_format);
    }

    //loop over all the material and read the input files
    materials.resize(Nmaterial);
    for (int count=0; count<Nmaterial; ++count){
      materials[count].read_binary(file, flag_file_format);
    }

    //Loop over all the thermal profiles
    thermo_profiles.resize(Nmaterial);
    for (int count=0; count<Nmaterial; ++count){
      thermo_profiles[count].read_binary(file, flag_file_format);
    }

    //loop to 'read' the thermal properties. These are not recorded here
    //Find what other thermodynamic parameters need to be printed
    int write_var=0;
    double ans=0.0;
    
    //Temperature
    for (int count=0; count<thermo_var_output.size(); ++count){
      if ((thermo_var_output[count]=="T")||(thermo_var_output[count]=="t")||
	  (thermo_var_output[count]=="temperature")||(thermo_var_output[count]=="Temperature")||
	  (thermo_var_output[count]=="temp")||(thermo_var_output[count]=="Temp")){
	write_var=1;
	break;
      }
      else {
	write_var=0;
      }
    }
    if (write_var==1){
      for (int count=0; count<Nlayer-1; ++count){
	file.read ((char*)&ans, sizeof(double));
      }
      //and the core values
      file.read ((char*)&ans, sizeof(double));
      
    }

    //Entropy
    for (int count=0; count<thermo_var_output.size(); ++count){
      if ((thermo_var_output[count]=="S")||(thermo_var_output[count]=="s")||
	  (thermo_var_output[count]=="entropy")||(thermo_var_output[count]=="Entropy")){
	write_var=1;
	break;
      }
      else {
	write_var=0;
      }
    }
    if (write_var==1){
      for (int count=0; count<Nlayer-1; ++count){
	file.read ((char*)&ans, sizeof (double));
      }
      //and the core values
      file.read ((char*)&ans, sizeof (double));
    }


    //Internal energy
    for (int count=0; count<thermo_var_output.size(); ++count){
      if ((thermo_var_output[count]=="U")||(thermo_var_output[count]=="u")||
	  (thermo_var_output[count]=="E")||(thermo_var_output[count]=="e")||
	  (thermo_var_output[count]=="internal energy")||(thermo_var_output[count]=="Inernal energy")){
	write_var=1;
	break;
      }
      else {
	write_var=0;
      }
    }
    if (write_var==1){
      for (int count=0; count<Nlayer-1; ++count){
	file.read ((char*)&ans, sizeof (double));
      }
      //and the core values
      file.read ((char*)&ans, sizeof (double));
    }

    //define the length of the Plegendre
    Plegendre.resize(kmax+1);
    for (int k=0; k<(kmax+1); ++k){
      Plegendre[k].resize(Nmu);
    }

    //calculate the parameters that are not read in
    calc_Mint_material();

  }
  else {
    //read in the size defining parameters
    file.read ((char*)&Nmu, sizeof (int));
    file.read ((char*)&Nlayer, sizeof (int));
    file.read ((char*)&Nmaterial, sizeof (int));
    file.read ((char*)&kmax, sizeof (int));

    //read single parameter values
    file.read ((char*)&Mtot, sizeof(double));
    file.read ((char*)&Ltot, sizeof(double));
    file.read ((char*)&omega_rot, sizeof(double));
    file.read ((char*)&pmin, sizeof(double));
    file.read ((char*)&amax, sizeof(double));
    file.read ((char*)&aspect, sizeof(double));
    file.read ((char*)&ref_rho, sizeof(double));
    file.read ((char*)&Mtot_tar, sizeof(double));
    file.read ((char*)&Ltot_tar, sizeof(double));
    file.read ((char*)&Ucore, sizeof(double));
    file.read ((char*)&pcore, sizeof(double));
  
    //resize and read the vectors
    real_rho.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&real_rho[0]), Nlayer*sizeof(double)); 
    press.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&press[0]), Nlayer*sizeof(double));
    dpdr.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&dpdr[0]), Nlayer*sizeof(double));
    mu.resize(Nmu);
    file.read (reinterpret_cast<char*>(&mu[0]), Nmu*sizeof(double));
    Ulayers.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&Ulayers[0]), Nlayer*sizeof(double));
    Mint_material.resize(Nlayer);
    flag_material.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&flag_material[0]), Nlayer*sizeof(int));
    M_materials.resize(Nmaterial);
    file.read (reinterpret_cast<char*>(&M_materials[0]), Nmaterial*sizeof(double));
    Mout.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&Mout[0]), Nlayer*sizeof(double));
    Lout.resize(Nlayer);
    file.read (reinterpret_cast<char*>(&Lout[0]), Nlayer*sizeof(double));
    Js.resize(kmax+1);
    file.read (reinterpret_cast<char*>(&Js[0]), (kmax+1)*sizeof(double));

    //loop over all the layers and read
    layers.resize(Nlayer);
    for (int count=0; count<Nlayer; ++count){
      layers[count].read_binary(file, flag_file_format);
    }

    //loop over all the material and read the input files
    materials.resize(Nmaterial);
    for (int count=0; count<Nmaterial; ++count){
      materials[count].read_binary(file, flag_file_format);
    }

    //define the length of the Plegendre
    Plegendre.resize(kmax+1);
    for (int k=0; k<(kmax+1); ++k){
      Plegendre[k].resize(Nmu);
    }

    //calculate the parameters that are not read in
    calc_Mint_material();
  }

  return;
  
}
