//SJL: 11/15
/*
Functions for the class structure for a layer for the HERCULES code
*/
#include "header.h"

//Constructor and destructor
// concentric_layer::concentric_layer(){
// }
// concentric_layer::~concentric_layer(){
// }

/////////////////////////////////////////////////////
//Function to calculate the moment of inertia of a layer
void concentric_layer::calc_I(std::vector< std::vector<double> >& Plegendre)
{
std::vector<double> integrand, integrand_bar;
integrand.resize(Nmu);
integrand_bar.resize(Nmu);
for (int i=0; i<Nmu-1; ++i){
  //Calculate the density-independent moment of inertia integrand
  integrand_bar[i]=(8.0*M_PI/15.0)*pow((xi[i]*a),5.0)*(1-Plegendre[1][i]);
  //Calculate the density-scaled moment of inertia integrand
  integrand[i]=rho*integrand_bar[i];
  }
//In case of rounding error do the last term separately
integrand_bar[Nmu-1]=0.0;
integrand[Nmu-1]=0.0;

 //Calculate the density-independent moment of inertia integral
 Ibar=integrate(integrand_bar, 1.0/(Nmu-1), 0, Nmu-1);
 //Calculate the moment of inertia of the layer
 I=integrate(integrand, 1.0/(Nmu-1), 0, Nmu-1);

}


/////////////////////////////////////////////////////
//Function to calculate the moment of inertia of a layer
void concentric_layer::calc_Mbar(std::vector< std::vector<double> >& Plegendre)
{
  std::vector<double> integrand;
  integrand.resize(Nmu);
  for (int i=0; i<Nmu; ++i){
    integrand[i]=pow(xi[i],3.0);
  }

  Mbar=integrate(integrand, 1.0/(Nmu-1), 0, Nmu-1);
  
}

/////////////////////////////////////////////////////
//Function to calculate the mass and volume
void concentric_layer::calc_M()
{
  Vol=Mbar*(4.0*M_PI*pow(a,3)/3.0);
  M=Vol*rho;

}


/////////////////////////////////////////////////////
//Function to precalculate the Nbar integrand
void concentric_layer::precalc_Nbar(std::vector< std::vector<double> >& Plegendre)
{
  // for k=0
  for (int i=0; i<Nmu; ++i){
    Nbar_integrand[0][i]=xi[i]*xi[i];
  }

  // for k=1
  for (int i=0; i<Nmu; ++i){
    Nbar_integrand[1][i]=log(xi[i])*Plegendre[1][i];
  }

  // for k>1
  for (int i=0; i<Nmu; ++i){
    //Each successive term has two additional inverse powers of xi
    double inverse_xi2=1.0/(xi[i]*xi[i]);
    double xi_power=inverse_xi2;
    for (int k=2; k<(kmax+1); ++k){
      Nbar_integrand[k][i]=xi_power*Plegendre[k][i];
      xi_power*=inverse_xi2;
    }
  }

  //Calculate the Nbar_mu values (i.e. the integral to each mu)
  const int ind_mid=static_cast<int>(Nmu/2.0);
  const double dmu=1.0/(Nmu-1);
  std::vector<double> Nbar_from_end;
  for (int k=0; k<(kmax+1); ++k){
    //Calculate all forward and reverse cumulative integrals once
    integrate_cumulative(
      Nbar_integrand[k],dmu,Nbar_mu[k],Nbar_from_end);

    //Use the reverse integral in the lower half to retain the existing method
    for (int i=1; i<ind_mid; ++i){
      Nbar_mu[k][i]=Nbar_mu[k][Nmu-1]-Nbar_from_end[i];
    }
  }
 
}

/////////////////////////////////////////////////////
//Function to precalculate the Kbar integrand
void concentric_layer::precalc_Kbar(std::vector< std::vector<double> >& Plegendre)
{
  // for k=0
  for (int i=0; i<Nmu; ++i){
    double xi2=xi[i]*xi[i];
    Kbar_integrand[0][i]=xi[i]*xi2;
  }

  // for k>1
  for (int i=0; i<Nmu; ++i){
    //Each successive term has two additional powers of xi
    double xi2=xi[i]*xi[i];
    double xi_power=xi[i]*xi2*xi2;
    for (int k=1; k<(kmax+1); ++k){
      Kbar_integrand[k][i]=xi_power*Plegendre[k][i];
      xi_power*=xi2;
    }
  }  

  //Calculate the Kbar_mu values (i.e. the integral to each mu)
  const int ind_mid=static_cast<int>(Nmu/2.0);
  const double dmu=1.0/(Nmu-1);
  std::vector<double> Kbar_from_end;
  for (int k=0; k<(kmax+1); ++k){
    //Calculate all forward and reverse cumulative integrals once
    integrate_cumulative(
      Kbar_integrand[k],dmu,Kbar_mu[k],Kbar_from_end);

    //Use the reverse integral in the lower half to retain the existing method
    for (int i=1; i<ind_mid; ++i){
      Kbar_mu[k][i]=Kbar_mu[k][Nmu-1]-Kbar_from_end[i];
    }
  }


}


//////////////////////////////////////////////////////
//Function to calculate Pbar 
double concentric_layer::calc_Pbar(int k, double mu_r)
{
  double Pbar;
  if (k==0){
    Pbar=1.0;
  }
  else {
  //Calculate Pbar as the sum of two Legendre polynomials
    Pbar=(boost::math::legendre_p(2*k+1,mu_r)-boost::math::legendre_p(2*k-1,mu_r))/(4.0*k+1.0);
  }

  return Pbar;
}


//////////////////////////////////////////////////////
//Function to calculate Pbar for all required harmonic orders
std::vector<double> concentric_layer::calc_Pbars(double mu_r)
{
  std::vector<double> Pbar(kmax+1,1.0);
  if (kmax==0){
    return Pbar;
  }

  //Start the Legendre recurrence with the degree zero and one terms
  double P_previous=1.0;
  double P_current=mu_r;

  //Advance through the odd orders used to form each Pbar value
  for (int degree=1; degree<=2*kmax; ++degree){
    double P_next=boost::math::legendre_next(
      static_cast<unsigned>(degree),mu_r,P_current,P_previous);

    //At even degree, P_previous and P_next bracket the required odd terms
    if ((degree%2)==0){
      int k=degree/2;
      Pbar[k]=(P_next-P_previous)/(2.0*degree+1.0);
    }

    //Retain the two preceding values required by the next recurrence step
    P_previous=P_current;
    P_current=P_next;
  }

  return Pbar;
}


/////////////////////////////////////////////////////
//Function to calculate the moment of inertia of a layer
//Mbar must be up to date to call this function
void concentric_layer::calc_Js(std::vector< std::vector<double> >& Plegendre)
{
  std::vector<double> integrand;
  integrand.resize(Nmu);
  std::vector<double> xi_power;
  xi_power.resize(Nmu);

  //Initialise the k=0 power, xi cubed
  for (int i=0; i<Nmu; ++i){
    xi_power[i]=xi[i]*xi[i]*xi[i];
  }

  //loop over all the 2k values to find the corresponding J's
  for (int k=0; k<Js.size(); ++k)
    {
      //Find the integrand at each mu
      for (int i=0; i<Nmu; ++i)
	{
	  integrand[i]=xi_power[i]*Plegendre[k][i];
	}
      Js[k]=(-3.0/(Mbar*(2*k+3.0)))*integrate(integrand, 1.0/(Nmu-1), 0, Nmu-1);

      //Advance from xi^(2k+3) to xi^(2(k+1)+3)
      if (k<(static_cast<int>(Js.size())-1)){
	for (int i=0; i<Nmu; ++i){
	  xi_power[i]*=xi[i]*xi[i];
	}
      }
    }

  /*
  //////TESTING///////////////
  //Analytical for Maclauren spheroid
  double testing;
  double l;
  l=pow(a,2.0)/pow(b,2.0)-1.0;
  for (int k=0; k<Js.size(); ++k)
    {
      testing=3.0*pow(-1.0,1+k)*pow((l/(1.0+l)),k)/(2.0*k+1.0)/(2.0*k+3.0);
      std::cout << 2*k << "\t" << (Js[k]-testing)/testing << std::endl; 
    }
  */

}

/////////////////////////////////////////////////////
//Function to calculate the contribution from the layer in the case that r<=b
double concentric_layer::calc_VRegI(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu)
{
  double xi_calc=calc_r/a;
  double xi2=xi_calc*xi_calc;
  double V;
  double N_temp;
  
  //Start from the zeroeth order term
  N_temp=(3.0/2.0)*(Nbar_mu[0][Nmu-1]-xi2)/Mbar;
  V=(N_temp)/a;

  //k=1
  N_temp=-3.0*Nbar_mu[1][Nmu-1]/Mbar;
  V+=-xi2*(N_temp)*Plegendre[1][ind_mu]/a;
  
  //Loop over all other terms
  double xi_power=xi2*xi2;
  for (int k=2; k<(kmax+1); ++k){
    N_temp=(3.0/(2.0*k-2.0))*Nbar_mu[k][Nmu-1]/Mbar;
    V+=-xi_power*N_temp*Plegendre[k][ind_mu]/a;
    xi_power*=xi2;
    }
  V=V*M;
  //Add the internal gravity term
  V+=(4.0*M_PI/3.0)*rho*calc_r*calc_r;

  return V*CONST::G;

}

/////////////////////////////////////////////////////
//Function to calculate the gravity in the regime b<r<a
double concentric_layer::calc_VRegII(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu)
{
  double xi_calc=calc_r/a;
  double xi2=xi_calc*xi_calc;
  double inverse_xi2=1.0/xi2;
  double V;
  double mu_r;
  std::vector<double>::iterator mu_r_pos;
  int mu_r_ind;

  //Calculate the mu_r and get the position of the point below it
  mu_r=calc_mu_r(xi_calc, mu_r_pos, mu_r_ind);

  //Calculate the N and K
  std::vector<double> Ni, Ki;
  Ni=calc_N(Plegendre, mu_r, mu_r_pos, mu_r_ind, xi_calc);
  Ki=calc_K(Plegendre, mu_r, mu_r_pos, mu_r_ind, xi_calc);

  //Add the first terms
  V=1.0-Ki[0]+xi_calc*Ni[0];

  //Loop over all the other terms
  double xi_positive_power=xi_calc*xi2;
  double xi_negative_power=inverse_xi2;
  for (int k=1; k<(kmax+1); ++k){
    V+=-(xi_positive_power*Ni[k]+xi_negative_power*(Js[k]-Ki[k]))*Plegendre[k][ind_mu];
    xi_positive_power*=xi2;
    xi_negative_power*=inverse_xi2;
  }
  
  return V*CONST::G*M/calc_r;
}


/////////////////////////////////////////////////////
//Function to calculate the gravity in the regime r>=a
double concentric_layer::calc_VRegIV(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu)
{
  double xi_calc=calc_r/a;
  double inverse_xi2=1.0/(xi_calc*xi_calc);
  double V=1.0;

  //Loop over each terms
  double xi_power=inverse_xi2;
  for (int k=1; k<(kmax+1); ++k){
    V+=-xi_power*Js[k]*Plegendre[k][ind_mu];
    xi_power*=inverse_xi2;
  }

  return V*CONST::G*M/calc_r;

}

/////////////////////////////////////////////////////
//Function to calc mu_r of the surface
double concentric_layer::calc_mu_r(double xi_calc, std::vector<double>::iterator& pos, int& ind)
{
  double mu_r=0.0;

  //Check that the surface arrays contain enough points
  if ((xi.size()<2)||(mu.size()!=xi.size())){
    throw std::domain_error("Invalid surface arrays in calc_mu_r");
  }

  //Check that the values needed to define the surface are finite
  if ((!std::isfinite(xi_calc))||(!std::isfinite(xi.front()))||
      (!std::isfinite(xi.back()))){
    throw std::domain_error("Invalid surface value in calc_mu_r");
  }

  //Define a local tolerance scaled to the values of xi
  double xi_scale=std::max(1.0,std::max(std::abs(xi_calc),
      std::max(std::abs(xi.front()),std::abs(xi.back()))));
  double xi_toll_local=16.0*std::numeric_limits<double>::epsilon()*xi_scale;

  //Check whether the point lies at the equatorial endpoint
  if (xi_calc>=xi.front()-xi_toll_local){
    //A larger difference indicates an invalid point rather than rounding
    if (xi_calc>xi.front()+xi_toll_local){
      throw std::domain_error("xi_calc lies outside the equatorial surface in calc_mu_r");
    }

    pos=xi.begin();
    ind=0;
    return mu.front();
  }

  //Check whether the point lies at the polar endpoint
  if (xi_calc<=xi.back()+xi_toll_local){
    //A larger difference indicates an invalid point rather than rounding
    if (xi_calc<xi.back()-xi_toll_local){
      throw std::domain_error("xi_calc lies outside the polar surface in calc_mu_r");
    }

    pos=std::prev(xi.end());
    ind=static_cast<int>(xi.size())-1;
    return mu.back();
  }

  //Find the first surface point below xi_calc
  std::vector<double>::iterator inner=std::find_if(std::next(xi.begin()),xi.end(),
      [xi_calc](double xi_value){return xi_value<xi_calc;});

  //Check that a valid interpolation interval was found
  if (inner==xi.end()){
    throw std::domain_error("Unable to bracket xi_calc in calc_mu_r");
  }

  //Set the position and index of the point above xi_calc
  pos=std::prev(inner);
  ind=static_cast<int>(std::distance(xi.begin(),pos));

  //Check that xi decreases across the interpolation interval
  double denominator=xi[ind+1]-xi[ind];
  if ((!std::isfinite(denominator))||(denominator>=0.0)){
    throw std::domain_error("Invalid xi interpolation interval in calc_mu_r");
  }

  //Linearly interpolate to calculate mu_r
  mu_r=mu[ind]+(xi_calc-xi[ind])*(mu[ind+1]-mu[ind])/denominator;

  //Check that the interpolated value is finite
  if (!std::isfinite(mu_r)){
    throw std::domain_error("Invalid interpolated mu in calc_mu_r");
  }

  //Allow for rounding at the limits of the mu interval
  double mu_toll_local=16.0*std::numeric_limits<double>::epsilon();
  if ((mu_r<-mu_toll_local)||(mu_r>1.0+mu_toll_local)){
    throw std::domain_error("Interpolated mu lies outside its valid range");
  }

  //Clamp values that differ from an endpoint only through rounding
  mu_r=std::max(0.0,std::min(1.0,mu_r));

  return mu_r;
}

/////////////////////////////////////////////////////
//Function to calc the N needed for gravity calculations
std::vector<double> concentric_layer::calc_N(std::vector< std::vector<double> >& Plegendre, double mu_r, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind, double xi_calc)
{
  std::vector<double> Ni;
  Ni.resize(kmax+1);
  const std::vector<double> Pbar=calc_Pbars(mu_r);
  double xi2=xi_calc*xi_calc;

  ////////////
  // for k=0
  double Nbar_temp=interpolate_cumulative_integral(
    Nbar_mu[0],Nbar_integrand[0],mu,mu_r_ind,mu_r);
  Ni[0]=1.5*(Nbar_temp-mu_r*xi2)/Mbar;

  // for k=1
  Nbar_temp=interpolate_cumulative_integral(
    Nbar_mu[1],Nbar_integrand[1],mu,mu_r_ind,mu_r);
  Ni[1]=-3.0*(Nbar_temp-Pbar[1]*log(xi_calc))/Mbar;

  // for k>1
  double inverse_xi2=1.0/xi2;
  double xi_power=inverse_xi2;
  for (int k=2; k<(kmax+1); ++k){
    Nbar_temp=interpolate_cumulative_integral(
      Nbar_mu[k],Nbar_integrand[k],mu,mu_r_ind,mu_r);
    Ni[k]=(-3.0/(2.0*k-2.0))*(
      Pbar[k]*xi_power-Nbar_temp)/Mbar;
    xi_power*=inverse_xi2;
  }

  return Ni;
}


/////////////////////////////////////////////////////
//Function to calc the K needed for gravity calculations
std::vector<double> concentric_layer::calc_K(std::vector< std::vector<double> >& Plegendre, double mu_r, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind, double xi_calc)
{
  std::vector<double> Ki;
  Ki.resize(kmax+1);
  const std::vector<double> Pbar=calc_Pbars(mu_r);
  double xi2=xi_calc*xi_calc;
  double xi3=xi_calc*xi2;

  ////////////
  // for k=0
  double Kbar_temp=interpolate_cumulative_integral(
    Kbar_mu[0],Kbar_integrand[0],mu,mu_r_ind,mu_r);
  Ki[0]=(Kbar_temp-mu_r*xi3)/Mbar;

  // for k>0
  double xi_power=xi3*xi2;
  for (int k=1; k<(kmax+1); ++k){
    Kbar_temp=interpolate_cumulative_integral(
      Kbar_mu[k],Kbar_integrand[k],mu,mu_r_ind,mu_r);
    Ki[k]=(-3.0/(2.0*k+3.0))*(
      Kbar_temp-Pbar[k]*xi_power)/Mbar;
    xi_power*=xi2;
  }
  

  return Ki;
}



///////////////////////////////////////////////////////////////
//Function to write planer to binary
void concentric_layer::write_binary(std::ofstream& file, int flag_file_format)
{
  switch (flag_file_format)
    {
    case 0: case 1:
      {
	//write out the size constraining parameters
	file.write ((char*)&Nmu, sizeof (int));
	file.write ((char*)&kmax, sizeof (int));

	//write single parameter values
	file.write ((char*)&omega, sizeof(double));
	file.write ((char*)&rho, sizeof(double));
	file.write ((char*)&M, sizeof(double));
	file.write ((char*)&Vol, sizeof(double));
	file.write ((char*)&a, sizeof(double));
	file.write ((char*)&b, sizeof(double));
	file.write ((char*)&I, sizeof(double));

	//write the vector of mu's and xi's
	file.write (reinterpret_cast<const char*>(&mu[0]), Nmu*sizeof(double));
	file.write (reinterpret_cast<const char*>(&xi[0]), Nmu*sizeof (double));

	//write the Js
	file.write (reinterpret_cast<const char*>(&Js[0]), (kmax+1)*sizeof(double));
	break;
      }
    }
  
}



///////////////////////////////////////////////////////////////
//Function to read planet from binary
void concentric_layer::read_binary(std::ifstream& file, int flag_file_format)
{
  switch (flag_file_format)
    {
    case 0: case 1:
      {
	//read in the size defining parameters
	file.read ((char*)&Nmu, sizeof (int));
	file.read ((char*)&kmax, sizeof (int));

	//write single parameter values
	file.read ((char*)&omega, sizeof(double));
	file.read ((char*)&rho, sizeof(double));
	file.read ((char*)&M, sizeof(double));
	file.read ((char*)&Vol, sizeof(double));
	file.read ((char*)&a, sizeof(double));
	file.read ((char*)&b, sizeof(double));
	file.read ((char*)&I, sizeof(double));

	//resize and read the vector of mu's and xi's
	mu.resize(Nmu);
	file.read (reinterpret_cast<char*>(&mu[0]), Nmu*sizeof(double));
	xi.resize(Nmu);
	file.read (reinterpret_cast<char*>(&xi[0]), Nmu*sizeof(double));

	//read in the Js
	Js.resize(kmax+1);
	file.read (reinterpret_cast<char*>(&Js[0]), (kmax+1)*sizeof(double));

	//define the size of the other arrays
	Nbar_mu.resize(kmax+1);
	Kbar_mu.resize(kmax+1);
	Nbar_integrand.resize(kmax+1);
	Kbar_integrand.resize(kmax+1);
	for (int k=0; k<(kmax+1); ++k){
	  Nbar_integrand[k].resize(Nmu);
	  Kbar_integrand[k].resize(Nmu);
	  Nbar_mu[k].resize(Nmu);
	  Kbar_mu[k].resize(Nmu);
	}
	break;
      }
    }

  return;

}
