//SJL: 9/22 
/*
Function for the thermo_profile in HERCULES
 */

#include "header.h"

////////////////////////////////////////////////////
//Function to calculate the S at a given mass fraction of the material
double thermo_profile::calc_S_flag1(double mi)
{
  double Si;
  std::vector<double>::iterator pos;
  int ind;
  
  pos=std::lower_bound (m.begin(), m.end(), mi);
  ind=std::distance(m.begin(), pos);

  Si=S[ind-1]+(mi-m[ind-1])*(S[ind]-S[ind-1])/(m[ind] - m[ind-1]);

  //std::cout << ind  << "\t" <<S[ind-1] <<"\t" << (S[ind])  << "\t" << Si  << "\t" <<mi  << "\t" << m[ind-1]  << "\t" << m[ind] <<  std::endl;

  return Si;


}

////////////////////////////////////////////////////
//Function to read in an ascii file containing the specified 
void thermo_profile::read_ascii()
{
  //std::cout << "Thermo profile read started " << flag_type << std::endl;
  
  //Read in the thermo profile file
  std::ifstream pro_file(file_name.c_str());
  if(!pro_file.is_open()){
    std::cout << "The specified thermal profile file is not found." << std::endl;
    std::exit(-1);
  }

  switch(flag_type)
    {
    case 1: //cumlative mass - entropy structure produced by Kleine et al. routine
      {
	//ignore the header
	std::string value("temp");

	for (int i=0; i<9; i++){
	  
	  std::getline (pro_file, value);
	  //std::cout << i << "\t" << value << std::endl;
	}

	//Loop over each line and extract the values
	while (std::getline (pro_file, value))
	  {
	    std::stringstream ss(value);
	    //std::cout  << "New set"  << std::endl;
	    //std::cout  << value << std::endl;
	    std::getline (ss, value, ',');
	    //std::cout  << value << std::endl;
	    m.push_back(std::stod(value));

	    std::getline (ss, value, ',');
	    //std::cout  << value << std::endl;
	    S.push_back(std::stod(value));

	    std::getline (ss, value, ',');
	    //std::cout  << value << std::endl;
	    rho.push_back(std::stod(value));

	    std::getline (ss, value, ',');
	    //std::cout  << value << std::endl;
	    GPE.push_back(std::stod(value));

	    std::getline (ss, value, ',');
	    //std::cout  << value << std::endl;
	    U.push_back(std::stod(value));

	    std::getline (ss, value, ',');
	    //std::cout  << value << std::endl;
	    KE.push_back(std::stod(value));

	    std::getline (ss, value, ',');
	    //std::cout  << value << std::endl;
	    Etot.push_back(std::stod(value));

	  }
    
	  //Find length of arrays
	  Npoints=rho.size();

	  return;

	}
    }
 

  return;
}


////////////////////////////////////////////////////
//Function to write out a thermo profile structure to binary
void thermo_profile::write_binary(std::ofstream& file, int flag_file_format)
{
  std::cout << "NEED TO INCLUDE thermo_profile::write_binary" << std::endl;
  return;
}

////////////////////////////////////////////////////
//Function to read in a thermo profile structure from binary
void thermo_profile::read_binary(std::ifstream& file, int flag_file_format)
{
  std::cout << "NEED TO INCLUDE thermo_profile::read_binary" << std::endl;
  return;
}
