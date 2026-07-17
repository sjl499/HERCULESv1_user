//SJL: 9/22 
/*
Function for the thermo_profile in HERCULES
 */

#include "header.h"

// /////constuctor
// thermo_profile::thermo_profile()
// {
// }

// /////destructor
// thermo_profile::~thermo_profile()
// {
// }

////////////////////////////////////////////////////
//Function to calculate the S at a given mass fraction of the material
double thermo_profile::calc_S_flag1(double mi)
{
  //Check that an M-S profile has been read before using its arrays
  if ((Npoints<1)||(m.size()!=static_cast<std::size_t>(Npoints))||
      (S.size()!=static_cast<std::size_t>(Npoints))){
    std::ostringstream message;
    message << "Invalid M-S thermal profile";
    if (!file_name.empty()){
      message << " in " << file_name;
    }
    message << ": Npoints=" << Npoints << ", m values=" << m.size()
	    << ", S values=" << S.size();
    throw std::runtime_error(message.str());
  }

  double Si;
  std::vector<double>::iterator pos;
  int ind;
  
  pos=std::upper_bound (m.begin(), m.end(), mi);
  ind=std::distance(m.begin(), pos);

  if (ind>=Npoints-1){
    Si=S[Npoints-1];
  }
  else if (ind<=0){
    Si=S[0];
  }
  else {

    Si=S[ind-1]+(mi-m[ind-1])*(S[ind]-S[ind-1])/(m[ind] - m[ind-1]);
  }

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

	m.resize(0);
	S.resize(0);
	rho.resize(0);
	GPE.resize(0);
	U.resize(0);
	KE.resize(0);
	Etot.resize(0);
	int count=-1;
	//Loop over each line and extract the values
	while (std::getline (pro_file, value))
	  {
	    ++count;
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

	  std::vector<double> temp_vec;
	  temp_vec=VecDoub::ScalMultiply(-1,m);
	  m=VecDoub::ScalAdd(1,temp_vec); //Temporary? fix to ensure the reference is right between Ileana's profiles and HERCULES
	  std::reverse(m.begin(), m.end());
	  std::reverse(S.begin(), S.end());
	  std::reverse(rho.begin(), rho.end());
	  std::reverse(GPE.begin(), GPE.end());
	  std::reverse(U.begin(), U.end());
	  std::reverse(KE.begin(), KE.end());
	  std::reverse(Etot.begin(), Etot.end());


	}
	break;
    }
 
  pro_file.close();
  return;
}


////////////////////////////////////////////////////
//Function to write out a thermo profile structure to binary
void thermo_profile::write_binary(std::ofstream& file, int flag_file_format)
{
  //Variable for determining string length
  size_t size;
  
  switch (flag_file_format)
    {
    case 1:
      {
	file.write ((char*)&flag_type, sizeof(int));
	file.write ((char*)&Npoints, sizeof(int));

	size=file_name.size();
	file.write ((char*)&size, sizeof(size)); //print the size of the string first for readin
	file.write ((char*)&file_name[0], size);

	break;
      }
    }

  return;
}

////////////////////////////////////////////////////
//Function to read in a thermo profile structure from binary
void thermo_profile::read_binary(std::ifstream& file, int flag_file_format)
{
  //Variable for determining string length
  size_t size;
  
  switch (flag_file_format)
    {
    case 1:
      {
	file.read ((char*)&flag_type, sizeof(int));
	file.read ((char*)&Npoints, sizeof(int));

	file.read ((char*)&size, sizeof(size));
	file_name.resize(size);
	file.read ((char*)&file_name[0], size);

	break;
      }
    }

  return;
}
