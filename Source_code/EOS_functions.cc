//SJL: 10/15
/*
Function for the class structure for an EOS for the HERCULES code
*/

#include "header.h"

//include read/write files
#include <fstream>
#include <iomanip>

// //Constructor and destructor
// EOS::EOS(){
// }

// EOS::~EOS(){
// }


////////////////////////////////////////////////////////////
/*Function to read in an EOS file and process the data 
to the format used in HERCULES. Note all values converted to SI from table read */
void EOS::read_EOSfile(std::string std_file_name, std::string ext_file_name) 
{
  //Variables used in read
  std::string temp("temp");
  double rhoread, pread, Tread, Sread;
  int intread;

  //Define the EOS file name
  std_fname=std_file_name;
  ext_fname=ext_file_name;

  //Read in the standard file
  std::ifstream std_EOSfile(std_fname.c_str());
  if(!std_EOSfile.is_open()){
    std::cout << "No standard EOS file found" << std::endl;
    std::exit(-1);
  }

  //Read in the extended file and identify whether it exists
  std::ifstream ext_EOSfile(ext_fname.c_str());
  if(ext_EOSfile.is_open()){
    flag_ext=1;
  }


  //Read in the file depending on what type it is
  switch(flag_EOS)
    {
    case 0: //rho-p profile as in original HERCULES
      {
      //ignore the header and read the data type
      //std::string temp("temp");
      std::string delimiter("#");

      while (delimiter.compare(temp.substr(0,1)) != 0){
	std_EOSfile >> temp;
      }
      std_EOSfile >> EOS_type;
      getline(std_EOSfile, temp);
      getline(std_EOSfile, temp);

  
      //Process depending on read type
      if (EOS_type==0 || EOS_type==1){
	//read in the columns of data
	double rhoread, pread, Tread, Sread;
	while (std_EOSfile >> rhoread >> pread >> Tread >> Sread)
	  {
	    rho.push_back(rhoread);
	    p.push_back(pread);
	    T.push_back(Tread);
	    S.push_back(Sread);
	  }
    
	//Find length of arrays
	Ndata=rho.size();

      }
      else if (EOS_type==2){

	//read in the columns of data

	while (std_EOSfile >> rhoread >> pread >> Tread)
	  {
	    rho.push_back(rhoread);
	    p.push_back(pread);
	    T.push_back(Tread);
	  }
    
	//Find length of arrays
	Ndata=rho.size();
    
	//for Hubbard need to convert to SI and log
	std::vector<double> temp_vec;
    
	temp_vec=VecDoub::VecExponent(10.0, rho);
	rho=VecDoub::ScalMultiply(1.0E3,temp_vec);
    
	temp_vec=VecDoub::VecExponent(10.0, p);
	p=VecDoub::ScalMultiply(0.1,temp_vec);
    
	temp_vec=VecDoub::VecExponent(10.0, T);
	T=temp_vec;
    
      }
      else {
	std::cerr << "Unrecognised EOS read type" << std::endl;
	std::exit(1);
      }

      break;
    }

      ///////////////////////////////////////////////////////
    case 1: //tabulated EOS in SESAME rho-T format
      {
	//Ignore the INDEX and 201 card for now
	std_EOSfile >> temp;
	while (temp.compare("301")!=0) {
	  std_EOSfile >> temp;
	  //std::cout << temp << std::endl;
	}
	std_EOSfile >> temp;
	std_EOSfile >> temp;
	std_EOSfile >> temp;

	//Extract the number of data points
	std_EOSfile >> temp;
	Ndata=std::atof(temp.c_str());
	std_EOSfile >> temp;
	Ndata2=std::atof(temp.c_str());

	//std::cout << "N " << Ndata << "\t" << Ndata2 << std::endl;

	
	//resize arrays
	rho.resize(Ndata);
	T.resize(Ndata2);

	rhoarr.resize(Ndata, std::vector<double>(Ndata2));
	Tarr.resize(Ndata, std::vector<double>(Ndata2));
	parr.resize(Ndata, std::vector<double>(Ndata2));
	Earr.resize(Ndata, std::vector<double>(Ndata2));
	Farr.resize(Ndata, std::vector<double>(Ndata2));

	rhoarrT.resize(Ndata2, std::vector<double>(Ndata));
	TarrT.resize(Ndata2, std::vector<double>(Ndata));
	parrT.resize(Ndata2, std::vector<double>(Ndata));
	EarrT.resize(Ndata2, std::vector<double>(Ndata));
	FarrT.resize(Ndata2, std::vector<double>(Ndata));


	
	//Read in the density array
	for (int i=0; i<Ndata; i++) {
	  std_EOSfile >> rhoread;
	  rho[i]=rhoread*1E3;
	}
	//std::cout << rho[0] << std::endl;

	//Read in the temperature array
	for (int i=0; i<Ndata2; i++) {
	  std_EOSfile >> Tread;
	  T[i]=Tread;
	}

	//Make the T and rho 2D arrays
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    rhoarr[j][i]=rho[j];
	    Tarr[j][i]=T[i];
	  }
	}
	rhoarrT=VecDoub::Mat2DRotate(rhoarr);
	TarrT=VecDoub::Mat2DRotate(Tarr);
	

	//Read in the pressure array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    parr[j][i]=pread*1E9;
	  }
	}
	parrT=VecDoub::Mat2DRotate(parr);


	//Read in the energy array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    Earr[j][i]=pread*1E6;
	  }
	}
	EarrT=VecDoub::Mat2DRotate(Earr);


	//Read in the Helmholtz array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    Farr[j][i]=pread*1E6;
	  }
	}
	FarrT=VecDoub::Mat2DRotate(Farr);

	
	//if an extended EOS table is provided, also extract the other thermo parameters
	if (flag_ext) {
	  //std::cout << "Read the extended table" << std::endl;

	  //Read in the number of data points and check they are the same as the standard table
	  ext_EOSfile >> temp;
	  while (temp.compare("301")!=0) {
	    ext_EOSfile >> temp;
	    //std::cout << temp << std::endl;
	  }
	  ext_EOSfile >> temp;
	  ext_EOSfile >> temp;
	  ext_EOSfile >> temp;

	  //Extract the number of data points
	  ext_EOSfile >> temp;
	  if (Ndata!=std::atof(temp.c_str())){
	      std::cout << "Extended EOS file has a different number of points than standard file" << std::endl;
	      std::exit(-1);
	    }
	  ext_EOSfile >> temp;
	  if (Ndata2!=std::atof(temp.c_str())){
	      std::cout << "Extended EOS file has a different number of points than standard file" << std::endl;
	      std::exit(-1);
	    }

	  //ignore the density and entropy arrays as we already have them but check they are correct
	  for (int i=0; i<(Ndata); i++) {
	    ext_EOSfile >> rhoread;
	    if ((rho[i]-rhoread*1E3)/rho[i]>1E-13) {
	       std::cout << "Extended EOS file has different density points than standard file" << std::endl;
	       std::cout << rho[i] << "\t" << rhoread*1E3 << std::endl;
	       std::exit(-1);
	    }
	  }
	  for (int i=0; i<(Ndata2); i++) {
	    ext_EOSfile >> Tread;
	    if ((T[i]-Tread)/T[i]>1E-13) {
	       std::cout << "Extended EOS file has different entropy points than standard file" << std::endl;
	       std::cout << T[i] << "\t" << Tread << "\t" << (T[i]-Tread)/T[i] << std::endl;
	       std::exit(-1);
	    }
	  }

	  
	  Sarr.resize(Ndata, std::vector<double>(Ndata2));
	  carr.resize(Ndata, std::vector<double>(Ndata2));
	  cvarr.resize(Ndata, std::vector<double>(Ndata2));
	  KPAflag_arr.resize(Ndata, std::vector<int>(Ndata2));

	  SarrT.resize(Ndata2, std::vector<double>(Ndata));
	  carrT.resize(Ndata2, std::vector<double>(Ndata));
	  cvarrT.resize(Ndata2, std::vector<double>(Ndata));
	  KPAflag_arrT.resize(Ndata2, std::vector<int>(Ndata));

	  

	  //Read in the entropy array
	  for (int i=0; i<Ndata2; i++) {
	    for (int j=0; j<Ndata; j++) {
	      ext_EOSfile >> Sread;
	      //std::cout << i << "\t" << j << "\t" << Sread << std::endl;
	      Sarr[j][i]=Sread*1E6;
	    }
	  }
	  SarrT=VecDoub::Mat2DRotate(Sarr);

	  //Read in the sound speed array
	  for (int i=0; i<Ndata2; i++) {
	    for (int j=0; j<Ndata; j++) {
	      ext_EOSfile >> Sread;
	      //std::cout << i << "\t" << j << "\t" << pread << std::endl;
	      carr[j][i]=Sread/1E2;
	    }
	  }
	  carrT=VecDoub::Mat2DRotate(carr);

	  //Read in the sp. heat capacity array
	  for (int i=0; i<Ndata2; i++) {
	    for (int j=0; j<Ndata; j++) {
	      ext_EOSfile >> Sread;
	      //std::cout << i << "\t" << j << "\t" << pread << std::endl;
	      cvarr[j][i]=Sread*1E6;
	    }
	  }
	  cvarrT=VecDoub::Mat2DRotate(cvarr);

	  //Read in the KPA flag array
	  for (int i=0; i<Ndata2; i++) {
	    for (int j=0; j<Ndata; j++) {
	      ext_EOSfile >> intread;
	      //std::cout << i << "\t" << j << "\t" << pread << std::endl;
	      KPAflag_arr[j][i]=intread;
	    }
	  }
	  KPAflag_arrT=VecDoub::Mat2DRotate(KPAflag_arr);
	}


	
	
      break;
      }


      
      ///////////////////////////////////////////////////////
    case 2: //Tabulated EOS in GADGET rho-S format
      {
	//Read in the number of data points making up the EOS table
	std_EOSfile >> temp;
	Ndata=std::atof(temp.c_str());
	//std::cout<< Ndata << std::endl;

	std_EOSfile >> temp;
	Ndata2=std::atof(temp.c_str());
	//std::cout<< Ndata2 << std::endl;

	//resize arrays
	rho.resize(Ndata);
	S.resize(Ndata2);

	rhoarr.resize(Ndata, std::vector<double>(Ndata2));
	Sarr.resize(Ndata, std::vector<double>(Ndata2));
	parr.resize(Ndata, std::vector<double>(Ndata2));
	Tarr.resize(Ndata, std::vector<double>(Ndata2));
	Earr.resize(Ndata, std::vector<double>(Ndata2));
	carr.resize(Ndata, std::vector<double>(Ndata2));

	rhoarrT.resize(Ndata2, std::vector<double>(Ndata));
	SarrT.resize(Ndata2, std::vector<double>(Ndata));
	parrT.resize(Ndata2, std::vector<double>(Ndata));
	TarrT.resize(Ndata2, std::vector<double>(Ndata));
	EarrT.resize(Ndata2, std::vector<double>(Ndata));
	carrT.resize(Ndata2, std::vector<double>(Ndata));

	
	//Read in the density array
	for (int i=0; i<Ndata; i++) {
	  std_EOSfile >> rhoread;
	  rho[i]=rhoread*1E3;
	}
	//std::cout << rho[0] << std::endl;

	//Read in the entropy array
	for (int i=0; i<Ndata2; i++) {
	  std_EOSfile >> Sread;
	  S[i]=Sread/1E4;
	}

	
	//Make the S and rho 2D arrays
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    rhoarr[j][i]=rho[j];
	    Sarr[j][i]=S[i];
	  }
	}
	rhoarrT=VecDoub::Mat2DRotate(rhoarr);
	SarrT=VecDoub::Mat2DRotate(Sarr);

	//Read in the pressure array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    parr[j][i]=pread/10.;
	  }
	}
	parrT=VecDoub::Mat2DRotate(parr);

	//Read in the temperature array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;	    
	    Tarr[j][i]=pread;
	  }
	}
	TarrT=VecDoub::Mat2DRotate(Tarr);

	
	//Read in the energy array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    //std::cout << i << "\t" << j << "\t" << pread << std::endl;	    
	    Earr[j][i]=pread*1E-4;
	  }
	}
	EarrT=VecDoub::Mat2DRotate(Earr);

	//Read in the sound speed array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    // std::cout << i << "\t" << j << "\t" << pread << std::endl;
	    carr[j][i]=pread/100.0;
	  }
	}
	carrT=VecDoub::Mat2DRotate(carr);
	//std::cout << "final val "<<(pread-3.49746749e+07)/3.49746749e+07<< std::endl;

	//if an extended EOS table is provided, also extract the other thermo parameters
	if (flag_ext) {
	  //std::cout << "Read the extended table" << std::endl;

	  //Read in the number of data points and check they are the same as the standard table
	  ext_EOSfile >> temp;
	  if (Ndata!=std::atof(temp.c_str())){
	      std::cout << "Extended EOS file has a different number of points than standard file" << std::endl;
	      std::exit(-1);
	    }
	  ext_EOSfile >> temp;
	  if (Ndata2!=std::atof(temp.c_str())){
	      std::cout << "Extended EOS file has a different number of points than standard file" << std::endl;
	      std::exit(-1);
	    }

	  //ignore the density and entropy arrays as we already have them but check they are correct
	  for (int i=0; i<(Ndata); i++) {
	    ext_EOSfile >> rhoread;
	    if ((rho[i]-rhoread*1E3)/rho[i]>1E-13) {
	       std::cout << "Extended EOS file has different density points than standard file" << std::endl;
	       std::cout << rho[i] << "\t" << rhoread*1E3 << std::endl;
	       std::exit(-1);
	    }
	  }
	  for (int i=0; i<(Ndata2); i++) {
	    ext_EOSfile >> Sread;
	    if ((S[i]-Sread*1E-4)/S[i]>1E-13) {
	       std::cout << "Extended EOS file has different entropy points than standard file" << std::endl;
	       std::cout << S[i] << "\t" << Sread*1E-4 << "\t" << (S[i]-Sread*1E-4)/S[i] << std::endl;
	       std::exit(-1);
	    }
	  }

	  Farr.resize(Ndata, std::vector<double>(Ndata2));
	  KPAflag_arr.resize(Ndata, std::vector<int>(Ndata2));
	  MDQflag_arr.resize(Ndata, std::vector<int>(Ndata2));

	  FarrT.resize(Ndata2, std::vector<double>(Ndata));
	  KPAflag_arrT.resize(Ndata2, std::vector<int>(Ndata));
	  MDQflag_arrT.resize(Ndata2, std::vector<int>(Ndata));
	  

	  //Read in the helmholtz free energy array
	  for (int i=0; i<Ndata2; i++) {
	    for (int j=0; j<Ndata; j++) {
	      ext_EOSfile >> pread;
	      //std::cout << i << "\t" << j << "\t" << pread << std::endl;
	      Farr[j][i]=pread*1E-4;
	    }
	  }
	  FarrT=VecDoub::Mat2DRotate(Farr);

	  //Read in the KPA flag array
	  for (int i=0; i<Ndata2; i++) {
	    for (int j=0; j<Ndata; j++) {
	      ext_EOSfile >> intread;
	      //std::cout << i << "\t" << j << "\t" << pread << std::endl;
	      KPAflag_arr[j][i]=intread;
	    }
	  }
	  KPAflag_arrT=VecDoub::Mat2DRotate(KPAflag_arr);

	  //Read in the MDQ flag array
	  for (int i=0; i<Ndata2; i++) {
	    for (int j=0; j<Ndata; j++) {
	      ext_EOSfile >> intread;
	      //std::cout << i << "\t" << j << "\t" << pread << std::endl;
	      MDQflag_arr[j][i]=intread;
	    }
	  }
	  MDQflag_arrT=VecDoub::Mat2DRotate(MDQflag_arr);

	}

      
	break;
      }

    ///////////////////////////////////////////////////////
    case 3: //Tabulated EOS in the style of Senft & Stewart, 2018 (similar to SESAME but different)
      {
	
	//Ignore the INDEX and 201 card for now
	std_EOSfile >> temp;
	while (temp.compare("301")!=0) {
	  std_EOSfile >> temp;
	  //std::cout << temp << std::endl;
	}
	std_EOSfile >> temp;
	std_EOSfile >> temp;
	std_EOSfile >> temp;

	//Extract the number of data points
	std_EOSfile >> temp;
	Ndata=std::atof(temp.c_str());
	std_EOSfile >> temp;
	Ndata2=std::atof(temp.c_str());

	//std::cout << "N " << Ndata << "\t" << Ndata2 << std::endl;

	
	//resize arrays
	rho.resize(Ndata);
	T.resize(Ndata2);

	rhoarr.resize(Ndata, std::vector<double>(Ndata2));
	Tarr.resize(Ndata, std::vector<double>(Ndata2));
	parr.resize(Ndata, std::vector<double>(Ndata2));
	Earr.resize(Ndata, std::vector<double>(Ndata2));
	Sarr.resize(Ndata, std::vector<double>(Ndata2));
	carr.resize(Ndata, std::vector<double>(Ndata2));

	rhoarrT.resize(Ndata2, std::vector<double>(Ndata));
	TarrT.resize(Ndata2, std::vector<double>(Ndata));
	parrT.resize(Ndata2, std::vector<double>(Ndata));
	EarrT.resize(Ndata2, std::vector<double>(Ndata));
	SarrT.resize(Ndata2, std::vector<double>(Ndata));
	carrT.resize(Ndata2, std::vector<double>(Ndata));


	
	//Read in the density array
	for (int i=0; i<Ndata; i++) {
	  std_EOSfile >> rhoread;
	  rho[i]=rhoread*1E3;
	}
	//std::cout << rho[1] << "\t" << rho[-1] << "\t" << rho[Ndata-1] << "\t" << rho[Ndata] << std::endl;

	//Read in the temperature array
	for (int i=0; i<Ndata2; i++) {
	  std_EOSfile >> Tread;
	  T[i]=Tread;
	}

	//std::cout << T[0] << "\t" << T[Ndata2-1] << std::endl;

	//Make the T and rho 2D arrays
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    rhoarr[j][i]=rho[j];
	    Tarr[j][i]=T[i];
	  }
	}
	rhoarrT=VecDoub::Mat2DRotate(rhoarr);
	TarrT=VecDoub::Mat2DRotate(Tarr);
	

	//Read in the pressure array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    parr[j][i]=pread*1E9;
	  }
	}
	parrT=VecDoub::Mat2DRotate(parr);

	
	//Read in the pressure array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> pread;
	    Earr[j][i]=pread*1E6;
	  }
	}
	EarrT=VecDoub::Mat2DRotate(Earr);

	
	//Read in the pressure array
	for (int i=0; i<Ndata2; i++) {
	  for (int j=0; j<Ndata; j++) {
	    std_EOSfile >> Sread;
	    Sarr[j][i]=Sread*1E6;
	  }
	}
	SarrT=VecDoub::Mat2DRotate(Sarr);

	//std:: cout << "last " << Sarr[Ndata-1][Ndata2-1] << std:: endl;

	
	// //Read in the pressure array
	// for (int i=0; i<Ndata2; i++) {
	//   for (int j=0; j<Ndata; j++) {
	//     std_EOSfile >> pread;
	//     carr[j][i]=pread/100.0;

	//   }
	// }
	// carrT=VecDoub::Mat2DRotate(carr);

	// std:: cout << "last " << carr[Ndata-1][Ndata2-1] << std:: endl;

	

	break;

      }

    default:
      {
      break;
      }
      
    }
      
  
  //Close the file
  std_EOSfile.close();
  if (flag_ext==1){
    ext_EOSfile.close();
  }
  
}


///////////////////////////////////////////////////////////////
//Function to write the name of the EOS file
void EOS::write_binary(std::ofstream& file, int flag_file_format)
{

  if (flag_file_format==1){
    size_t size;

    size=std_fname.size();
    file.write((char*)&size, sizeof(size));
    file.write ((char*)&std_fname[0], size);

    size=ext_fname.size();
    file.write((char*)&size, sizeof(size));
    if (size!=0){
      file.write ((char*)&ext_fname[0], size);
    }
    
    file.write ((char*)&EOS_type, sizeof(int));

    file.write ((char*)&flag_EOS, sizeof(int));
    file.write ((char*)&flag_ext, sizeof(int));
    file.write ((char*)&flag_interp, sizeof(int));
    file.write ((char*)&rho_interp_min, sizeof(double));

    file.write ((char*)&Ndata, sizeof(int));
    file.write ((char*)&Ndata2, sizeof(int));

  }
  else {
  
    //Set standard string length in characters
    int string_length=200;
    char temp_char[string_length];
  

    std::string temp_string=std_fname;
    temp_string.insert(temp_string.end(), string_length - temp_string.size(), ' ');
    std::strcpy(temp_char, temp_string.c_str());
    file.write (temp_char, string_length*sizeof(char));

    file.write ((char*)&EOS_type, sizeof(int));

  }
}



///////////////////////////////////////////////////////////////
//Function to read EOS from binary
void EOS::read_binary(std::ifstream& file, int flag_file_format)
{
  if (flag_file_format==1){
    size_t size;

    
    file.read((char*)&size, sizeof(size));
    std_fname.resize(size);
    file.read ((char*)&std_fname[0], size);

    file.read((char*)&size, sizeof(size));
    if (size!=0){
      ext_fname.resize(size);
      file.read ((char*)&ext_fname[0], size);
    }

    file.read ((char*)&EOS_type, sizeof(int));

    file.read ((char*)&flag_EOS, sizeof(int));
    file.read ((char*)&flag_ext, sizeof(int));
    file.read ((char*)&flag_interp, sizeof(int));
    file.read ((char*)&rho_interp_min, sizeof(double));

    file.read ((char*)&Ndata, sizeof(int));
    file.read ((char*)&Ndata2, sizeof(int));


  }
  else {
  
    //set string length
    int string_length = 200;
    char temp_char[string_length+1];
    temp_char[string_length]=0; //this stops the string from reading beyond char

    file.read(temp_char, string_length*sizeof(char));
    std::string temp_string=temp_char;
    temp_string.erase(remove_if(temp_string.begin(), temp_string.end(), isspace), temp_string.end()); //remove white space
    std_fname=temp_string;

    file.read ((char*)&EOS_type, sizeof(int));

  }
  
}

namespace {

/**
 * \brief Indices and fraction used to interpolate between two EOS grid points.
 */
struct EOS_interpolation_bracket
{
  std::size_t first;
  std::size_t second;
  double fraction;
};

/**
 * \brief Find the tabulated points surrounding an EOS interpolation request.
 *
 * \param grid Fixed grid to search in its supplied order.
 * \param value Requested value on the grid.
 * \param variable_name Name of the requested thermodynamic variable.
 * \param EOS_file_name Name of the EOS file containing the grid.
 * \param flag_clamp_out_of_range Whether to clamp an out-of-range request.
 * \param flag_allow_multiple Whether to use the first of multiple matches.
 * \param flag_verbosity Output verbosity used for intermediate warnings.
 * \return Adjacent grid indices in the supplied order and the interpolation fraction.
 * \throws EOS_bounds_error If the request is invalid or has multiple brackets.
 */
inline EOS_interpolation_bracket find_EOS_interpolation_bracket(
  const std::vector<double>& grid, double value,
  const std::string& variable_name, const std::string& EOS_file_name,
  bool flag_clamp_out_of_range, bool flag_allow_multiple, int flag_verbosity)
{
  //Check that the grid contains enough values for interpolation
  if (grid.size()<2){
    throw EOS_bounds_error("EOS interpolation grid for "+variable_name+
			   " contains fewer than two values in "+EOS_file_name);
  }

  //Check that the requested value is finite
  if (!std::isfinite(value)){
    throw EOS_bounds_error("EOS interpolation request for "+variable_name+
			   " is not finite in "+EOS_file_name);
  }

  //Check that the fixed grid is finite and find its numerical bounds
  double grid_min=grid[0];
  double grid_max=grid[0];
  std::size_t grid_min_index=0;
  std::size_t grid_max_index=0;
  for (std::size_t count=0; count<grid.size(); ++count){
    if (!std::isfinite(grid[count])){
      throw EOS_bounds_error("EOS interpolation grid for "+variable_name+
			     " contains a non-finite value in "+EOS_file_name);
    }
    if (grid[count]<grid_min){
      grid_min=grid[count];
      grid_min_index=count;
    }
    if (grid[count]>grid_max){
      grid_max=grid[count];
      grid_max_index=count;
    }
  }

  //Check that the requested value lies within the numerical grid bounds
  if ((value<grid_min)||(value>grid_max)){
    std::ostringstream message;
    message << std::setprecision(17)
	    << "EOS interpolation request for " << variable_name << "=" << value
	    << " is outside [" << grid_min << ", " << grid_max
	    << "] in " << EOS_file_name;

    //Clamp intermediate calculations to the first limiting value in EOS order
    if (flag_clamp_out_of_range){
      std::size_t clamp_index=(value<grid_min) ? grid_min_index : grid_max_index;
      if (flag_verbosity==3){
	std::cerr << "Warning: " << message.str() << ". Clamping to "
		  << variable_name << "=" << std::setprecision(17)
		  << grid[clamp_index] << " at EOS index " << clamp_index
		  << " for this intermediate calculation." << std::endl;
      }
      EOS_interpolation_bracket bracket={clamp_index,clamp_index,0.0};
      return bracket;
    }

    throw EOS_bounds_error(message.str());
  }

  //Find all exact values and adjacent brackets in the supplied EOS order
  std::vector<EOS_interpolation_bracket> brackets;
  for (std::size_t count=0; count<grid.size(); ++count){
    if (grid[count]==value){
      EOS_interpolation_bracket bracket={count,count,0.0};
      brackets.push_back(bracket);
    }
    else if ((count>0)&&
	     (((grid[count-1]<value)&&(value<grid[count]))||
	      ((grid[count-1]>value)&&(value>grid[count])))){
      EOS_interpolation_bracket bracket={count-1,count,0.0};
      bracket.fraction=(value-grid[bracket.first])/
	(grid[bracket.second]-grid[bracket.first]);
      brackets.push_back(bracket);
    }
  }

  //Report every possible branch without changing their EOS order
  if (brackets.size()>1){
    std::ostringstream message;
    message << std::setprecision(17)
	    << "EOS interpolation request for " << variable_name << "=" << value
	    << " has " << brackets.size() << " matches in the fixed grid from "
	    << EOS_file_name << ". Matches in EOS order:";
    for (std::size_t count=0; count<brackets.size(); ++count){
      message << " [" << brackets[count].first;
      if (brackets[count].second!=brackets[count].first){
	message << "-" << brackets[count].second;
      }
      message << ": " << grid[brackets[count].first];
      if (brackets[count].second!=brackets[count].first){
	message << " to " << grid[brackets[count].second];
      }
      message << "]";
    }

    //Use the first branch only for permitted intermediate EOS calculations
    if (flag_allow_multiple){
      if (flag_verbosity==3){
	std::cerr << "Warning: " << message.str()
		  << ". Using the first match for this intermediate calculation."
		  << std::endl;
      }
      return brackets[0];
    }

    throw EOS_bounds_error(message.str());
  }

  //Return a unique match in the original grid
  if (brackets.size()==1){
    return brackets[0];
  }

  throw EOS_bounds_error("EOS interpolation request for "+variable_name+
			 " has no adjacent bracket in the fixed grid from "+EOS_file_name);
}

}

///////////////////////////////////////////////////////////////
/*Function to calculate requested thermodynamic parameters from the EoS
 */
std::vector<double> EOS::calc_var(std::vector<double> var, std::vector<std::string> var_in,
				 std::vector<std::string> var_out,
				 bool flag_intermediate, int flag_verbosity)
{

  double rhoi, pi, Ti, Si, ci, cvi, Fi, Ei;
  double frac1, frac2, temp1, temp2;
  std::vector<double> output=std::vector<double>(var_out.size(),std::nan("1"));
  std::vector<std::string>::iterator pos_str;
  int flag_var, ind_out;
  std::vector<double> temp_arr, temp_var_arr;
  EOS_interpolation_bracket bracket1, bracket2;
  bool flag_clamp_out_of_range=flag_intermediate;
  bool flag_allow_multiple=flag_intermediate&&((flag_EOS==1)||(flag_EOS==2));

  switch (flag_EOS)
    {
    case 0:
      {
	//if dealing with pressure
	if ((var_in[0].compare("p")==0)&(var_out[0].compare("rho")==0)){
	  pi=var[0];
	}
	else {
	  std::cout << "Unknown variable request in EOS.calc_var for flag_EOS " << flag_EOS << std::endl;
	  throw (-2);
	  std::exit(-2);
	}
				
  
		//Find the pressure points surrounding the requested pressure
		bracket1=find_EOS_interpolation_bracket(p,pi,"p",std_fname,
						  flag_clamp_out_of_range,
						  flag_allow_multiple,flag_verbosity);

		//if EOS_type is log then do a mixed log/linear interpolation
		if (EOS_type==1){
		  //if low density do a log log interpolation
		  if (rho[bracket1.first]<3.0E3) {
		    //Use the tabulated density directly when pressure is on the grid
		    if (bracket1.first==bracket1.second){
		      rhoi=rho[bracket1.first];
		    }
		    else {
		      rhoi=pow(10.0, (log10(rho[bracket1.first])+
				 (log10(pi)-log10(p[bracket1.first]))*
				 (log10(rho[bracket1.second])-log10(rho[bracket1.first]))/
				 (log10(p[bracket1.second])-log10(p[bracket1.first]))));
		    }
		    output[0]=rhoi;
		    return output;
		  }
		  //else do linear interpolation
		  else {
		    rhoi=rho[bracket1.first]*(1.0-bracket1.fraction)+
		      rho[bracket1.second]*bracket1.fraction;
		    output[0]=rhoi;
		    return output;
		  }
	}

		else {
		  //linearly interpolate to find the density
		  rhoi=rho[bracket1.first]*(1.0-bracket1.fraction)+
		    rho[bracket1.second]*bracket1.fraction;
		  output[0]=rhoi;
		  return output;
	}
	

	break;
      }

      ////////////////////////////////////////////////////
    case 1: 
      {
	//find which set of variables we are dealing with
	if ((var_in[0].compare("rho")==0)&(var_in[1].compare("T")==0)){
	  rhoi=var[0];
	  Ti=var[1];
	  flag_var=0;
	}
	else if ((var_in[0].compare("T")==0)&(var_in[1].compare("rho")==0)){
	  rhoi=var[1];
	  Ti=var[0];
	  flag_var=0;
	}
	else {
	  std::cout << "Unknown variable request in EOS.calc_var for flag_EOS " << flag_EOS << std::endl;
	  throw (-2);
	  std::exit(-2);
	}

	
	switch(flag_var)
	  {
		  case 0: // rho-T
		    {
		      //Find the grid points surrounding rho and T
		      bracket1=find_EOS_interpolation_bracket(rho,rhoi,"rho",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      bracket2=find_EOS_interpolation_bracket(T,Ti,"T",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      frac1=bracket1.fraction;
		      frac2=bracket2.fraction;

	      //pressure
	      pos_str=find(var_out.begin(), var_out.end(), "p");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for p
			temp1=parr[bracket1.first][bracket2.first]*(1-frac2)+parr[bracket1.first][bracket2.second]*frac2;
			temp2=parr[bracket1.second][bracket2.first]*(1-frac2)+parr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }


	      //energy
	      pos_str=find(var_out.begin(), var_out.end(), "E");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for E
			temp1=Earr[bracket1.first][bracket2.first]*(1-frac2)+Earr[bracket1.first][bracket2.second]*frac2;
			temp2=Earr[bracket1.second][bracket2.first]*(1-frac2)+Earr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //Helmholtz
	      pos_str=find(var_out.begin(), var_out.end(), "F");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for F
			temp1=Farr[bracket1.first][bracket2.first]*(1-frac2)+Farr[bracket1.first][bracket2.second]*frac2;
			temp2=Farr[bracket1.second][bracket2.first]*(1-frac2)+Farr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      if (flag_ext==1)
		{
		  //entropy
		  pos_str=find(var_out.begin(), var_out.end(), "S");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for S
			    temp1=Sarr[bracket1.first][bracket2.first]*(1-frac2)+Sarr[bracket1.first][bracket2.second]*frac2;
			    temp2=Sarr[bracket1.second][bracket2.first]*(1-frac2)+Sarr[bracket1.second][bracket2.second]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }

		  //sound speed
		  pos_str=find(var_out.begin(), var_out.end(), "c");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for c
			    temp1=carr[bracket1.first][bracket2.first]*(1-frac2)+carr[bracket1.first][bracket2.second]*frac2;
			    temp2=carr[bracket1.second][bracket2.first]*(1-frac2)+carr[bracket1.second][bracket2.second]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
	      
		  //specific heat
		  pos_str=find(var_out.begin(), var_out.end(), "cv");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for cv
			    temp1=cvarr[bracket1.first][bracket2.first]*(1-frac2)+cvarr[bracket1.first][bracket2.second]*frac2;
			    temp2=cvarr[bracket1.second][bracket2.first]*(1-frac2)+cvarr[bracket1.second][bracket2.second]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
	      
		  //KPA_flag
		  pos_str=find(var_out.begin(), var_out.end(), "KPAflag");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for KPAflag
			    temp1=KPAflag_arr[bracket1.first][bracket2.first]*(1-frac2)+KPAflag_arr[bracket1.first][bracket2.second]*frac2;
			    temp2=KPAflag_arr[bracket1.second][bracket2.first]*(1-frac2)+KPAflag_arr[bracket1.second][bracket2.second]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
		}
	      


	      return output;
	      break;
	    }
	  }
	

	return output;

	break;
      }

      ////////////////////////////////////////////////////////////
    case 2:
      {
	
	//find which set of variables are we are dealing with
	//rho-S
	if ((var_in[0].compare("rho")==0)&(var_in[1].compare("S")==0)){
	  rhoi=var[0];
	  Si=var[1];
	  flag_var=0;
	}
	else if ((var_in[0].compare("S")==0)&(var_in[1].compare("rho")==0)){
	  rhoi=var[1];
	  Si=var[0];
	  flag_var=0;
	}
	//p-S
	else if ((var_in[0].compare("S")==0)&(var_in[1].compare("p")==0)){
	  Si=var[0];
	  pi=var[1];
	  flag_var=1;
	}
	else if ((var_in[0].compare("p")==0)&(var_in[1].compare("S")==0)){
	  pi=var[0];
	  Si=var[1];
	  flag_var=1;
	}
	//p-E
	else if ((var_in[0].compare("E")==0)&(var_in[1].compare("p")==0)){
	  Ei=var[0];
	  pi=var[1];
	  flag_var=2;
	}
	else if ((var_in[0].compare("p")==0)&(var_in[1].compare("E")==0)){
	  pi=var[0];
	  Ei=var[1];
	  flag_var=2;
	}
	//p-rho
	else if ((var_in[0].compare("rho")==0)&(var_in[1].compare("p")==0)){
	  rhoi=var[0];
	  pi=var[1];
	  flag_var=3;
	}
	else if ((var_in[0].compare("p")==0)&(var_in[1].compare("rho")==0)){
	  pi=var[0];
	  rhoi=var[1];
	  flag_var=3;
	}
	else {
	  std::cout << "Unknown variable request in EOS.calc_var for flag_EOS " << flag_EOS << std::endl;
	  throw(-2);
	  std::exit(-2);
	}

	//for cases 1 and 2 rho-S, X-S and rho-X find the fractions and do the awkward variables
	switch(flag_var) 
	  {
		  case 0: //rho-S
		    {

		      //Find the grid points surrounding rho and S
		      bracket1=find_EOS_interpolation_bracket(rho,rhoi,"rho",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      bracket2=find_EOS_interpolation_bracket(S,Si,"S",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      frac1=bracket1.fraction;
		      frac2=bracket2.fraction;

	      break;

	    }
	    
	   ///////////////
		  case 1: //p-S
		    {

		      //Find the grid points surrounding S
		      bracket2=find_EOS_interpolation_bracket(S,Si,"S",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      frac2=bracket2.fraction;

		      //now define the array of pressure linearly interpolated between the S points
		      temp_var_arr.resize(Ndata);
		      temp_arr.resize(Ndata);
		      temp_var_arr=VecDoub::ScalMultiply((1.0-frac2),parrT[bracket2.first]);
		      temp_arr=VecDoub::ScalMultiply(frac2, parrT[bracket2.second]);
		      temp_var_arr=VecDoub::VecAdd(temp_var_arr, temp_arr);


		      //Find the pressure points surrounding the requested pressure
		      bracket1=find_EOS_interpolation_bracket(temp_var_arr,pi,"p",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      frac1=bracket1.fraction;

	      //density
	      pos_str=find(var_out.begin(), var_out.end(), "rho");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
			output[ind_out]=rho[bracket1.first]*(1-frac1)+rho[bracket1.second]*frac1;
	      }
	      break;

	    }
	     
	   ///////////////
		  case 3: //p-rho
		    {

		      //Find the grid points surrounding rho
		      bracket1=find_EOS_interpolation_bracket(rho,rhoi,"rho",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      frac1=bracket1.fraction;

		      //now define the array of pressure linearly interpolated between the rho points
		      temp_var_arr.resize(Ndata2);
		      temp_arr.resize(Ndata2);
		      temp_var_arr=VecDoub::ScalMultiply((1.0-frac1),parr[bracket1.first]);
		      temp_arr=VecDoub::ScalMultiply(frac1, parr[bracket1.second]);
		      temp_var_arr=VecDoub::VecAdd(temp_var_arr, temp_arr);


		      //Find the pressure points surrounding the requested pressure
		      bracket2=find_EOS_interpolation_bracket(temp_var_arr,pi,"p",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      frac2=bracket2.fraction;

	      //entropy
	      pos_str=find(var_out.begin(), var_out.end(), "S");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
			output[ind_out]=S[bracket2.first]*(1-frac2)+S[bracket2.second]*frac2;
	      }
	      break;

	    }
	  }

	//for cases 1 and 2 rho-S, X-S and rho-X now do interpolation for the other variables
	switch(flag_var) 
	  {

	  case 0: case 1: case 3:
	    {
	      //pressure
	      pos_str=find(var_out.begin(), var_out.end(), "p");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for p
			temp1=parr[bracket1.first][bracket2.first]*(1-frac2)+parr[bracket1.first][bracket2.second]*frac2;
			temp2=parr[bracket1.second][bracket2.first]*(1-frac2)+parr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      
	      //temperature
	      pos_str=find(var_out.begin(), var_out.end(), "T");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for T
			temp1=Tarr[bracket1.first][bracket2.first]*(1-frac2)+Tarr[bracket1.first][bracket2.second]*frac2;
			temp2=Tarr[bracket1.second][bracket2.first]*(1-frac2)+Tarr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //energy
	      pos_str=find(var_out.begin(), var_out.end(), "E");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for E
			temp1=Earr[bracket1.first][bracket2.first]*(1-frac2)+Earr[bracket1.first][bracket2.second]*frac2;
			temp2=Earr[bracket1.second][bracket2.first]*(1-frac2)+Earr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //sound speed
	      pos_str=find(var_out.begin(), var_out.end(), "c");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for c
			temp1=carr[bracket1.first][bracket2.first]*(1-frac2)+carr[bracket1.first][bracket2.second]*frac2;
			temp2=carr[bracket1.second][bracket2.first]*(1-frac2)+carr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      if (flag_ext==1)
		{
		  
		  //Helmholtz
		  pos_str=find(var_out.begin(), var_out.end(), "F");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for F
			    temp1=Farr[bracket1.first][bracket2.first]*(1-frac2)+Farr[bracket1.first][bracket2.second]*frac2;
			    temp2=Farr[bracket1.second][bracket2.first]*(1-frac2)+Farr[bracket1.second][bracket2.second]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
	      
		  //KPA_flag
		  pos_str=find(var_out.begin(), var_out.end(), "KPAflag");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for KPAflag
			    temp1=KPAflag_arr[bracket1.first][bracket2.first]*(1-frac2)+KPAflag_arr[bracket1.first][bracket2.second]*frac2;
			    temp2=KPAflag_arr[bracket1.second][bracket2.first]*(1-frac2)+KPAflag_arr[bracket1.second][bracket2.second]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }

		  //MDQ_flag
		  pos_str=find(var_out.begin(), var_out.end(), "MDQflag");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for MDQflag
			    temp1=MDQflag_arr[bracket1.first][bracket2.first]*(1-frac2)+MDQflag_arr[bracket1.first][bracket2.second]*frac2;
			    temp2=MDQflag_arr[bracket1.second][bracket2.first]*(1-frac2)+MDQflag_arr[bracket1.second][bracket2.second]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
		}

	    
	      return output;
	      break;
	    }

	    //Now let's get round to dealing with p-E examples
	  case 2:
	    {
	      return output;
	      break;
	    }

	  }
	
	return output;
	break;
      }

      ///////////////
    case 3:
      {

	//find which set of variables we are dealing with
	if ((var_in[0].compare("rho")==0)&(var_in[1].compare("T")==0)){
	  rhoi=var[0];
	  Ti=var[1];
	  flag_var=0;
	}
	else if ((var_in[0].compare("T")==0)&(var_in[1].compare("rho")==0)){
	  rhoi=var[1];
	  Ti=var[0];
	  flag_var=0;
	}
	else {
	  std::cout << "Unknown variable request in EOS.calc_var for flag_EOS " << flag_EOS << std::endl;
	  throw(-2);
	  std::exit(-2);
	}

	
	switch(flag_var)
	  {
		  case 0:
		    {
		      //Find the grid points surrounding rho and T
		      bracket1=find_EOS_interpolation_bracket(rho,rhoi,"rho",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      bracket2=find_EOS_interpolation_bracket(T,Ti,"T",std_fname,
							flag_clamp_out_of_range,
							flag_allow_multiple,flag_verbosity);
		      frac1=bracket1.fraction;
		      frac2=bracket2.fraction;

	      //pressure
	      pos_str=find(var_out.begin(), var_out.end(), "p");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for p
			temp1=parr[bracket1.first][bracket2.first]*(1-frac2)+parr[bracket1.first][bracket2.second]*frac2;
			temp2=parr[bracket1.second][bracket2.first]*(1-frac2)+parr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }


	      //energy
	      pos_str=find(var_out.begin(), var_out.end(), "E");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for E
			temp1=Earr[bracket1.first][bracket2.first]*(1-frac2)+Earr[bracket1.first][bracket2.second]*frac2;
			temp2=Earr[bracket1.second][bracket2.first]*(1-frac2)+Earr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //entropy
	      pos_str=find(var_out.begin(), var_out.end(), "S");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for S
			temp1=Sarr[bracket1.first][bracket2.first]*(1-frac2)+Sarr[bracket1.first][bracket2.second]*frac2;
			temp2=Sarr[bracket1.second][bracket2.first]*(1-frac2)+Sarr[bracket1.second][bracket2.second]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }


	      return output;
	      break;
	    }
	  }

	return output;
	break;
      }



    }
  
  return output;
}


//Function required for finding p-E points
//XXXX NEEDS FINISHING
// template <class T>
// struct zero_S_p_deriv
// { // Functor also returning 1st derivative.
//   zero_S_p_deriv(T const& p_find, T const& E_find, EOS EOS) : p(p_find), E(E_find), EOS(EOS)
//   { // Constructor stores value a to find root of,
//     // for example: calling cbrt_functor_deriv<T>(a) to use to get cube root of a.
//   }
//   std::pair<T, T> operator()(T const& S)
//   {
//     // Return both f(x) and f'(x).
//     std::vector<double> var = [p, S];
//     std::vector<std::string> var_in = ["p", "S"];
//     std::vector<std::string> var_out =["E"];
//     std::vector<double> var_calc = EOS.calc_var(var, var_in,  var_out);
//     T fS = var_calc[0] - E;                // Difference (estimate x^3 - value).
//     T dS =  3 * x*x;                 // 1st derivative = 3x^2.
//     return std::make_pair(fS, dS);   // 'return' both fx and dx.
//   }
// private:
//   T a;                               // Store value to be 'cube_rooted'.
// };
