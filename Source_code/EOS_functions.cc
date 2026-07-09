//SJL: 10/15
/*
Function for the class structure for an EOS for the HERCULES code
*/

#include "header.h"

//include read/write files
#include <fstream>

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

///////////////////////////////////////////////////////////////
/*Function to calculate requested thermodynamic parameters from the EoS
 */
std::vector<double> EOS::calc_var(std::vector<double> var, std::vector<std::string> var_in, std::vector<std::string> var_out)
{

  double rhoi, pi, Ti, Si, ci, cvi, Fi, Ei;
  double frac1, frac2, temp1, temp2;
  std::vector<double> output=std::vector<double>(var_out.size(),std::nan("1"));
  std::vector<double>::iterator pos;
  std::vector<std::string>::iterator pos_str;
  int flag_var, ind, ind1, ind2, ind_out;
  std::vector<double> temp_arr, temp_var_arr;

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
				
  
	//Search the pressure vector to find the nearest pressure
	pos=std::lower_bound (p.begin(), p.end(), pi);
	pos=pos-1;
	ind=std::distance(p.begin(), pos);

	//if EOS_type is log then do a mixed log/linear interpolation
	if (EOS_type==1){
	  //if low density do a log log interpolation
	  if (rho[ind]<3.0E3) {
	    rhoi=pow(10.0, (log10(rho[ind])+(log10(pi)-log10(p[ind]))*(log10(rho[ind+1])-log10(rho[ind]))/(log10(p[ind+1]) - log10(p[ind]))));
	    output[0]=rhoi;
	    return output;
	  }
	  //else do linear interpolation
	  else {
	    rhoi=rho[ind]+(pi-p[ind])*(rho[ind+1]-rho[ind])/(p[ind+1] - p[ind]);
	    output[0]=rhoi;
	    return output;
	  }
	}

	else {
	  //linearly interpolate to find the density
	  rhoi=rho[ind]+(pi-p[ind])*(rho[ind+1]-rho[ind])/(p[ind+1] - p[ind]);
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
	      //find the indices for both rho and T
	      pos=std::lower_bound (rho.begin(), rho.end(), rhoi);
	      ind1=std::distance(rho.begin(), pos);

	      //std::cout << rho[ind1] << " " << rho[ind1-1] << " " << rhoi << std::endl; 

	      pos=std::lower_bound (T.begin(), T.end(), Ti);
	      ind2=std::distance(T.begin(), pos);

	      //std::cout << T[ind2] << " " << T[ind2-1] << " " << Ti << std::endl; 

	      //#now linearly interpolate
	      frac1=(rhoi-rho[ind1-1])/(rho[ind1]-rho[ind1-1]);
	      frac2=(Ti-T[ind2-1])/(T[ind2]-T[ind2-1]);

	      //pressure
	      pos_str=find(var_out.begin(), var_out.end(), "p");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for p
		temp1=parr[ind1-1][ind2-1]*(1-frac2)+parr[ind1-1][ind2]*frac2;
		temp2=parr[ind1][ind2-1]*(1-frac2)+parr[ind1][ind2]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }


	      //energy
	      pos_str=find(var_out.begin(), var_out.end(), "E");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for E
		temp1=Earr[ind1-1][ind2-1]*(1-frac2)+Earr[ind1-1][ind2]*frac2;
		temp2=Earr[ind1][ind2-1]*(1-frac2)+Earr[ind1][ind2]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //Helmholtz
	      pos_str=find(var_out.begin(), var_out.end(), "F");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for F
		temp1=Farr[ind1-1][ind2-1]*(1-frac2)+Farr[ind1-1][ind2]*frac2;
		temp2=Farr[ind1][ind2-1]*(1-frac2)+Farr[ind1][ind2]*frac2;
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
		    temp1=Sarr[ind1-1][ind2-1]*(1-frac2)+Sarr[ind1-1][ind2]*frac2;
		    temp2=Sarr[ind1][ind2-1]*(1-frac2)+Sarr[ind1][ind2]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }

		  //sound speed
		  pos_str=find(var_out.begin(), var_out.end(), "c");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for c
		    temp1=carr[ind1-1][ind2-1]*(1-frac2)+carr[ind1-1][ind2]*frac2;
		    temp2=carr[ind1][ind2-1]*(1-frac2)+carr[ind1][ind2]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
	      
		  //specific heat
		  pos_str=find(var_out.begin(), var_out.end(), "cv");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for cv
		    temp1=cvarr[ind1-1][ind2-1]*(1-frac2)+cvarr[ind1-1][ind2]*frac2;
		    temp2=cvarr[ind1][ind2-1]*(1-frac2)+cvarr[ind1][ind2]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
	      
		  //KPA_flag
		  pos_str=find(var_out.begin(), var_out.end(), "KPAflag");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for KPAflag
		    temp1=KPAflag_arr[ind1-1][ind2-1]*(1-frac2)+KPAflag_arr[ind1-1][ind2]*frac2;
		    temp2=KPAflag_arr[ind1][ind2-1]*(1-frac2)+KPAflag_arr[ind1][ind2]*frac2;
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
	      
	      //find the indices for both rho and S
	      pos=std::lower_bound (rho.begin(), rho.end(), rhoi);
	      ind1=std::distance(rho.begin(), pos);
	      //std::cout << rho[ind1-1] << "\t" << rho[ind1] << "\t" << rho[ind1+1]  << "\t" << rhoi << std::endl;

	      pos=std::lower_bound (S.begin(), S.end(), Si);
	      ind2=std::distance(S.begin(), pos);
	      //std::cout << S[ind2-1] << "\t" << S[ind2] << "\t" << S[ind2+1]  << "\t" << Si << std::endl;
       
	
	      //#now linearly interpolate
	      frac1=(rhoi-rho[ind1-1])/(rho[ind1]-rho[ind1-1]);
	      frac2=(Si-S[ind2-1])/(S[ind2]-S[ind2-1]);

	      break;

	    }
	    
	   ///////////////
	  case 1: //p-S
	    {
	      
	      //find the indices for S
	      pos=std::lower_bound (S.begin(), S.end(), Si);
	      ind2=std::distance(S.begin(), pos);
	      //std::cout << Ndata << "\t" << Ndata2 << "\t" << S[ind2-1] << "\t" << S[ind2] << "\t" << S[ind2+1]  << "\t" << Si << std::endl;

	      //now define the array of presure linearly interpolated between the s points
	      frac2=(Si-S[ind2-1])/(S[ind2]-S[ind2-1]);
	      temp_var_arr.resize(Ndata);
	      temp_arr.resize(Ndata);
	      temp_var_arr=VecDoub::ScalMultiply((1.0-frac2),parrT[ind2-1]);
	      temp_arr=VecDoub::ScalMultiply(frac2, parrT[ind2]);
	      temp_var_arr=VecDoub::VecAdd(temp_var_arr, temp_arr);

	      
	      //find the density points that correspond to this pressure
	      //note we DO NOT pick up degenerate values
	      pos=std::lower_bound(temp_var_arr.begin(), temp_var_arr.end(), pi);
	      ind1=std::distance(temp_var_arr.begin(), pos);
	      //std::cout << ind1 << "\t" << temp_var_arr[ind1-1] << "\t" << temp_var_arr[ind1] << "\t" << temp_var_arr[ind1+1]  << "\t" << pi << std::endl;

	      //std::cout << parr[ind1-1][ind2] << "\t" << parr[ind1][ind2] << "\t" << parr[ind1+1][ind2]  << "\t" << pi << std::endl;
	      //std::cout << parr[ind1-1][ind2-1] << "\t" << parr[ind1][ind2-1] << "\t" << parr[ind1+1][ind2-1]  << "\t" << pi << std::endl;

	      //Now find the corresponding variables
	      frac1=(pi-temp_var_arr[ind1-1])/(temp_var_arr[ind1]-temp_var_arr[ind1-1]);

	      //density
	      pos_str=find(var_out.begin(), var_out.end(), "rho");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		output[ind_out]=rho[ind1-1]*(1-frac1)+rho[ind1]*frac1;
	      }
	      break;

	    }
	     
	   ///////////////
	  case 3: //p-rho
	    {
	      
	      //find the indices for rho
	      pos=std::lower_bound (rho.begin(), rho.end(), rhoi);
	      ind1=std::distance(rho.begin(), pos);
	      //std::cout << Ndata << "\t" << Ndata2 << "\t" << rho[ind1-1] << "\t" << rho[ind1] << "\t" << rho[ind1+1]  << "\t" << rhoi << std::endl;

	      //now define the array of presure linearly interpolated between the rho points
	      frac1=(rhoi-rho[ind1-1])/(rho[ind1]-rho[ind1-1]);
	      temp_var_arr.resize(Ndata2);
	      temp_arr.resize(Ndata2);
	      temp_var_arr=VecDoub::ScalMultiply((1.0-frac1),parr[ind1-1]);
	      temp_arr=VecDoub::ScalMultiply(frac1, parr[ind1]);
	      temp_var_arr=VecDoub::VecAdd(temp_var_arr, temp_arr);

	      
	      //find the entropy points that correspond to this pressure
	      //note we DO NOT pick up degenerate values
	      pos=std::lower_bound(temp_var_arr.begin(), temp_var_arr.end(), pi);
	      ind2=std::distance(temp_var_arr.begin(), pos);
	      // std::cout << ind2 << "\t" << temp_var_arr[ind2-1] << "\t" << temp_var_arr[ind2] << "\t" << temp_var_arr[ind2+1]  << "\t" << pi << std::endl;

	      // std::cout << parr[ind2-1][ind1] << "\t" << parr[ind2][ind1] << "\t" << parr[ind2+1][ind1]  << "\t" << pi << std::endl;
	      // std::cout << parr[ind2-1][ind1-1] << "\t" << parr[ind2][ind1-1] << "\t" << parr[ind2+1][ind1-1]  << "\t" << pi << std::endl;

	      //Now find the corresponding variables
	      frac2=(pi-temp_var_arr[ind2-1])/(temp_var_arr[ind2]-temp_var_arr[ind2-1]);

	      //entropy
	      pos_str=find(var_out.begin(), var_out.end(), "S");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		output[ind_out]=S[ind2-1]*(1-frac2)+S[ind2]*frac2;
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
		temp1=parr[ind1-1][ind2-1]*(1-frac2)+parr[ind1-1][ind2]*frac2;
		temp2=parr[ind1][ind2-1]*(1-frac2)+parr[ind1][ind2]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      
	      //temperature
	      pos_str=find(var_out.begin(), var_out.end(), "T");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for T
		temp1=Tarr[ind1-1][ind2-1]*(1-frac2)+Tarr[ind1-1][ind2]*frac2;
		temp2=Tarr[ind1][ind2-1]*(1-frac2)+Tarr[ind1][ind2]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //energy
	      pos_str=find(var_out.begin(), var_out.end(), "E");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for E
		temp1=Earr[ind1-1][ind2-1]*(1-frac2)+Earr[ind1-1][ind2]*frac2;
		temp2=Earr[ind1][ind2-1]*(1-frac2)+Earr[ind1][ind2]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //sound speed
	      pos_str=find(var_out.begin(), var_out.end(), "c");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for c
		temp1=carr[ind1-1][ind2-1]*(1-frac2)+carr[ind1-1][ind2]*frac2;
		temp2=carr[ind1][ind2-1]*(1-frac2)+carr[ind1][ind2]*frac2;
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
		    temp1=Farr[ind1-1][ind2-1]*(1-frac2)+Farr[ind1-1][ind2]*frac2;
		    temp2=Farr[ind1][ind2-1]*(1-frac2)+Farr[ind1][ind2]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }
	      
		  //KPA_flag
		  pos_str=find(var_out.begin(), var_out.end(), "KPAflag");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for KPAflag
		    temp1=KPAflag_arr[ind1-1][ind2-1]*(1-frac2)+KPAflag_arr[ind1-1][ind2]*frac2;
		    temp2=KPAflag_arr[ind1][ind2-1]*(1-frac2)+KPAflag_arr[ind1][ind2]*frac2;
		    output[ind_out]=temp1*(1-frac1)+temp2*frac1;
		  }

		  //MDQ_flag
		  pos_str=find(var_out.begin(), var_out.end(), "MDQflag");
		  if (pos_str!=var_out.end()){
		    ind_out=pos_str - var_out.begin();
		    //std::cout << var_out[ind_out]<< std::endl;
		    //for MDQflag
		    temp1=MDQflag_arr[ind1-1][ind2-1]*(1-frac2)+MDQflag_arr[ind1-1][ind2]*frac2;
		    temp2=MDQflag_arr[ind1][ind2-1]*(1-frac2)+MDQflag_arr[ind1][ind2]*frac2;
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
	      //find the indices for both rho and T
	      pos=std::lower_bound (rho.begin(), rho.end(), rhoi);
	      ind1=std::distance(rho.begin(), pos);

	      //std::cout << rho[ind1] << " " << rho[ind1-1] << " " << rhoi << std::endl; 

	      pos=std::lower_bound (T.begin(), T.end(), Ti);
	      ind2=std::distance(T.begin(), pos);

	      //std::cout << T[ind2] << " " << T[ind2-1] << " " << Ti << std::endl; 

	      //#now linearly interpolate
	      frac1=(rhoi-rho[ind1-1])/(rho[ind1]-rho[ind1-1]);
	      frac2=(Ti-T[ind2-1])/(T[ind2]-T[ind2-1]);

	      //pressure
	      pos_str=find(var_out.begin(), var_out.end(), "p");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for p
		temp1=parr[ind1-1][ind2-1]*(1-frac2)+parr[ind1-1][ind2]*frac2;
		temp2=parr[ind1][ind2-1]*(1-frac2)+parr[ind1][ind2]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }


	      //energy
	      pos_str=find(var_out.begin(), var_out.end(), "E");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for E
		temp1=Earr[ind1-1][ind2-1]*(1-frac2)+Earr[ind1-1][ind2]*frac2;
		temp2=Earr[ind1][ind2-1]*(1-frac2)+Earr[ind1][ind2]*frac2;
		output[ind_out]=temp1*(1-frac1)+temp2*frac1;
	      }

	      //entropy
	      pos_str=find(var_out.begin(), var_out.end(), "S");
	      if (pos_str!=var_out.end()){
		ind_out=pos_str - var_out.begin();
		//std::cout << var_out[ind_out]<< std::endl;
		//for S
		temp1=Sarr[ind1-1][ind2-1]*(1-frac2)+Sarr[ind1-1][ind2]*frac2;
		temp2=Sarr[ind1][ind2-1]*(1-frac2)+Sarr[ind1][ind2]*frac2;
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
