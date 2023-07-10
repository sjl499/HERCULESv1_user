//SJL: 11/15
/*
Functions for the class structure for the parameters for the HERCULES code
*/

#include "header.h"

//Constructor and destructor
// parameters::parameters(){
// }
// parameters::~parameters(){
// }

///////////////////////////////////////////////////////////////
//Function to write parameters to binary
void parameters::write_binary(std::ofstream& file, int flag_file_format)
{
  //Set standard string length in characters
  int string_length=200;
  int var_int;
  char temp_char[string_length];
  size_t size;

  if (flag_file_format==1){
    file.write ((char*)&flag_version, sizeof(int));
    file.write ((char*)&flag_subversion, sizeof(int));
    file.write ((char*)&flag_input_version, sizeof(int));

    size=input_file.size();
    file.write ((char*)&size, sizeof(size)); //print the size of the string first for readin
    file.write ((char*)&input_file[0], size);

    file.write ((char*)&flag_verbosity, sizeof(int));
    
    size=run_name_base.size();
    file.write ((char*)&size, sizeof(size));
    file.write ((char*)&run_name_base[0], size);
    file.write ((char*)&flag_naming, sizeof(int));

    size=run_name.size();
    file.write ((char*)&size, sizeof(size));
    file.write ((char*)&run_name[0], size);

    file.write ((char*)&flag_output_format, sizeof(int));

    var_int=thermo_var_output.size();
    file.write ((char*)&var_int, sizeof(int));
    for (int count=0;count<var_int;++count){
      size=thermo_var_output[count].size();
      file.write ((char*)&size, sizeof(size));
      file.write((char*)&thermo_var_output[count][0], size);
    }

    size=output_dir.size();
    file.write ((char*)&size, sizeof(size));
    file.write ((char*)&output_dir[0], size);

    //various param values
    file.write ((char*)&nint_max, sizeof (nint_max));
    file.write ((char*)&toll, sizeof (toll));
    file.write ((char*)&xi_nint_max, sizeof (xi_nint_max));
    file.write ((char*)&xi_toll, sizeof (xi_toll));
    file.write ((char*)&dxi, sizeof (dxi));

    //flag_start
    file.write ((char*)&flag_start, sizeof (int));
    file.write ((char*)&flag_format_start_file, sizeof (int));
  
    //start_file
    size=start_file.size();
    file.write ((char*)&size, sizeof(size));
    file.write ((char*)&start_file[0], size);

    //other flags
    file.write ((char*)&flag_Mconc, sizeof (flag_Mconc));
    file.write ((char*)&flag_Lconc, sizeof (flag_Lconc));
    file.write ((char*)&flag_iter_print, sizeof (flag_iter_print));

    //Thermal profiles
    //file.write (reinterpret_cast<const char*>(&flag_thermo_profile[0]), 3*sizeof(flag_thermo_profile[0]));

    //Run mode flags and extra params
    file.write ((char*)&flag_run_mode, sizeof(int));
    file.write ((char*)&Ndiv_Xstep, sizeof(int));
    file.write ((char*)&Xstep, sizeof(Xstep));
    file.write ((char*)&Xfinal, sizeof(Xfinal));
    file.write ((char*)&flag_array_toll, sizeof(int));
    file.write ((char*)&toll_array, sizeof(toll_array));
    file.write ((char*)&xi_toll_array, sizeof(xi_toll_array));

    //Rotational profile properties
    file.write (reinterpret_cast<const char*>(&omega_param[0]), 3*sizeof(omega_param[0]));
    
  }
  else{
    //run name
    std::string temp_string=run_name;
    temp_string.insert(temp_string.end(), string_length - temp_string.size(), ' ');
    std::strcpy(temp_char, temp_string.c_str());
    file.write (temp_char, string_length*sizeof(char));

    //various param values
    file.write ((char*)&nint_max, sizeof (nint_max));
    file.write ((char*)&toll, sizeof (toll));
    file.write ((char*)&xi_nint_max, sizeof (xi_nint_max));
    file.write ((char*)&xi_toll, sizeof (xi_toll));
    file.write ((char*)&dxi, sizeof (dxi));

    //flag_start
    file.write ((char*)&flag_start, sizeof (flag_start));
  
    //start_file
    //need to convert string to standard length and char
    temp_string=start_file;
    temp_string.insert(temp_string.end(), string_length - temp_string.size(), ' ');
    std::strcpy(temp_char, temp_string.c_str());
    file.write (temp_char, string_length*sizeof(char));

    //other flags
    file.write ((char*)&flag_Mconc, sizeof (flag_Mconc));
    file.write ((char*)&flag_Lconc, sizeof (flag_Lconc));
    file.write ((char*)&flag_iter_print, sizeof (flag_iter_print));

    //Rotational profile properties
    file.write (reinterpret_cast<const char*>(&omega_param[0]), 3*sizeof(omega_param[0]));
  }

}



///////////////////////////////////////////////////////////////
//Function to read parameters from binary
void parameters::read_binary(std::ifstream& file, int flag_file_format)
{
  
  //set string length
  int string_length = 200;
  int var_int;
  char temp_char[string_length+1];
  std::string temp_str;
  temp_char[string_length]=0; //this stops the string from reading beyond char
  size_t size;
  
  if (flag_file_format==1){
    file.read ((char*)&flag_version, sizeof(int));
    file.read ((char*)&flag_subversion, sizeof(int));
    file.read ((char*)&flag_input_version, sizeof(int));

    file.read ((char*)&size, sizeof(size));
    input_file.resize(size);
    file.read ((char*)&input_file[0], size);
    std::cout << "input file " << input_file <<  std::endl;

    file.read ((char*)&flag_verbosity, sizeof(int));
    std::cout << flag_verbosity << std::endl;
    
    file.read ((char*)&size, sizeof(size));
    run_name_base.resize(size);
    file.read ((char*)&run_name_base[0], size);
    file.read ((char*)&flag_naming, sizeof(int));

    std::cout << "Run name base " <<run_name_base << std::endl;

    file.read ((char*)&size, sizeof(size));
    run_name.resize(size);
    
    file.read ((char*)&run_name[0], size);
    std::cout << "Run name " << run_name << std::endl;

    file.read ((char*)&flag_output_format, sizeof(int));

    std::cout << flag_output_format << std::endl;

    file.read ((char*)&var_int, sizeof(int));
    thermo_var_output.resize(var_int);
    for (int count=0;count<var_int;++count){
      file.read ((char*)&size, sizeof(size));
      thermo_var_output[count].resize(size);
      file.read((char*)&thermo_var_output[count][0], size);
      std::cout << count << " " << thermo_var_output[count] << std::endl;
    }

    file.read ((char*)&size, sizeof(size));
    output_dir.resize(size);
    file.read ((char*)&output_dir[0], size);
    std::cout << output_dir << std::endl;
    
    // various parameters
    file.read((char*)&nint_max, sizeof(int));
    file.read((char*)&toll, sizeof(double));
    file.read((char*)&xi_nint_max, sizeof(int));
    file.read((char*)&xi_toll, sizeof(double));
    file.read((char*)&dxi, sizeof(double));
  
    //flags
    file.read((char*)&flag_start, sizeof(int));
    file.read((char*)&flag_format_start_file, sizeof (int));
  
    //start file
    file.read((char*)&size, sizeof(size));
    start_file.resize(size);
    file.read((char*)&start_file[0], size);
    std::cout << start_file << std::endl;
  
    //other flags
    file.read((char*)&flag_Mconc, sizeof(int));
    file.read((char*)&flag_Lconc, sizeof(int));
    file.read((char*)&flag_iter_print, sizeof(int));

    //Run mode flags and extra params
    file.read((char*)&flag_run_mode, sizeof(int));
    file.read((char*)&Ndiv_Xstep, sizeof(int));
    file.read((char*)&Xstep, sizeof(double));
    file.read((char*)&Xfinal, sizeof(double));
    file.read((char*)&flag_array_toll, sizeof(int));
    file.read((char*)&toll_array, sizeof(double));
    file.read((char*)&xi_toll_array, sizeof(double));

    //rotational profile parameters
    omega_param.resize(3);
    // for (int i=0;i<3;++i){
    //   file.read((char*)&omega_param[i], sizeof(double));
    //   std::cout << omega_param[i] << std::endl;
    // }
    file.read (reinterpret_cast<char*>(&omega_param[0]), 3*sizeof(double));

    for (int i=0;i<3;++i){
      std::cout << omega_param[i] << std::endl;
    }
    
  }
  else{
    //Run name
    file.read(temp_char, string_length*sizeof(char));
    std::string temp_string=temp_char;
    temp_string.erase(remove_if(temp_string.begin(), temp_string.end(), isspace), temp_string.end()); //remove white space
    run_name=temp_string;

    std::cout << "fox " << run_name << std::endl;
  
    //various parameters
    file.read((char*)&nint_max, sizeof(int));
    file.read((char*)&toll, sizeof(double));
    file.read((char*)&xi_nint_max, sizeof(int));
    file.read((char*)&xi_toll, sizeof(double));
    file.read((char*)&dxi, sizeof(double));
  
    //flags
    file.read((char*)&flag_start, sizeof(int));

    std::cout << "bridget " << run_name << std::endl;
  
    //start file
    file.read(temp_char, string_length*sizeof(char));
    temp_string=temp_char;
    temp_string.erase(remove_if(temp_string.begin(), temp_string.end(), isspace), temp_string.end()); //remove white space
    start_file=temp_string;
  
    //other flags
    file.read((char*)&flag_Mconc, sizeof(int));
    file.read((char*)&flag_Lconc, sizeof(int));
    file.read((char*)&flag_iter_print, sizeof(int));

    std::cout << "fox " << flag_iter_print << std::endl;

    //rotational profile parameters
    omega_param.resize(3);
    file.read (reinterpret_cast<char*>(&omega_param[0]), 3*sizeof(double));
  }

  // //return;
  
}
