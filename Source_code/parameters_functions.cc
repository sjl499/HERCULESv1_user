//SJL: 11/15
/*
Functions for the class structure for the parameters for the HERCULES code
*/

#include "header.h"

///////////////////////////////////////////////////////////////
//Function to write parameters to binary
void parameters::write_binary(std::ofstream& file, int flag_file_format)
{
  //Set standard string length in characters
  int string_length=200;
  int var_string_length;
  char temp_char[string_length];

  if (flag_file_format==1){
    file.write ((char*)&flag_version, sizeof(int));
    file.write ((char*)&flag_subversion, sizeof(int));
    file.write ((char*)&flag_input_version, sizeof(int));

    var_string_length=sizeof(input_file);
    file.write ((char*)&var_string_length, sizeof(int)); //print the size of the string first for readin
    file.write ((char*)&input_file, sizeof(input_file));

    file.write ((char*)&flag_verbosity, sizeof(int));
    var_string_length=sizeof(run_name_base);
    file.write ((char*)&var_string_length, sizeof(int));
    file.write ((char*)&run_name_base, var_string_length);
    file.write ((char*)&flag_naming, sizeof(int));

    var_string_length=sizeof(run_name);
    file.write ((char*)&var_string_length, sizeof(int));
    file.write ((char*)&run_name, var_string_length);

    file.write ((char*)&flag_output_format, sizeof(int));

    var_string_length=sizeof(output_dir);
    file.write ((char*)&var_string_length, sizeof(int));
    file.write ((char*)&output_dir, var_string_length);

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
    var_string_length=sizeof(start_file);
    file.write ((char*)&var_string_length, sizeof(int));
    file.write ((char*)&start_file, var_string_length);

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
  int var_string_length;
  char temp_char[string_length+1];
  temp_char[string_length]=0; //this stops the string from reading beyond char

  
  if (flag_file_format==1){
    file.read ((char*)&flag_version, sizeof(int));
    file.read ((char*)&flag_subversion, sizeof(int));
    file.read ((char*)&flag_input_version, sizeof(int));

    file.read ((char*)&var_string_length, sizeof(int));
    file.read ((char*)&input_file, var_string_length);

    file.read ((char*)&flag_verbosity, sizeof(int));
    file.read ((char*)&var_string_length, sizeof(int));
    file.read ((char*)&run_name_base, var_string_length);
    file.read ((char*)&flag_naming, sizeof(int));

    file.read ((char*)&var_string_length, sizeof(int));
    file.read ((char*)&run_name, var_string_length);

    file.read ((char*)&flag_output_format, sizeof(int));

    file.read ((char*)&var_string_length, sizeof(int));
    file.read ((char*)&output_dir, var_string_length);
    
    //various parameters
    file.read((char*)&nint_max, sizeof(int));
    file.read((char*)&toll, sizeof(double));
    file.read((char*)&xi_nint_max, sizeof(int));
    file.read((char*)&xi_toll, sizeof(double));
    file.read((char*)&dxi, sizeof(double));
  
    //flags
    file.read((char*)&flag_start, sizeof(int));
    file.read((char*)&flag_format_start_file, sizeof (int));
  
    //start file
    file.read((char*)&var_string_length, sizeof(int));
    file.read((char*)&start_file, var_string_length);
  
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
    file.read (reinterpret_cast<char*>(&omega_param[0]), 3*sizeof(double));
  }
  else{
    //Run name
    file.read(temp_char, string_length*sizeof(char));
    std::string temp_string=temp_char;
    temp_string.erase(remove_if(temp_string.begin(), temp_string.end(), isspace), temp_string.end()); //remove white space
    run_name=temp_string;
  
    //various parameters
    file.read((char*)&nint_max, sizeof(int));
    file.read((char*)&toll, sizeof(double));
    file.read((char*)&xi_nint_max, sizeof(int));
    file.read((char*)&xi_toll, sizeof(double));
    file.read((char*)&dxi, sizeof(double));
  
    //flags
    file.read((char*)&flag_start, sizeof(int));
  
    //start file
    file.read(temp_char, string_length*sizeof(char));
    temp_string=temp_char;
    temp_string.erase(remove_if(temp_string.begin(), temp_string.end(), isspace), temp_string.end()); //remove white space
    start_file=temp_string;
  
    //other flags
    file.read((char*)&flag_Mconc, sizeof(int));
    file.read((char*)&flag_Lconc, sizeof(int));
    file.read((char*)&flag_iter_print, sizeof(int));

    //rotational profile parameters
    omega_param.resize(3);
    file.read (reinterpret_cast<char*>(&omega_param[0]), 3*sizeof(double));
  }
  
}
