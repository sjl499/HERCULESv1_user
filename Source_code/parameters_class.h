//SJL: 10/15
/*
Class structure for the parameters for the HERCULES code
*/

#ifndef PARAMETERS_H
#define PARAMETERS_H

class parameters
{
 public:
  //Version of HERCULES
  int flag_version=1;
  int flag_subversion=0;
  //Version of input file
  int flag_input_version=2;
  std::string input_file="HERCULES_input.yml";

  //How much runtime information to print out
  int flag_verbosity=0;
  
  //run name and run nameing flag for output file
  std::string run_name_base;
  int flag_naming=1;
  std::string run_name="";

  //format used for output
  int flag_output_format=1;
  std::vector<std::string> thermo_var_output;

  //Output directory
  std::string output_dir="Output/";
  
  //max itterations of whole model itteration
  int nint_max;
  //tollerance for whole model itteration
  double toll;

  //Max number of itterations for each xi point
  int xi_nint_max;
  //tollerance as to when to stop itteration for xi
  double xi_toll;
  //Initial stepsize for dQdxi
  double dxi;

  //flags for different parts of the code
  int flag_start, flag_format_start_file=1;
  std::string start_file;
  int flag_Mconc, flag_Lconc, flag_iter_print;

  // std::vector<int> flag_thermo_profile;
  // std::vector<std::string> thermo_profile_files;

  //Run mode flag (0: single planet; 1: Increasing AM, 2: Increasing mass)
  int flag_run_mode=0;
  int Ndiv_Xstep;
  double Xstep, Xfinal;
  int flag_array_toll=0; //whether to use a different tollerance for array before the step size is decreased
  double toll_array, xi_toll_array; //tollerance for array calculation before step size is decreased
  
  //Rotational profile properties
  std::vector<double> omega_param;

  //functions
  void write_binary(std::ofstream& file, int flag_file_format);
  void read_binary(std::ifstream& file, int flag_file_format);

  
  //parameters();
  //~parameters();

};


#endif
