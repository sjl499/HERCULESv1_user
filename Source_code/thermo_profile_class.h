//SJL: 9/22
/*
  Class structure that holds information about the thermo profiles in 
 */

#ifndef THERMO_PROFILE_H
#define THERMO_PROFILE_H

class thermo_profile
{
 public:
  //Type of profile
  int flag_type=0;

  //Number of data points
  int Npoints=0;

  //File name
  std::string file_name;

  //arrays
  std::vector<double> m, S, rho, GPE, U, KE, Etot;

  //functions
  void write_binary(std::ofstream& file, int flag_file_format);
  void read_binary(std::ifstream& file, int flag_file_format);

  //void write_ascii(std::string file);
  void read_ascii();

  double calc_S_flag1(double m);

  //thermo_profile();
  //~thermo_profile();
  

};


#endif
