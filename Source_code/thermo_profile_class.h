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

  //File name
  std::string file_name;

  //arrays
  std::vector<double> m, S;

  //functions
  void write_binary(std::ofstream& file);
  void read_binary(std::ifstream& file);

  void write_ascii(std::ofstream& file);
  void read_ascii(std::ifstream& file);

  double calc_S_flag1(double m);
  

};


#endif
