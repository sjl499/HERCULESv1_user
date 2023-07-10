//SJL: 10/15
/*
Class structure for a planet for the HERCULES code
*/

#ifndef EOS_H
#define EOS_H

class EOS
{
public:
  //Name of input file
  std::string std_fname; //Used for most EOS
  std::string ext_fname; //Used for when additional EOS parameters are needed

  //std::string EOS_file_header=""; //Records the header for the material file
 

  //type of EOS
  // flag_EOS (0=rho-p profile; 1: tabulated EOS SESAME rho-T; 2: tabulated EOS GADGET rho-S, 3: Tabulated EOS in the style of Senft & Stewart 2008 water table [SESAME with p, E, S and c as variables])
  int flag_EOS=0, flag_ext=0;
  // for rho-p profile (flag_EOS=0): (0=standard linear, 1=standard log, 2=Hubbard)
  int EOS_type=0;
  // Some EOS options allow for log-log interpolations at low densities/pressures (0: linear, 1: log-log)
  int flag_interp=0;
  double rho_interp_min=3E3;

  //length of vectors for EOS data
  int Ndata, Ndata2;

  //Arrays for 1D parameters
  std::vector<double> p, rho, T, S;

  //Arrays for 2D parameters (and their transposes)
  std::vector< std::vector<double> > parr, rhoarr, Tarr, Sarr, Earr, carr, Farr, cvarr;
  std::vector< std::vector<int >> KPAflag_arr, MDQflag_arr;
  std::vector< std::vector<double> > parrT, rhoarrT, TarrT, SarrT, EarrT, carrT, FarrT, cvarrT;
  std::vector< std::vector<int >> KPAflag_arrT, MDQflag_arrT;


  //Functions
  void read_EOSfile(std::string std_file_name, std::string ext_file_name);

  void write_binary(std::ofstream& file, int flag_file_format);
  void read_binary(std::ifstream& file, int flag_file_format);

  std::vector<double> calc_var(std::vector<double> var, std::vector<std::string> var_in, std::vector<std::string> var_out);

  //EOS();
  //~EOS();
  
};

#endif
