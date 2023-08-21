//SJL: 10/15
//! HERCULES EOS/material class
/*!
Class structure for a EOS for the HERCULES code
*/

#ifndef EOS_H
#define EOS_H

class EOS
{
public:
  //Name of input file
  std::string std_fname; /*!< Name (and location) of EOS/material file. Used for most EOS. */
  std::string ext_fname; /*!< Name (and location) of secondary EOS/material file. Used for when additional EOS parameters are needed */

  //std::string EOS_file_header=""; //Records the header for the material file
 

  //type of EOS
  /*!< Flag as to which EOS option to use
    0: rho-p profile
    1: tabulated EOS SESAME rho-T
    2: tabulated EOS GADGET rho-S
    3: Tabulated EOS in the style of Senft & Stewart 2008 water table [SESAME with p, E, S and c as variables]) */
  int flag_EOS=0;
  int flag_ext=0; /*!< Flag as to whether an extended EOS is provided */
  /*!< for rho-p profile (flag_EOS=0): (0=standard linear, 1=standard log, 2=Hubbard) */
  int EOS_type=0;
  /*!< EOS options allow for log-log interpolations at low densities/pressuresm for some EOS options
    
    0: linear
    
    1: log-log */
  int flag_interp=0;
  /*!< Minimum density for use if flag_interp=0. */
  double rho_interp_min=3E3;

  //length of vectors for EOS data
  int Ndata; 	/*!< Number of EOS points in primary direction of EOS. */
  int Ndata2; /*!< If used in EOS, number of EOS points in secondary direction. */

  //Arrays for 1D parameters
  std::vector<double> p; /*!< Pressure for EOS points for 1D EOSs. 
			   Symbol in theory: :math:`p`             */
  std::vector<double> rho; /*!< Density for EOS points for 1D EOSs. 
			     Symbol in theory: :math:`\rho`        */
  std::vector<double> T; /*!< Temperature for EOS points for 1D EOSs.
			   Symbol in theory: :math:`T` $/rho$ */
  std::vector<double> S;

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
