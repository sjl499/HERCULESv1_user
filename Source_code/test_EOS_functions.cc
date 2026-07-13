//SJL: 8/22
// Code to test adaptions to EOS function for HERCULES
#include "header.h"

/**
 * \brief Test executable for EOS table reading and variable interpolation.
 *
 * \return Exit status.
 *
 * The routine reads example GADGET, SESAME, and Stewart et al. (2008) EOS
 * tables, calls EOS::calc_var for several input/output variable combinations,
 * and prints the requested thermodynamic quantities.
 */
int main()
{

  std::clock_t start;
  start = std::clock();

  //initialise main variables
  EOS HEOS, GEOS, SEOS, SS08EOS;
  std::string GEOS_fname="NEW-GADGET-STD-NOTENSION.TXT";
  std::string GEOS_ext_fname="NEW-GADGET-EXT-NOTENSION.TXT";
  std::string SESAME_EOS_fname="NEW-SESAME-STD.TXT";
  std::string SESAME_ext_EOS_fname="NEW-SESAME-EXT.TXT";
  std::string SS08_EOS_fname="h2o_table_v8.3bNT.txt";

  
  std::vector<double> var=std::vector<double>(2);
  std::vector<double> output=std::vector<double>(2);
  std::vector<std::string> var_in=std::vector<std::string>(2);
  std::vector<std::string> var_out=std::vector<std::string>(2);

  var[0]=5.06E3;
  var[1]=4.12E3;
  var_in[0]="S";
  var_in[1]="rho";
  var_out[0]="T";
  var_out[1]="p";

  GEOS.flag_EOS=2;
  GEOS.read_EOSfile(GEOS_fname, GEOS_ext_fname);

  output=GEOS.calc_var(var, var_in, var_out);

  std::cout << var_in[0] << " " << var_in[1] << "\t" << var_out[0] << " " << var_out[1]
	    << "\t" << var[0] << " " << var[1] <<"\t" << output[0] << " " << output[1] << std::endl;

  SS08EOS.flag_EOS=3;
  SS08EOS.read_EOSfile(SS08_EOS_fname, "");

  var[0]=output[0];
  var[1]=var[1];
  var_in[0]="T";
  var_in[1]="rho";
  var_out[0]="S";
  var_out[1]="p";


  SEOS.flag_EOS=1;
  SEOS.read_EOSfile(SESAME_EOS_fname, SESAME_ext_EOS_fname);

  output=SEOS.calc_var(var, var_in, var_out);

  std::cout << var_in[0] << " " << var_in[1] << "\t" << var_out[0] << " " << var_out[1]
	    << "\t" << var[0] << " " << var[1] <<"\t" << output[0] << " " << output[1] << std::endl;


  var[0]=output[0];
  var[1]=output[1];
  var_in[0]="S";
  var_in[1]="p";
  var_out[0]="T";
  var_out[1]="rho";

  output=GEOS.calc_var(var, var_in, var_out);

  std::cout << var_in[0] << " " << var_in[1] << "\t" << var_out[0] << " " << var_out[1]
	    << "\t" << var[0] << " " << var[1] <<"\t" << output[0] << " " << output[1] << std::endl;

  var[0]=output[1];
  //var[1]=var[1];
  var_in[0]="rho";
  var_in[1]="p";
  var_out[0]="T";
  var_out[1]="S";

  output=GEOS.calc_var(var, var_in, var_out);

  std::cout << var_in[0] << " " << var_in[1] << "\t" << var_out[0] << " " << var_out[1]
	    << "\t" << var[0] << " " << var[1] <<"\t" << output[0] << " " << output[1] << std::endl;
  
  

  std::cout<< "Back to main" << std::endl;

  std::cout << "run time (s) " << (std::clock() - start) / (double)(CLOCKS_PER_SEC)  << std::endl; 



  return 0;
}
