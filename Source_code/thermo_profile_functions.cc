//SJL: 9/22 
/*
Function for the thermo_profile in HERCULES
 */

#include "header.h"

////////////////////////////////////////////////////
//Function to calculate the S at a given mass fraction of the material
double thermo_profile::calc_S_flag1(double mi)
{
  double Si;
  std::vector<double>::iterator pos;
  int ind;

  // std::cout << m.size() << std::endl;
  // for (int i=0; i<m.size(); i++){
  //   std::cout << i << "\t" <<  m[i] << "\t" << S[i] << std::endl;
  // }

  pos=std::lower_bound (m.begin(), m.end(), mi);
  ind=std::distance(m.begin(), pos);
  //std::cout << ind  << "\t" <<S[ind-1] << "\t" <<mi  << "\t" << m[ind-1]  << "\t" << m[ind] << "\t" << (S[ind])  << std::endl;

  Si=S[ind-1]+(mi-m[ind-1])*(S[ind]-S[ind-1])/(m[ind] - m[ind-1]);

  return Si;


}
