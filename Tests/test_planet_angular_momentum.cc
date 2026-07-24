// Regression test for the angular momentum of a structure with a zero
// incremental-density spheroid.
#include "../Source_code/header.h"

#include <cmath>
#include <iostream>

int main()
{
  planet p;
  p.Nlayer=3;
  p.real_rho={1000.0, 1000.0, 5000.0};
  p.layers.resize(p.Nlayer);

  p.layers[0].rho=1000.0;
  p.layers[1].rho=0.0;
  p.layers[2].rho=4000.0;
  p.layers[0].I=8000.0;
  p.layers[1].I=0.0;
  p.layers[2].I=4000.0;
  p.layers[0].Ibar=8.0;
  p.layers[1].Ibar=4.0;
  p.layers[2].Ibar=1.0;
  p.layers[0].omega=3.0;
  p.layers[1].omega=3.0;
  p.layers[2].omega=3.0;

  p.calc_Ltot();

  const double expected_Ltot=36000.0;
  if ((!std::isfinite(p.Ltot))||(std::abs(p.Ltot-expected_Ltot)>1e-12)){
    std::cerr << "Angular momentum was " << p.Ltot << ", expected "
	      << expected_Ltot << std::endl;
    return 1;
  }

  std::cout << "Angular-momentum zero-density test passed" << std::endl;
  return 0;
}
