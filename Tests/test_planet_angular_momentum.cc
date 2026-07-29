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

  // The trial radius, rather than the stored shape coordinate, must set Q.
  p.Plegendre={{1.0},{0.25}};
  p.layers[0].a=10.0;
  p.layers[0].xi={0.2};
  const double Q_at_4=p.calc_Q(4.0,0,0);
  const double Q_at_8=p.calc_Q(8.0,0,0);
  const double expected_Q_at_4=36.0;

  if (std::abs(Q_at_4-expected_Q_at_4)>1e-12 ||
      std::abs(Q_at_8-4.0*Q_at_4)>1e-12){
    std::cerr << "Rotational potential did not scale with the trial radius"
	      << std::endl;
    return 1;
  }

  std::cout << "Angular-momentum and rotational-potential tests passed" << std::endl;
  return 0;
}
