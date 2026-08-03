// Unit tests for the all-order Pbar Legendre recurrence.
#include "../Source_code/header.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace {

bool close(double actual, double expected)
{
  const double scale=std::max(std::abs(actual),std::abs(expected));
  return std::abs(actual-expected)<=1.0E-14*(1.0+scale);
}

bool check_pbars(int kmax, double mu_r)
{
  concentric_layer layer;
  layer.kmax=kmax;
  const std::vector<double> calculated=layer.calc_Pbars(mu_r);
  if (static_cast<int>(calculated.size())!=kmax+1){
    std::cerr << "Pbar sequence has an incorrect size for kmax=" << kmax
              << std::endl;
    return false;
  }

  for (int k=0; k<=kmax; ++k){
    const double expected=layer.calc_Pbar(k,mu_r);
    if (!close(calculated[k],expected)){
      std::cerr << "Pbar differs at k=" << k << ", kmax=" << kmax
                << ", mu=" << mu_r << ": " << calculated[k]
                << " instead of " << expected << std::endl;
      return false;
    }
  }

  return true;
}

bool test_pbar_sequences(int kmax)
{
  const std::vector<double> endpoint_values={
    0.0,std::nextafter(0.0,1.0),0.1,0.5,0.9,
    std::nextafter(1.0,0.0),1.0};
  for (double mu_r:endpoint_values){
    if (!check_pbars(kmax,mu_r)){
      return false;
    }
  }

  //Check a dense set of HERCULES-like mu values across the full interval
  for (int ind=0; ind<=10000; ++ind){
    const double mu_r=static_cast<double>(ind)/10000.0;
    if (!check_pbars(kmax,mu_r)){
      return false;
    }
  }

  return true;
}

}

int main()
{
  bool passed=true;
  const std::vector<int> kmax_values={0,1,12,50};
  for (int kmax:kmax_values){
    passed=test_pbar_sequences(kmax)&&passed;
  }

  if (!passed){
    return 1;
  }

  std::cout << "All Pbar recurrence tests passed" << std::endl;
  return 0;
}
