// Unit tests for cumulative-integral interpolation.
#include "../Source_code/header.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace {

bool close(double actual, double expected)
{
  return std::abs(actual-expected)<=1.0E-13;
}

bool close_cumulative(double actual, double expected)
{
  const double scale=std::max(std::abs(actual),std::abs(expected));
  return std::abs(actual-expected)<=1.0E-12*(1.0+scale);
}

bool check_value(double coordinate_value, double expected)
{
  std::vector<double> coordinate={0.0,0.5,1.0};
  std::vector<double> cumulative={0.0,0.125,1.0};
  std::vector<double> integrand={0.0,0.75,3.0};
  int ind=(coordinate_value<0.5) ? 0 : 1;
  double value=interpolate_cumulative_integral(
    cumulative,integrand,coordinate,ind,coordinate_value);

  if (!close(value,expected)){
    std::cerr << "Interpolation at " << coordinate_value << " was " << value
	      << ", expected " << expected << std::endl;
    return false;
  }
  return true;
}

bool check_cumulative_integrals(int Ndata)
{
  std::vector<double> integrand(Ndata,0.0);
  const double h=(Ndata>1) ? 1.0/(Ndata-1) : 1.0;
  for (int i=0; i<Ndata; ++i){
    const double coordinate=i*h;
    integrand[i]=std::sin(2.4*coordinate)+std::exp(0.3*coordinate)+
      0.2*coordinate*coordinate;
  }

  std::vector<double> from_start, to_end;
  integrate_cumulative(integrand,h,from_start,to_end);
  if ((static_cast<int>(from_start.size())!=Ndata)||
      (static_cast<int>(to_end.size())!=Ndata)){
    std::cerr << "Cumulative-integral size mismatch for " << Ndata
              << " points" << std::endl;
    return false;
  }

  const int ind_mid=Ndata/2;
  const double total=integrate(integrand,h,0,Ndata-1);
  for (int i=0; i<Ndata; ++i){
    const double expected_from_start=integrate(integrand,h,0,i);
    const double expected_to_end=integrate(integrand,h,i,Ndata-1);
    if ((!close_cumulative(from_start[i],expected_from_start))||
        (!close_cumulative(to_end[i],expected_to_end))){
      std::cerr << "Cumulative integral differs from direct integration for "
                << Ndata << " points at index " << i << std::endl;
      return false;
    }

    //Reproduce the established lower/upper-half cumulative construction
    const double expected_selected=(i==0) ? 0.0 :
      ((i<ind_mid) ? total-expected_to_end : expected_from_start);
    const double actual_selected=(i==0) ? from_start[0] :
      ((i<ind_mid) ? from_start[Ndata-1]-to_end[i] : from_start[i]);
    if (!close_cumulative(actual_selected,expected_selected)){
      std::cerr << "Selected cumulative integral differs for " << Ndata
                << " points at index " << i << std::endl;
      return false;
    }
  }

  return true;
}

}

int main()
{
  bool passed=true;

  // The Hermite data represent the cumulative integral coordinate^3 exactly.
  passed=check_value(0.0,0.0)&&passed;
  passed=check_value(0.25,0.015625)&&passed;
  passed=check_value(0.5,0.125)&&passed;
  passed=check_value(0.75,0.421875)&&passed;
  passed=check_value(1.0,1.0)&&passed;

  std::vector<double> coordinate={0.0,0.5,1.0};
  std::vector<double> cumulative={0.0,0.125,1.0};
  std::vector<double> integrand={0.0,0.75,3.0};
  double from_left=interpolate_cumulative_integral(
    cumulative,integrand,coordinate,0,0.5);
  double from_right=interpolate_cumulative_integral(
    cumulative,integrand,coordinate,1,0.5);
  if (!close(from_left,from_right)){
    std::cerr << "Interpolation is discontinuous at a sampled coordinate"
	      << std::endl;
    passed=false;
  }

  //Compare cumulative integrations with direct integrations on varied grids
  const std::vector<int> cumulative_sizes={1,2,3,4,5,6,7,13,567,1000};
  for (int Ndata:cumulative_sizes){
    passed=check_cumulative_integrals(Ndata)&&passed;
  }

  if (!passed){
    return 1;
  }

  std::cout << "All cumulative-integral tests passed" << std::endl;
  return 0;
}
