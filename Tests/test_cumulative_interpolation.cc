// Unit tests for cumulative-integral interpolation.
#include "../Source_code/header.h"

#include <cmath>
#include <iostream>

namespace {

bool close(double actual, double expected)
{
  return std::abs(actual-expected)<=1.0E-13;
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

  if (!passed){
    return 1;
  }

  std::cout << "All cumulative interpolation tests passed" << std::endl;
  return 0;
}
