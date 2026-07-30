// Unit tests for linear interpolation onto a new coordinate grid.
#include "../Source_code/header.h"

#include <cmath>
#include <iostream>

namespace {

bool close(double actual, double expected)
{
  return std::abs(actual-expected)<=1.0E-13;
}

bool test_resampling()
{
  std::vector<double> source_coordinate={0.0,0.2,0.7,1.0};
  std::vector<double> source_values={3.0,3.4,4.4,5.0};
  std::vector<double> target_coordinate={0.0,0.1,0.4,0.7,0.85,1.0};
  std::vector<double> expected_values={3.0,3.2,3.8,4.4,4.7,5.0};
  std::vector<double> interpolated_values=interpolate_linear(
    source_coordinate,source_values,target_coordinate);

  if (interpolated_values.size()!=expected_values.size()){
    std::cerr << "Incorrect number of interpolated values" << std::endl;
    return false;
  }
  for (int ind=0; ind<static_cast<int>(expected_values.size()); ++ind){
    if (!close(interpolated_values[ind],expected_values[ind])){
      std::cerr << "Interpolation at index " << ind << " was "
		<< interpolated_values[ind] << ", expected "
		<< expected_values[ind] << std::endl;
      return false;
    }
  }
  return true;
}

bool test_out_of_range_rejected()
{
  std::vector<double> source_coordinate={0.0,0.5,1.0};
  std::vector<double> source_values={0.0,0.5,1.0};
  std::vector<double> target_coordinate={0.0,1.01};
  try {
    interpolate_linear(source_coordinate,source_values,target_coordinate);
  }
  catch (const std::domain_error&){
    return true;
  }
  std::cerr << "Out-of-range interpolation was not rejected" << std::endl;
  return false;
}

}

int main()
{
  bool passed=true;
  passed=test_resampling()&&passed;
  passed=test_out_of_range_rejected()&&passed;

  if (!passed){
    return 1;
  }

  std::cout << "All linear interpolation tests passed" << std::endl;
  return 0;
}
