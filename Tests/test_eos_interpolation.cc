/*
Focused tests for EOS interpolation bounds and multiple branches.
*/

#include "../Source_code/header.h"

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

namespace {

int failure_count=0;

void check(bool condition, const std::string& message)
{
  if (!condition){
    std::cerr << "FAILED: " << message << std::endl;
    ++failure_count;
  }
}

template <typename Function>
std::string capture_stderr(Function function)
{
  std::ostringstream captured;
  std::streambuf* original=std::cerr.rdbuf(captured.rdbuf());
  try {
    function();
  }
  catch (...) {
    std::cerr.rdbuf(original);
    throw;
  }
  std::cerr.rdbuf(original);
  return captured.str();
}

template <typename Function>
std::string expect_bounds_error(Function function, const std::string& description)
{
  try {
    function();
  }
  catch (const EOS_bounds_error& error){
    return error.what();
  }
  catch (...){
    check(false,description+" raised the wrong exception type");
    return "";
  }

  check(false,description+" did not raise EOS_bounds_error");
  return "";
}

void test_out_of_range_request()
{
  EOS material;
  material.flag_EOS=0;
  material.EOS_type=0;
  material.std_fname="test-rho-p-profile";
  material.p={1.0,2.0,3.0};
  material.rho={10.0,20.0,30.0};

  std::vector<double> result;
  std::string quiet_warning=capture_stderr([&] {
    result=material.calc_var({0.5},{"p"},{"rho"},true,2);
  });
  check(result.size()==1&&std::fabs(result[0]-10.0)<1.0E-12,
	"an intermediate request below the grid did not clamp to the first minimum");
  check(quiet_warning.empty(),
	"an intermediate clamp was reported below the highest verbosity");

  std::string verbose_warning=capture_stderr([&] {
    result=material.calc_var({0.5},{"p"},{"rho"},true,3);
  });
  check(verbose_warning.find("Clamping to p=1")!=std::string::npos,
	"the highest verbosity did not report an intermediate clamp");

  std::string message=expect_bounds_error([&] {
    material.calc_var({0.5},{"p"},{"rho"},false,3);
  },"a final request outside the EOS grid");
  check(message.find("outside [1, 3]")!=std::string::npos,
	"the final out-of-range error did not include the EOS bounds");
}

void test_fixed_profile_multiple_branches()
{
  EOS material;
  material.flag_EOS=0;
  material.EOS_type=0;
  material.std_fname="test-fixed-profile";
  material.p={1.0,3.0,1.0};
  material.rho={10.0,30.0,50.0};

  std::string message=expect_bounds_error([&] {
    material.calc_var({2.0},{"p"},{"rho"},true,3);
  },"a multiple-branch fixed rho-p profile");
  check(message.find("has 2 matches")!=std::string::npos,
	"the fixed-profile error did not report every pressure branch");
}

void test_p_S_multiple_branches()
{
  EOS material;
  material.flag_EOS=2;
  material.std_fname="test-p-S-EOS";
  material.Ndata=3;
  material.Ndata2=2;
  material.rho={10.0,20.0,30.0};
  material.S={100.0,200.0};
  material.parrT={{1.0,3.0,1.0},{2.0,4.0,2.0}};

  std::vector<double> result;
  std::string quiet_warning=capture_stderr([&] {
    result=material.calc_var({2.0,100.0},{"p","S"},{"rho"},true,2);
  });
  check(result.size()==1&&std::fabs(result[0]-15.0)<1.0E-12,
	"an intermediate multiple match did not use the first branch in EOS order");
  check(quiet_warning.empty(),
	"an intermediate multiple match was reported below the highest verbosity");

  std::string verbose_warning=capture_stderr([&] {
    result=material.calc_var({2.0,100.0},{"p","S"},{"rho"},true,3);
  });
  check(verbose_warning.find("[0-1: 1 to 3]")!=std::string::npos&&
	verbose_warning.find("[1-2: 3 to 1]")!=std::string::npos,
	"the highest verbosity did not list all intermediate branches");
  check(verbose_warning.find("Using the first match")!=std::string::npos,
	"the highest verbosity did not explain the selected branch");

  std::string message=expect_bounds_error([&] {
    material.calc_var({2.0,100.0},{"p","S"},{"rho"},false,3);
  },"a final multiple-branch p-S request");
  check(message.find("has 2 matches")!=std::string::npos,
	"the final multiple-branch error did not report every branch");

  std::string clamp_warning=capture_stderr([&] {
    result=material.calc_var({0.5,100.0},{"p","S"},{"rho"},true,2);
  });
  check(result.size()==1&&std::fabs(result[0]-10.0)<1.0E-12,
	"an intermediate p-S request below the pressure grid did not clamp safely");
  check(clamp_warning.empty(),
	"an intermediate p-S clamp was reported below the highest verbosity");

  message=expect_bounds_error([&] {
    material.calc_var({0.5,100.0},{"p","S"},{"rho"},false,3);
  },"a final p-S request outside the pressure grid");
  check(message.find("outside [1, 3]")!=std::string::npos,
	"the final p-S error did not include the pressure bounds");
}

}

int main()
{
  test_out_of_range_request();
  test_fixed_profile_multiple_branches();
  test_p_S_multiple_branches();

  if (failure_count!=0){
    std::cerr << failure_count << " EOS interpolation test(s) failed" << std::endl;
    return 1;
  }

  std::cout << "All EOS interpolation tests passed" << std::endl;
  return 0;
}
