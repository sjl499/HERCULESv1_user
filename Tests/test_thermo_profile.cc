/*
Focused tests for M-S thermal-profile interpolation and validation.
*/

#include "../Source_code/header.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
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
std::string expect_runtime_error(Function function, const std::string& description)
{
  try {
    function();
  }
  catch (const std::runtime_error& error){
    return error.what();
  }
  catch (...){
    check(false,description+" raised the wrong exception type");
    return "";
  }

  check(false,description+" did not raise std::runtime_error");
  return "";
}

void test_interpolation()
{
  thermo_profile profile;
  profile.Npoints=3;
  profile.m={0.0,0.5,1.0};
  profile.S={100.0,200.0,300.0};

  check(std::fabs(profile.calc_S_flag1(0.25)-150.0)<1.0E-12,
	"M-S interpolation returned the wrong entropy");
  check(std::fabs(profile.calc_S_flag1(-0.1)-100.0)<1.0E-12,
	"M-S interpolation did not use the first endpoint below the profile");
  check(std::fabs(profile.calc_S_flag1(1.1)-300.0)<1.0E-12,
	"M-S interpolation did not use the last endpoint above the profile");
}

void test_empty_profile()
{
  thermo_profile profile;
  profile.flag_type=0;

  std::string message=expect_runtime_error([&] {
    profile.calc_S_flag1(0.5);
  },"an empty M-S profile");
  check(message.find("Npoints=0")!=std::string::npos,
	"the empty-profile error did not report the missing profile data");
}

void test_inconsistent_profile()
{
  thermo_profile profile;
  profile.Npoints=2;
  profile.m={0.0,1.0};
  profile.S={100.0};

  std::string message=expect_runtime_error([&] {
    profile.calc_S_flag1(0.5);
  },"an inconsistent M-S profile");
  check(message.find("m values=2, S values=1")!=std::string::npos,
	"the inconsistent-profile error did not report the array sizes");
}

}

int main()
{
  test_interpolation();
  test_empty_profile();
  test_inconsistent_profile();

  if (failure_count!=0){
    std::cerr << failure_count << " thermal-profile test(s) failed" << std::endl;
    return 1;
  }

  std::cout << "All thermal-profile tests passed" << std::endl;
  return 0;
}
