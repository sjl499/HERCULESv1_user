//SJL 11/15
/*
File containing various functions used in the HERCULES code
*/
#include <vector>
//include io
#include <iostream>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

//Added for compilation on oddysey
#include <cstdlib>

namespace {

//Function to calculate cumulative integrals in one direction
void integrate_cumulative_direction(
  const std::vector<double>& integrand, double h, int first, int step,
  std::vector<double>& cumulative)
{
  const int Ndata=static_cast<int>(integrand.size());

  //Set the output size and assign a zero integral at the starting point
  cumulative.assign(Ndata,0.0);
  if (Ndata<2){
    return;
  }

  //Convert an offset from the starting point into an integrand index
  const auto point=[first,step](int offset){
    return first+step*offset;
  };

  //Read an integrand value in the selected direction
  const auto value=[&integrand,&point](int offset){
    return integrand[point(offset)];
  };

  //Use the same low-order integration rules as integrate()
  cumulative[point(1)]=0.5*h*(value(0)+value(1));

  if (Ndata>=3){
    cumulative[point(2)]=h*(value(0)+4.0*value(1)+value(2))/3.0;
  }

  if (Ndata>=4){
    cumulative[point(3)]=h*(3.0*value(0)+9.0*value(1)+
                             9.0*value(2)+3.0*value(3))/8.0;
  }

  if (Ndata>=5){
    cumulative[point(4)]=h*(14.0*(value(0)+value(4))+
                             64.0*(value(1)+value(3))+
                             24.0*value(2))/45.0;
  }

  if (Ndata>=6){
    //Use the extended Simpson expression for the first applicable interval
    cumulative[point(5)]=h*((3.0/8.0)*(value(0)+value(5))+
                             (7.0/6.0)*(value(1)+value(4))+
                             (23.0/24.0)*(value(2)+value(3)));
  }

  //Advance the extended Simpson integral without resumming earlier points
  for (int offset=6; offset<Ndata; ++offset){
    cumulative[point(offset)]=cumulative[point(offset-1)]+h*(
      (3.0/8.0)*value(offset)+(19.0/24.0)*value(offset-1)-
      (5.0/24.0)*value(offset-2)+(1.0/24.0)*value(offset-3));
  }
}

}

////////////////////////////////////////////////
//Function to calculate the integral of a vector with evenly spaced points between two given points
double integrate(std::vector<double>& integrand, double h, int ind_start, int ind_end)
{
  double result;
  //test to see what order integration to use
  if (ind_end-ind_start>=5){
    //Using extended simpson's (eqn 4.1.14 in numerical methods)
    result=(3.0/8.0)*(integrand[ind_start]+integrand[ind_end]);
    result+=(7.0/6.0)*(integrand[ind_start+1]+integrand[ind_end-1]);
    result+=(23.0/24.0)*(integrand[ind_start+2]+integrand[ind_end-2]);
    for (int i=ind_start+3; i<ind_end-2; ++i){
      result+=integrand[i];
    }
  }
  else if (ind_end-ind_start==1){
result=0.5*(integrand[ind_start]+integrand[ind_end]);
}
  else if (ind_end==ind_start){
result=0.0;
  }
  else if(ind_end-ind_start==4)
    {
//Using Bode's rule (eqn 4.1.6 in numerical methods)
result=(14.0)*(integrand[ind_start]+integrand[ind_end]);
result+=(64.0)*(integrand[ind_start+1]+integrand[ind_end-1]);
result+=(24.0)*integrand[ind_start+2];
result=result/45.0;
}
  else if (ind_end-ind_start==3){
//Using simpson's 3/8th rule (eqn 4.1.5 in numerical methods)
result=(3.0)*(integrand[ind_start]+integrand[ind_end]);
result+=(9.0)*(integrand[ind_start+1]+integrand[ind_end-1]);
result=result/8.0;
}
  else if (ind_end-ind_start==2){
//Using simpson's rule (eqn 4.1.4 in numerical methods)
result=integrand[ind_start]+integrand[ind_end];
result+=(4.0)*integrand[ind_start+1];
result=result/3.0;
}
  else
    {
      // Print an error and exit
      std::cerr << "Error in integrate. Non integer ind difference" << std::endl;
      throw(2);
      std::exit(2);
}
return (result*h);
}

////////////////////////////////////////////////
//Function to calculate cumulative integrals from both grid endpoints
void integrate_cumulative(const std::vector<double>& integrand, double h,
                          std::vector<double>& integral_from_start,
                          std::vector<double>& integral_to_end)
{
  //An empty integrand has no cumulative-integral values
  if (integrand.empty()){
    integral_from_start.clear();
    integral_to_end.clear();
    return;
  }

  //Calculate the integral from the first grid point to every point
  integrate_cumulative_direction(
    integrand,h,0,1,integral_from_start);

  //Calculate the integral from every point to the final grid point
  integrate_cumulative_direction(
    integrand,h,static_cast<int>(integrand.size())-1,-1,
    integral_to_end);
}

////////////////////////////////////////////////
//Function to interpolate a cumulative integral between adjacent sample points
double interpolate_cumulative_integral(
  const std::vector<double>& cumulative,
  const std::vector<double>& integrand,
  const std::vector<double>& coordinate,
  int ind,
  double coordinate_value)
{
  if ((cumulative.size()!=integrand.size())||
      (cumulative.size()!=coordinate.size())||
      (cumulative.size()<2)){
    throw std::domain_error("Invalid cumulative-integral arrays");
  }
  if ((ind<0)||(ind>=static_cast<int>(coordinate.size()))){
    throw std::domain_error("Invalid cumulative-integral index");
  }

  //The final point has no following interpolation interval
  if (ind==static_cast<int>(coordinate.size())-1){
    return cumulative[ind];
  }

  double coordinate_step=coordinate[ind+1]-coordinate[ind];
  if ((!std::isfinite(coordinate_step))||(coordinate_step<=0.0)){
    throw std::domain_error("Invalid cumulative-integral interval");
  }
  if ((!std::isfinite(coordinate_value))||
      (!std::isfinite(cumulative[ind]))||
      (!std::isfinite(cumulative[ind+1]))||
      (!std::isfinite(integrand[ind]))||
      (!std::isfinite(integrand[ind+1]))){
    throw std::domain_error("Non-finite cumulative-integral value");
  }

  //Find the fractional position in the interpolation interval
  double fraction=(coordinate_value-coordinate[ind])/coordinate_step;
  double fraction_toll=16.0*std::numeric_limits<double>::epsilon();
  if ((fraction<-fraction_toll)||(fraction>1.0+fraction_toll)){
    throw std::domain_error("Cumulative-integral coordinate lies outside interval");
  }
  fraction=std::max(0.0,std::min(1.0,fraction));

  //Use cubic Hermite interpolation to match the integral and integrand at both ends
  double fraction2=fraction*fraction;
  double fraction3=fraction2*fraction;
  double h00=2.0*fraction3-3.0*fraction2+1.0;
  double h10=fraction3-2.0*fraction2+fraction;
  double h01=-2.0*fraction3+3.0*fraction2;
  double h11=fraction3-fraction2;

  return h00*cumulative[ind]+h10*coordinate_step*integrand[ind]+
    h01*cumulative[ind+1]+h11*coordinate_step*integrand[ind+1];
}

////////////////////////////////////////////////
//Function to linearly interpolate values from one coordinate grid to another
std::vector<double> interpolate_linear(
  const std::vector<double>& source_coordinate,
  const std::vector<double>& source_values,
  const std::vector<double>& target_coordinate)
{
  if ((source_coordinate.size()!=source_values.size())||
      (source_coordinate.size()<2)){
    throw std::domain_error("Invalid linear-interpolation source arrays");
  }

  //Check that the source coordinates and values are finite and ordered
  for (int ind=0; ind<static_cast<int>(source_coordinate.size()); ++ind){
    if ((!std::isfinite(source_coordinate[ind]))||
        (!std::isfinite(source_values[ind]))){
      throw std::domain_error("Non-finite linear-interpolation source value");
    }
    if ((ind>0)&&(source_coordinate[ind]<=source_coordinate[ind-1])){
      throw std::domain_error("Linear-interpolation coordinates are not ordered");
    }
  }

  std::vector<double> interpolated_values(target_coordinate.size());
  double coordinate_scale=std::max(
    1.0,std::max(std::abs(source_coordinate.front()),
                 std::abs(source_coordinate.back())));
  double coordinate_toll=16.0*std::numeric_limits<double>::epsilon()*
    coordinate_scale;
  int source_ind=0;

  //Walk through the ordered target grid and interpolate within each source interval
  for (int ind=0; ind<static_cast<int>(target_coordinate.size()); ++ind){
    if (!std::isfinite(target_coordinate[ind])){
      throw std::domain_error("Non-finite linear-interpolation target coordinate");
    }
    if ((ind>0)&&(target_coordinate[ind]<target_coordinate[ind-1])){
      throw std::domain_error("Linear-interpolation target coordinates are not ordered");
    }
    if ((target_coordinate[ind]<source_coordinate.front()-coordinate_toll)||
        (target_coordinate[ind]>source_coordinate.back()+coordinate_toll)){
      throw std::domain_error("Linear-interpolation target lies outside source range");
    }

    double coordinate_value=std::max(
      source_coordinate.front(),
      std::min(source_coordinate.back(),target_coordinate[ind]));
    while ((source_ind+1<static_cast<int>(source_coordinate.size())-1)&&
           (source_coordinate[source_ind+1]<coordinate_value)){
      ++source_ind;
    }

    double coordinate_step=source_coordinate[source_ind+1]-
      source_coordinate[source_ind];
    double fraction=(coordinate_value-source_coordinate[source_ind])/
      coordinate_step;
    interpolated_values[ind]=source_values[source_ind]+fraction*
      (source_values[source_ind+1]-source_values[source_ind]);
  }

  return interpolated_values;
}
