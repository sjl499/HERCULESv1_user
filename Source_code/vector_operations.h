//SJL 10/15
/*
Header to the namespace for vector operatiions
 */


#ifndef VECNAMESPACES_H
#define VECNAMESPACES_H

//namespace for operating on vectors of doubles
namespace VecDoub{
  
  //see vector_operators.cc for details of functions
  std::vector<double> VecMultiply(std::vector<double>& v1, std::vector<double>& v2);
  std::vector<double> VecDivide(std::vector<double>& v1, std::vector<double>& v2);
  std::vector<double> ScalMultiply(double c1, std::vector<double>& v1);
  std::vector<double> VecExp(std::vector<double>& v1);
  double VecSum(std::vector<double>& v1);
  std::vector<double> VecPow(std::vector<double>& v1, double c1);
  std::vector<double> VecAdd(std::vector<double>& v1, std::vector<double>& v2);
  std::vector<double> VecSubtract(std::vector<double>& v1, std::vector<double>& v2);
  std::vector<double> VecExponent(double c1, std::vector<double>& v1);
  std::vector<double> ScalAdd(double c1, std::vector<double>& v1);

  std::vector<double> VecGrad2(std::vector<double>& y, std::vector<double>& x);

  //Has to be defined here as it uses a template form
  template <typename T>
  std::vector<std::vector<T>> Mat2DRotate(std::vector<std::vector<T>>& M)
  {
    std::vector<std::vector<T>> answer;
    answer.resize(M[0].size(),std::vector<T>(M.size(),0.0));

    for (int i=0; i<M.size(); i++){
      for (int j=0; j<M[0].size(); j++){
	answer[j][i]=M[i][j];
      }
    }

    return answer;
  }

};

#endif
