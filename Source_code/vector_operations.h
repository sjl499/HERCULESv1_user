//SJL 10/15
/**
 * \file vector_operations.h
 * \brief Namespace for custom vector operations.
 */


#ifndef VECNAMESPACES_H
#define VECNAMESPACES_H

/**
 * \brief Namespace for operations on vectors of doubles.
 *
 * \rst
 * The ``VecDoub`` namespace contains helper functions that apply common
 * arithmetic operations to ``std::vector<double>`` objects. The element-wise
 * functions assume that the input vectors have compatible lengths; no size
 * checking is performed inside these routines.
 * \endrst
 */
namespace VecDoub{
  
  /**
   * \brief Function to multiply two vectors element by element.
   *
   * \param v1 First input vector.
   * \param v2 Second input vector.
   * \return Vector with entries ``v1[i] * v2[i]``.
   */
  std::vector<double> VecMultiply(std::vector<double>& v1, std::vector<double>& v2);
  /**
   * \brief Function to divide two vectors element by element.
   *
   * \param v1 Numerator vector.
   * \param v2 Denominator vector.
   * \return Vector with entries ``v1[i] / v2[i]``.
   */
  std::vector<double> VecDivide(std::vector<double>& v1, std::vector<double>& v2);
  /**
   * \brief Function to multiply a scalar and a vector.
   *
   * \param c1 Scalar multiplier.
   * \param v1 Input vector.
   * \return Vector with entries ``c1 * v1[i]``.
   */
  std::vector<double> ScalMultiply(double c1, std::vector<double>& v1);
  /**
   * \brief Function to apply the exponential function to a vector.
   *
   * \param v1 Input vector.
   * \return Vector with entries ``exp(v1[i])``.
   */
  std::vector<double> VecExp(std::vector<double>& v1);
  /**
   * \brief Function to sum the entries in a vector.
   *
   * \param v1 Input vector.
   * \return Sum of all entries in ``v1``.
   */
  double VecSum(std::vector<double>& v1);
  /**
   * \brief Function to raise each entry in a vector to a power.
   *
   * \param v1 Input vector.
   * \param c1 Exponent.
   * \return Vector with entries ``v1[i]^c1``.
   */
  std::vector<double> VecPow(std::vector<double>& v1, double c1);
  /**
   * \brief Function to add two vectors element by element.
   *
   * \param v1 First input vector.
   * \param v2 Second input vector.
   * \return Vector with entries ``v1[i] + v2[i]``.
   */
  std::vector<double> VecAdd(std::vector<double>& v1, std::vector<double>& v2);
  /**
   * \brief Function to subtract the second vector from the first.
   *
   * \param v1 Vector to subtract from.
   * \param v2 Vector to subtract.
   * \return Vector with entries ``v1[i] - v2[i]``.
   */
  std::vector<double> VecSubtract(std::vector<double>& v1, std::vector<double>& v2);
  /**
   * \brief Function to raise a scalar base to vector-valued powers.
   *
   * \param c1 Scalar base.
   * \param v1 Input vector of exponents.
   * \return Vector with entries ``c1^v1[i]``.
   */
  std::vector<double> VecExponent(double c1, std::vector<double>& v1);
  /**
   * \brief Function to add a scalar to a vector.
   *
   * \param c1 Scalar addend.
   * \param v1 Input vector.
   * \return Vector with entries ``v1[i] + c1``.
   */
  std::vector<double> ScalAdd(double c1, std::vector<double>& v1);

  /**
   * \brief Function to calculate the gradient of one vector with respect to another.
   *
   * \param y Values whose gradient is calculated.
   * \param x Coordinate values for ``y``.
   * \return Second-order finite-difference estimate of ``dy/dx`` at each point.
   *
   * \rst
   * The routine allows uneven spacing in ``x``. The first and last entries use
   * one-sided differences; the interior entries use centered differences.
   * \endrst
   */
  std::vector<double> VecGrad2(std::vector<double>& y, std::vector<double>& x);

  /**
   * \brief Function to transpose a 2D vector.
   *
   * \tparam T Entry type stored in the 2D vector.
   * \param M Input matrix represented as a vector of row vectors.
   * \return Transposed matrix, with entries ``answer[j][i] = M[i][j]``.
   *
   * \rst
   * The input matrix is expected to be non-empty and rectangular.
   * \endrst
   */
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
