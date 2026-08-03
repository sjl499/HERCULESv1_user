//SJL: 11/15
/**
 * \file general_functions.h
 * \brief General functions used in HERCULES.
 */

#ifndef GENFUNC_H
#define GENFUNC_H

#include <vector>

/**
 * \brief Function to integrate a vector sampled at evenly spaced points.
 *
 * \param integrand Vector of sampled integrand values.
 * \param h Spacing between adjacent sample points.
 * \param ind_start Index of the first point to include in the integral.
 * \param ind_end Index of the last point to include in the integral.
 * \return Integral between ``ind_start`` and ``ind_end``.
 *
 * \rst
 * The integration rule is chosen from the number of intervals:
 *
 * 0: return 0.
 *
 * 1: trapezoidal rule.
 *
 * 2: Simpson's rule.
 *
 * 3: Simpson's 3/8 rule.
 *
 * 4: Bode's rule.
 *
 * 5 or more: extended Simpson's rule.
 *
 * The indices are inclusive and must lie within ``integrand`` with
 * ``ind_end >= ind_start``.
 * \endrst
 */
double integrate(std::vector<double>& integrand, double h, int ind_start, int ind_end);

/**
 * \brief Calculate cumulative integrals from both ends of an evenly spaced grid.
 *
 * \param integrand Vector of sampled integrand values.
 * \param h Spacing between adjacent sample points.
 * \param integral_from_start Integral from the first point to each point.
 * \param integral_to_end Integral from each point to the final point.
 *
 * \rst
 * The integration rules match :cpp:func:`integrate`. Calculating both
 * directions allows callers to retain the established total-minus-reverse
 * construction near the first endpoint without repeating the integrations
 * for every grid point.
 * \endrst
 */
void integrate_cumulative(const std::vector<double>& integrand, double h,
                          std::vector<double>& integral_from_start,
                          std::vector<double>& integral_to_end);

/**
 * \brief Interpolate a cumulative integral and its sampled derivative.
 *
 * \param cumulative Cumulative-integral values at the coordinate points.
 * \param integrand Values of the derivative of ``cumulative`` at those points.
 * \param coordinate Coordinate points associated with the sampled values.
 * \param ind Index of the lower endpoint of the interpolation interval.
 * \param coordinate_value Coordinate at which to evaluate the interpolation.
 * \return Cubic-Hermite interpolation of the cumulative integral.
 *
 * \rst
 * The interpolation is exact at each sampled cumulative value and matches the
 * sampled integrand at both ends of an interval. This keeps partial integrals
 * continuous when an interpolation request crosses from one coordinate cell to
 * the next.
 * \endrst
 */
double interpolate_cumulative_integral(
  const std::vector<double>& cumulative,
  const std::vector<double>& integrand,
  const std::vector<double>& coordinate,
  int ind,
  double coordinate_value);

/**
 * \brief Linearly interpolate sampled values onto a new coordinate grid.
 *
 * \param source_coordinate Strictly increasing coordinates of the source data.
 * \param source_values Values sampled at ``source_coordinate``.
 * \param target_coordinate Ordered coordinates where interpolated values are required.
 * \return Values interpolated onto ``target_coordinate``.
 *
 * \throws std::domain_error If an array is invalid, a coordinate is non-finite,
 * or a target point lies outside the source-coordinate range.
 */
std::vector<double> interpolate_linear(
  const std::vector<double>& source_coordinate,
  const std::vector<double>& source_values,
  const std::vector<double>& target_coordinate);



#endif
