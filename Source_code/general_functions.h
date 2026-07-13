//SJL: 11/15
/**
 * \file general_functions.h
 * \brief General functions used in HERCULES.
 */

#ifndef GENFUNC_H
#define GENFUNC_H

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



#endif
