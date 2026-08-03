.. Details of the integration function

Integration routines
============================================================

The ``integrate`` function integrates evenly spaced sampled points. The routine is adapted to use the most accurate method available for the number of intervals from Bode's rule; Simpson's '3/8'ths rule; Simpson's rule; the trapezoidal rule; or the extended Simpson's rule :cite:`Ziegel2007`.

For quantities required at every sampled point, ``integrate_cumulative`` returns cumulative integrals in both directions along the same grid. It applies the same low-order rules as ``integrate`` near the starting point in each direction, then advances the extended-Simpson result without re-summing earlier points. This reduces the calculation of a complete set of cumulative values from quadratic to linear in the number of :math:`\mu` points.

.. doxygenfunction:: integrate(std::vector<double>& integrand, double h, int ind_start, int ind_end)
   :project: hercules

.. doxygenfunction:: integrate_cumulative
   :project: hercules
