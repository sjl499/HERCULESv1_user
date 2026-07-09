.. Details of the integration function

Adaptive integration routine
============================================================

The ``integrate`` function integrates evenly spaced sampled points. The routine is adapted to use the most accurate method available for the number of intervals from Bode's rule; Simpson's '3/8'ths rule; Simpson's rule; the trapezoidal rule; or the extended Simpson's rule :cite:`Ziegel2007`.

.. doxygenfunction:: integrate(std::vector<double>& integrand, double h, int ind_start, int ind_end)
   :project: hercules
