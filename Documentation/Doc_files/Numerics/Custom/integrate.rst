.. Details of the integration function

Adaptive integration routine
============================================================


.. cpp:function:: double integrate(std::vector<double>& integrand, double h, int ind_start, int ind_end)

   Function that integrates a function from evenly spaced sampled points. The routine is adapted to use the most accurate method available for the number of points from: Bode's rule; Simpson's '3/8'ths rule; Simpson's rule; or the extended Simpson's rule :cite:`Ziegel2007`. 
   
.. cpp:function:: double test (double h, int ind_start, int ind_end)
