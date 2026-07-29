.. Calculation of N_i,j integrals in different circumstances




:math:`N_{i,j}(\xi,\mu_r)`
=========================================================================================================


.. _HUG-sec-Ni0:

:math:`N_{i,0}(\xi,\mu_r)`
------------------------------------------------------------------------------------------

We can recast Equation :eq:`HUG-eqn-Ni0`,

.. math::
   :label: temp435897dsfklj
	   
	   \begin{align}
	   N_{i,0}(\xi,\mu_r)  = {} & \left (  \frac{3}{2} \right ) \frac{ \int_{0}^{\mu_r} \left [ (\tilde{\xi_i}(\mu'))^2 - \xi^2 \right ] \mathrm{d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 \mathrm{d}\mu' } \,,
	   \end{align}

as

.. math::
   :label: tempwefjs358u
	   
	   \begin{align}
	   N_{i,0}(\xi,\mu_r)  = {} & \left (  \frac{3}{2} \right ) \frac{ \int_{0}^{\mu_r}  (\tilde{\xi_i}(\mu'))^2   \mathrm{d}\mu' - \xi^2 \mu_r }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 \mathrm{d}\mu' } \,.
	   \end{align}

The integral in the denominator is constant for a given structure and can be precomputed.
The integral in the numerator varies depending on :math:`\mu_r`, but HERCULES precomputes the integral evaluated using :math:`\mu_r=\mu_i` for each :math:`\mu_i` point on each surface. The value of the integrand is also precomputed at each :math:`\mu` point.
For clarity we write 

.. math::
   :label: temp3497uaskfj3
	   
	   \begin{align}
	   N_{i,0}(\xi,\mu_r)  = {} & \left (  \frac{3}{2} \right ) \frac{ \bar{N}_{i,0}(\mu_r)- \xi^2 \mu_r }{\bar{M}_i} \,,
	   \end{align}

where

.. math::
   :label: temp397548dsfu
	   
	   \begin{align}
	   \bar{N}_{i,0}(\mu_r)=\int_{0}^{\mu_r}  (\tilde{\xi_i}(\mu'))^2   \mathrm{d}\mu' 
	   \end{align}

is partially precomputed and

.. math::
   :label: temp3295847sdfka
	   
	   \begin{align}
	   \bar{M}_i=\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 \mathrm{d}\mu' \,.
	   \end{align}

:math:`\bar{M}_i` can be precomputed in full each time we update the structure. Note that

.. math::
   :label: temp359sjk1
	   
	   \begin{align}
	   M_i=\frac{4\pi \delta\rho_i a_i^3}{3} \bar{M}_i \,.
	   \end{align}

:math:`\bar{N}_{i,0}(\mu_r)` can be found from the precomputed values as

.. math::
   :label: temp193845kfsdj
	   
	   \begin{align}
	   \bar{N}_{i,0}(\mu_r)=\bar{N}_{i,0}(\mu_j)+\int_{\mu_j}^{\mu_r}  (\tilde{\xi_i}(\mu'))^2 \mathrm{d}\mu' \,,
	   \end{align}

where :math:`\mu_j` is the :math:`\mu` point below :math:`\mu_r`.
The precomputed cumulative values and integrands define both the value and the
first derivative of :math:`\bar{N}_{i,0}` at the ends of an interval. HERCULES
therefore evaluates the partial integral with a cubic-Hermite interpolation.
For :math:`h=\mu_{j+1}-\mu_j` and
:math:`t=(\mu_r-\mu_j)/h`,

.. math::
   :label: HUG-eqn-cumulative-hermite
      
	   \begin{align}
	   \bar{N}_{i,0}(\mu_r) = {} & h_{00}(t)\bar{N}_{i,0}(\mu_j)
	   +h_{10}(t)h f_j \\
	   & +h_{01}(t)\bar{N}_{i,0}(\mu_{j+1})
	   +h_{11}(t)h f_{j+1} \, ,
	   \end{align}

where :math:`f_j` and :math:`f_{j+1}` are the recorded integrand values and

.. math::

	 h_{00}=2t^3-3t^2+1, \qquad h_{10}=t^3-2t^2+t, \\
	 h_{01}=-2t^3+3t^2, \qquad h_{11}=t^3-t^2 \,.

This construction is exact at the sampled cumulative-integral values and
matches the sampled integrand at both interval ends. The same interpolation is
used for every :math:`\mu_r`-dependent :math:`\bar{N}` and :math:`\bar{K}`
integral. The shared implementation is
``interpolate_cumulative_integral`` in :file:`general_functions.cc`:

.. doxygenfunction:: interpolate_cumulative_integral(const std::vector<double>& cumulative, const std::vector<double>& integrand, const std::vector<double>& coordinate, int ind, double coordinate_value)

Note that the substitution :math:`\tilde{\xi_i}(\mu_r)=\xi_i`, where
:math:`\xi_i` is the point at which the function is being evaluated, is
allowed by definition at :math:`\mu_r`.



.. _HUG-sec-Ni2:

:math:`N_{i,2}(\xi,\mu_r)`
------------------------------------------------------------------------------------------

Similarly we can rewrite Equation :eq:`HUG-eqn-Ni2`,

.. math::
   :label: temp32589usdlkfj
	   
	   \begin{align}
	   N_{i,2}(\xi,\mu_r) =   {} &- \frac{ 3 \int_{0}^{\mu_r} \left [ \ln \left ( \tilde{\xi_i}(\mu') / \xi \right ) P_2(\mu') \right ] \mathrm{d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 \mathrm{d}\mu' } \,,
	   \end{align}

as

.. math::
   :label: temp3587sjkha
	   
	   \begin{align}
	   N_{i,2}(\xi,\mu_r) =   {} &-3 \frac{ \left [\bar{N}_{i,2}(\mu_r) -  \bar{P}_2 (\mu_r) \ln \xi  \right ]}{\bar{M}_i} \,,
	   \end{align}

where

.. math::
   :label: temp329587sjhfa
	   
	   \begin{align}
	   \bar{N}_{i,2}(\mu_r) = {} & \int_{0}^{\mu_r} P_2(\mu')  \ln  \tilde{\xi_i}(\mu')  \mathrm{d}\mu' \,, \\
	   \bar{P}_{2k}(\mu_r)= {} & \int_{0}^{\mu_r} P_{2k}(\mu')\mathrm{d}\mu' = \frac{P_{2k+1}(\mu_r) - P_{2k-1}(\mu_r)}{4k+1},\; \;\;\; k>0 \,,
	   \end{align}

and :math:`2k` is the spherical harmonic degree. We can pre-calculate partial integrals and the integrand for :math:`\bar{N}_{i,1}(\mu_r)` and calculate :math:`\bar{P}_{2k}(\mu_r)` on the fly as it is needed.

Note that :math:`\bar{P}_{2k}(1)=0` so

.. math::
   :label: temp354a97sf
	   
	   \begin{align}
	   N_{i,2}(\xi,1) =   {} &-3 \frac{ \bar{N}_{i,2}(1)  }{\bar{M}_i} \,.
	   \end{align}


.. _HUG-sec-Ni2k:

:math:`N_{i,2k}(\xi,\mu_r) \; \mathrm{for} \; k \ge 2`
------------------------------------------------------------------------------------------

We write Equation :eq:`HUG-eqn-Ni2k`,

.. math::
   :label: temp3958uslkjsf
	   
	   \begin{align}
	   N_{i,2k}(\xi,\mu_r) = -\left ( \frac{3}{2k-2} \right ) \frac{ \int_{0}^{\mu_r} \left [ \left ( \xi^{\, 2-2k} - (\tilde{\xi_i}(\mu'))^{\, 2-2k} \right ) P_{2k}(\mu') \right ] \mathrm{d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 \mathrm{d}\mu' }, \; \;\;\; k \ge 2 \,,
	   \end{align}

as

.. math::
   :label: temp23o48uaosf
	   
	   \begin{align}
	   N_{i,2k}(\xi,\mu_r) = -\left ( \frac{3}{2k-2} \right ) \frac{  \bar{P}_{2k}(\mu_r) \xi^{\, 2-2k}  - \bar{N}_{i,2k}(\mu_r)  }{\bar{M}_i }, \; \;\;\; k \ge 2 \,,
	   \end{align}

where

.. math::
   :label: temp32af872423
	   
	   \begin{align}
	   \bar{N}_{i,2k}(\mu_r) = {} & \int_{0}^{\mu_r} \left [ \left ( (\tilde{\xi_i}(\mu'))^{\, 2-2k} \right ) P_{2k}(\mu') \right ] \mathrm{d}\mu' , \; \;\;\; k \ge 2 \,.
	   \end{align}

:math:`\bar{N}_{i,2k}(\mu_r)` is precomputed.

Note that :math:`\bar{P}_{2k}(1)=0` so

.. math::
   :label: temp3549uqaf
	   
	   \begin{align}
	   N_{i,2k}(\xi,1) = \left ( \frac{3}{2k-2} \right ) \frac{  \bar{N}_{i,2k}(1)  }{\bar{M}_i }, \; \;\;\; k \ge 2 \,.
	   \end{align}

