.. Calculation of K_i,j integrals in different circumstances
   

:math:`K_{i,j}`
=========================================================================================================
   

:math:`K_{i,0}(\xi,\mu_r)`
--------------------------------------------------------

Equation :eq:`HUG-eqn-Ki0`,

.. math::
   :label: temp4987wofj
	   
	   \begin{align}
	   K_{i,0}(\xi,\mu_r)  = {} &  \frac{ \int_{0}^{\mu_r} \left [ (\tilde{\xi_i}(\mu'))^3 - \xi^3 \right ] \mathrm{d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 \mathrm{d}\mu' } \,,
	   \end{align}
	   
can be rewritten

.. math::
   :label: temp3r8af81
	   
	   \begin{align}
	   K_{i,0}(\xi,\mu_r)  = {} &  \frac{ \bar{K}_{i,0}(\mu_r)- \xi^3 \mu_r}{\bar{M}_i } \,,
	   \end{align}
	   
where

.. math::
   :label: temp3259sfa
	   
	   \begin{align}
	   \bar{K}_{i,0}(\mu_r) = {} & \int_{0}^{\mu_r}  (\tilde{\xi_i}(\mu'))^3  \mathrm{d}\mu' \,.
	   \end{align}

:math:`\bar{K}_{i,0}(\mu_r)` is precomputed at each :math:`\mu` point. When
:math:`\mu_r` falls between precomputed points, HERCULES evaluates it with the
cubic-Hermite cumulative-integral interpolation described in
:ref:`HUG-sec-Ni0`. It uses the stored :math:`\bar{K}_{i,0}` values and the
corresponding integrand values as the endpoint derivatives.


:math:`K_{i,2k}(\xi,\mu_r) \; \mathrm{for} \;  k \ge 1`
----------------------------------------------------------------

Similarly Equation :eq:`HUG-eqn-Ki2k`

.. math::
   :label: temp3asf987124
      
	   \begin{align}
	   K_{i,2k}(\xi,\mu_r) =  {} & - \left ( \frac{3}{2k+3} \right ) \frac{ \int_{0}^{\mu_r} \left [ \left ( (\tilde{\xi_i}(\mu'))^{\, 2k+3} - \xi^{\, 2k+3} \right ) P_{2k}(\mu') \right ] \mathrm{d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 \mathrm{d}\mu' }, \; \;\;\; k \ge 1 \,,
	   \end{align}

is rewritten

.. math::
   :label: tempdawrih3248u
      
	   \begin{align}
	   K_{i,2k}(\xi,\mu_r) =  {} & - \left ( \frac{3}{2k+3} \right ) \frac{  \bar{K}_{i,2k}(\mu_r) - \bar{P}_{2k}(\mu_r) \xi^{\, 2k+3} }{\bar{M}_i }, \; \;\;\; k \ge 1 \,,
	   \end{align}

where

.. math::
   :label: tempsdf3148ysaofh
      
	   \begin{align}
	   \bar{K}_{i,2k}(\mu_r) = {} & \int_{0}^{\mu_r} \left [ (\tilde{\xi_i}(\mu'))^{\, 2k+3} P_{2k}(\mu') \right ] \mathrm{d}\mu' , \; \;\;\; k \ge 1 \,. 
	   \end{align}

:math:`\bar{K}_{i,2k}(\mu_r)` is precomputed. As for the zero-order term, the
same cubic-Hermite interpolation is used between adjacent precomputed points.

