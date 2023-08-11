.. Radial angular momentum distribution


.. _HUG-sec-AMout:

Radial angular momentum distribution
=========================================================================================================


Similar to ``planet.calc_Mout``, ``planet.calc_Lout`` calculates the AM outside a given cylindrical radius.
The AM of the material between the spheroids :math:`i` and :math:`i+1` outside of a given cylindrical radius is

.. math::
   :label: temp359jaf9
      
	   \begin{align}
	   \begin{aligned}
	   L_{r_{eq}>R}^i = 4 \pi \int_0^{\mu_c} \int_{\max{\left \{ \tilde{r}_{i+1},\frac{R}{\sin\theta'}\right\}}}^{\tilde{r}_i} \rho_i \omega_i \left ( r' \right )^2 \left ( r' \sin \theta' \right )^2 \mathrm{d}r' \mathrm{d}\mu' \,,
	   \end{aligned}
	   \end{align}

where :math:`\mu_c` is the critical :math:`\mu` at which surface :math:`i` has a cylindrical radius of :math:`R`.
:math:`\omega_i` and :math:`\rho_i` are the angular velocity and 'real' density of layer :math:`i`.
We can integrate with respect to :math:`r` to give

.. math::
   :label: HUG-eqn-Lout
      
	   \begin{align}
	   \begin{aligned}
	   L_{r_{eq}>R}^i = \frac{4 \pi}{5} \rho_i \omega_i \int_0^{\mu_c} \left [ 1-\mu'^2 \right ] \left [ \left(\tilde{r}_i\right)^5 - \left(\max{\left \{ \tilde{r}_{i+1},\frac{R}{\sqrt{1-\mu'^2}}\right\}} \right )^5 \right ] \mathrm{d}\mu' \,.
	   \end{aligned}
	   \end{align}

Neither of the terms in this equation is pre-calculated and have to be calculated on each function call. 
As this is an analytical tool, this does not affect code performance.
In the limit of true spheroids, Equation :eq:`HUG-eqn-Lout` reduces to

.. math::
   :label: temp34958uaosilk
      
	   \begin{align}
	   \begin{aligned}
	   L_{r_{eq}>R}^i =  \frac{4 \pi}{5} \rho_i \omega_i  {} & \left \{ a_i^5 \left [ \sqrt{1-\left (\frac{R}{a_i}\right )^2} - \frac{1}{3} \left ( 1-\left (\frac{R}{a_i}\right )^2 \right )^{\frac{3}{2}} \right ] \right . \\
	   & \left . \;\; - a_i^5 \left [ \sqrt{1-\left (\frac{R}{a_{i+1}}\right )^2} - \frac{1}{3} \left ( 1-\left (\frac{R}{a_{i+1}}\right )^2 \right )^{\frac{3}{2}} \right ] \right . \\
	   & \left . \; \;- R^4 \left [ a_i \sqrt{1-\left (\frac{R}{a_{i}}\right )^2} - a_{i+1} \sqrt{1-\left (\frac{R}{a_{i+1}}\right )^2} \right ] \right \} \,.
	   \end{aligned}
	   \end{align}


To calculate the total AM outside a given cylindrical radius, we sum over all the spheroids that extend beyond that radius and

.. math::
   :label: temp3958yusfklafg
      
	   \begin{align}
	   \begin{aligned}
	   L_{r_{eq}>R} = \sum_{i}^{a_i>R} L_{r_{eq}>R}^i \,.
	   \end{aligned}
	   \end{align}


The function ``planet.calc_Lout`` applies the above equations and calculates the AM outside of the equatorial radii of each spheroid.
The value for each spheroid is stored as part of the ``planet`` class.
