.. Radial mass distribution


.. _HUG-sec-Mout:

Radial mass distribution
=========================================================================================================

There are two functions available that calculate the mass distribution within the body. First, ``planet.calc_Mint_material`` calculates the mass of the relevant material outside each layer, :math:`M_{\rm int}^j_i`. For example, the outermost layer of a given material will have a :math:`M_{\rm int}^j_i` of 0, and the value increases for each spheroid inwards until the surface of the next material is encountered. This routine is used in some routines for controlling the thermodynamic profile in a structure.

The function ``planet.calc_Mout`` calculates the mass outside a given cylindrical radius. The mass outside a given cylindrical radius, :math:`R`, for a single constant-density spheroid can be calculated by the integral

.. math::
   :label: temp3498yasoid
      
	   \begin{align}
	   \begin{aligned}
	   M_{r_{eq}>R}^i = 4 \pi \int_0^{\mu_c} \int_{\frac{R}{\sin\theta'}}^{\tilde{r}_i} \delta \rho_i \left ( r' \right )^2 \mathrm{d}r' \mathrm{d}\mu' \,,
	   \end{aligned}
	   \end{align}

where :math:`\mu_c` is the critical :math:`\mu` at which the surface has a cylindrical radius of :math:`R`.
We can integrate with respect to :math:`r` to give

.. math::
   :label: tempsldkfq90jd
      
	   \begin{align}
	   \begin{aligned}
	   M_{r_{eq}>R}^i = \frac{4 \pi}{3} \delta \rho_i  \int_0^{\mu_c} \left [ \tilde{r}_i^3 - \left (\frac{R}{\sqrt{1-\mu'^2}} \right )^3 \right ] \mathrm{d}\mu' \,.
	   \end{aligned}
	   \end{align}

This satisfies the result for a sphere and holds in the limits that :math:`R \rightarrow 0` and :math:`R \rightarrow \tilde{r}(0)`.
For a sphere this result reduces to

.. math::
   :label: tempslkncb9834
      
	   \begin{align}
	   \begin{aligned}
	   M_{r_{eq}>R}^i = \frac{4 \pi}{3} \delta \rho_i  \left ( a^2 - R^2 \right )^{\frac{3}{2}} \,,
	   \end{aligned}
	   \end{align}

where :math:`a` is the radius of the sphere.
For ease of calculation in the code, we complete the integral in the second term and write the expression as

.. math::
   :label: temp3458udjnfal
      
	   \begin{align}
	   \begin{aligned}
	   M_{r_{eq}>R}^i = \frac{4 \pi}{3} \delta \rho_i  \left [ a_i^3 \bar{K}_{i,0}(\mu_c)- \frac{R^3 \mu_c}{\sqrt{1-\mu_c^2}} \right ] \,.
	   \end{aligned}
	   \end{align}

Both of the terms are either able to be precomputed or their integrands can be precomputed as above.

In order to calculate the total mass outside a given radius, we must sum over all the spheroids

.. math::
   :label: temp398sjknf
      
	   \begin{align}
	   \begin{aligned}
	   M_{r_{eq}>R} = \sum_{i}^{a_i>R} M_{r_{eq}>R}^i \,.
	   \end{aligned}
	   \end{align}

The surface density can then be found directly from these calculations.

The function ``planet.calc_Mout`` applies the above equations and calculates the mass outside of the equatorial radii of each spheroid.
The value for each spheroid is stored as part of the ``planet`` class.

