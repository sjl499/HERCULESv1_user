.. Desription of shape itteration

.. _HUG-sec-shape:

Iteration to find the shape
=========================================================================================================



The shape iteration takes each :math:`\mu_j` point on a surface in turn and, using a Newton-Raphson method, solves :eq:`HUG-eqn-all_start` to find the location of the equipotential surface corresponding to the potential at the surface of that spheroid at the equator.
This routine is in the function ``itterate``.
The equation this routine is solving is :eq:`HUG-eqn-all_start` for a specific :math:`\mu_j`:

.. math::
   :label: tempr587sfdl93
	   
	   \begin{align}
	   X(\tilde{r}_i(\mu_j), \mu_j)= \Phi(\tilde{r}_i(\mu_j), \mu_j) + Q(\tilde{r}_i(\mu_j), \mu_j)-\Phi(a_i,0) - Q(a_i,0) = 0 \, .
	   \end{align}

The current surface of spheroid :math:`i` is used as an initial guess to the position of the equipotential surface, i.e., :math:`\xi_i^0=\tilde{\xi}_i(\mu_j)`.
The value of the function :math:`X` is calculated at a point :math:`\xi_i` and a point :math:`\xi_i+\delta\xi`, to numerically determine the gradient of the function. :math:`\delta\xi` is defined by the user.
The approximation to the equipotential surface is then updated using the Newton-Raphson formula with a first order determination of the :math:`X` function gradient

.. math::
   :label: temp3sodg71
	   
	   \begin{align}
	   \xi_i^{n+1}=\xi_i^n-\frac{X(\xi_i^n, \mu_j) \delta\xi}{X(\xi_i^n+\delta\xi, \mu_j)-X(\xi_i^n, \mu_j)} \, .
	   \end{align}

The Newton-Raphson method is repeated, with new determinations of :math:`X`, until the fractional change in :math:`\xi`, scaled by the fractional equatorial radius of the given spheroid, is less than a value :math:`\chi_{\rm toll}^{\xi}`.
In other words the iteration continues until

.. math::
   :label: eqn-shape-conv
	   
	   \begin{align}
	   \left | \left ( \xi_i^{n} -\xi_i^{n-1} \right ) \left ( \frac{a_i}{a_0} \right ) \right | < \chi_{\rm toll}^{\xi} \,,
	   \end{align}

where :math:`n` indicates the current iteration and :math:`\chi_{\rm toll}^{\xi}` is given in the input file. Note that each loop has a maximum number of iterations (:math:`n_{\rm int}^{\xi}`) for the shape iteration.


.. note::
   While the equipotential surfaces are found, the structure used to calculate the gravitational and rotational potential is not changed. 


The parameters that control the shape itteration

``Iteration:xi_nint_max``
   Maximum number of itterations used in determining the radius of each shape point.


``Iteration:xi_toll``
   Float. Conergence tollerance that needs to be reached to terminate the shape itteration (:math:`\chi_{\rm toll}^{\xi}`, Equation :eq:`eqn-shape-conv`).


``Iteration:dxi``
   The step used to calculate the gradient of the potential, :math:`\mathrm{d}U/\mathrm{d}\xi`, used in the Newton-Raphson method.



