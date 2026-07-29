.. Desription of shape iteration

.. _HUG-sec-shape:

Iteration to find the shape
=========================================================================================================



The shape iteration takes each :math:`\mu_j` point on a surface in turn and, using a Newton-Raphson method, solves :eq:`HUG-eqn-all_start` to find the location of the equipotential surface corresponding to the potential at the surface of that spheroid at the equator.
This routine is in the function ``iterate``.
The equation this routine is solving is :eq:`HUG-eqn-all_start` for a specific :math:`\mu_j`:

.. math::
   :label: tempr587sfdl93
	   
	   \begin{align}
	   X(\tilde{r}_i(\mu_j), \mu_j)= \Phi(\tilde{r}_i(\mu_j), \mu_j) + Q(\tilde{r}_i(\mu_j), \mu_j)-\Phi(a_i,0) - Q(a_i,0) = 0 \, .
	   \end{align}

The current surface of spheroid :math:`i` is used as an initial guess to the position of the equipotential surface, i.e., :math:`\xi_i^0=\tilde{\xi}_i(\mu_j)`.
The gradient of :math:`X` is calculated numerically using a second-order finite-difference approximation with user-defined step :math:`\delta\xi`. Away from the physical boundaries, HERCULES uses the centred approximation

.. math::
   :label: eqn-shape-gradient-centred

	   \begin{align}
	   \frac{\mathrm{d}X}{\mathrm{d}\xi} \approx \frac{X(\xi_i+\delta\xi,\mu_j)-X(\xi_i-\delta\xi,\mu_j)}{2\delta\xi} \, .
	   \end{align}

Near :math:`\xi=0` and :math:`\xi=1`, it uses the corresponding second-order forward and backward approximations, respectively, so that all potential evaluations remain within the physical range :math:`0\leq\xi\leq1`. If ``dxi`` is too large for any three-point stencil, a bounded first-order one-sided estimate is used. If even that cannot be formed, the shape iteration fails with a descriptive error.
The approximation to the equipotential surface is then updated using the Newton-Raphson formula

.. math::
   :label: temp3sodg71
	   
	   \begin{align}
	   \xi_i^{n+1}=\xi_i^n-\frac{X(\xi_i^n, \mu_j)}{\mathrm{d}X/\mathrm{d}\xi} \, .
	   \end{align}

The Newton-Raphson method is repeated, with new determinations of :math:`X`, until the scaled equipotential residual is less than a value :math:`\chi_{\rm toll}^{X}`.
The iteration continues until

.. math::
   :label: eqn-shape-conv
	   
	   \begin{align}
	   \left | \frac{X(\xi_i^n,\mu_j)}{\max\left(\left|U_i\right|,1\ \mathrm{m^2\ s^{-2}}\right)} \right | < \chi_{\rm toll}^{X} \,,
	   \end{align}

where :math:`n` indicates the current iteration, :math:`U_i` is the equipotential value of spheroid :math:`i`, and :math:`\chi_{\rm toll}^{X}` is given in the input file. The denominator is bounded below by :math:`1\ \mathrm{m^2\ s^{-2}}` to avoid division by zero for unusual trial structures.
The scaled update

.. math::

	   \left | \left ( \xi_i^{n} -\xi_i^{n-1} \right ) \left ( \frac{a_i}{a_0} \right ) \right |

is retained as a diagnostic for a stalled Newton iteration; it is not itself a success criterion.
Note that each loop has a maximum number of iterations (:math:`n_{\rm int}^{\xi}`) for the shape iteration.


.. note::
   While the equipotential surfaces are found, the structure used to calculate the gravitational and rotational potential is not changed. 


The parameters that control the shape iteration

``Iteration:xi_nint_max``
   Maximum number of iterations used in determining the radius of each shape point.


``Iteration:xi_toll``
   Float. Scaled update tolerance used to identify a stalled Newton iteration. It is also the default for ``Iteration:xi_residual_toll`` when that input is omitted.


``Iteration:xi_residual_toll``
   Float. Scaled equipotential residual tolerance that must be reached to terminate the shape iteration (:math:`\chi_{\rm toll}^{X}`, Equation :eq:`eqn-shape-conv`). If omitted, ``Iteration:xi_toll`` is used.


``Iteration:dxi``
   The step used in the second-order finite-difference calculation of the potential gradient, :math:`\mathrm{d}U/\mathrm{d}\xi`, used in the Newton-Raphson method.
