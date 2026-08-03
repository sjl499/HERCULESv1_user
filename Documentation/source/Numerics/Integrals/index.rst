.. Overview of different pre-computed integrals


.. _HUG-sec-precalc:

Integrated quantities
=========================================================================================================

During the iterative process in HERCULES the potential must be calculated a large number of times. 
In the formulation of :cite:t:`Hubbard2013`, the :math:`J_i` can be computed using Gaussian quadrature at the start of each iteration, and are the only parameters required to calculate the potential at any point in the structure.
However, in our more general formulation, there are integrals whose limits depend on :math:`\mu_r`, which is dependent on the point for which the potential is being calculated.
It is not possible to precompute these integrals in full before each iteration, making calculation of the equilibrium structure more numerically expensive.
To minimize the computational intensity, HERCULES precomputes the integrals with an upper limit corresponding to each :math:`\mu` point. The integrands at each :math:`\mu` point are also recorded. A cubic-Hermite interpolation, constrained by the cumulative-integral values and their integrands at both ends of the enclosing interval, is used to find the value of a full integral for a given :math:`\mu_r` point when required. The partial integrals and integrands are recalculated at specific points between iterations.

For the :math:`\bar{N}` and :math:`\bar{K}` arrays, HERCULES forms these partial integrals with one forward pass from :math:`\mu=0` and one reverse pass from :math:`\mu=1`. The lower half of each array is still constructed as the full integral minus the reverse partial integral, while the upper half uses the forward partial integral. This retains the established endpoint treatment while avoiding repeated integrations for every :math:`\mu` point. It does not precompute the full :math:`\mu_r`-dependent potential integrals; the cubic-Hermite interpolation remains unchanged.

The :math:`\bar{P}_k(\mu_r)` terms required by both integral families are generated in ascending harmonic order from the Legendre recurrence. This evaluates each Legendre order once for a given :math:`\mu_r`, rather than independently recalculating the lower orders for every :math:`k`.

Within the repeated harmonic sums, powers of the dimensionless radius are formed by successively multiplying by :math:`\xi^2` (or its reciprocal) rather than repeatedly evaluating a general power function. This is an implementation optimization only: it evaluates the same terms in the :math:`\bar{N}`, :math:`\bar{K}`, potential, and gravitational-moment expressions.

On each page below, we show how each of the Equations :eq:`HUG-eqn-Ni0`-:eq:`HUG-eqn-Mi` can be recast in terms of pre-computable integrals.
Note that the :math:`J_{i,2k}`, :math:`M_i` and some other integrals are fully pre-computable. 

.. Note::
   Our approach for dealing with precomputed partial integrals and integrands is given :ref:`here <HUG-sec-Ni0>`. Although we do not write it explicitly, the same approach is taken with all other :math:`\mu_r`-dependent precomputed integrals.


.. toctree::
   :maxdepth: 2
   :caption: Integrated quantities
	     
   N
   K
   J
   
