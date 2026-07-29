.. Overview of different pre-computed integrals


.. _HUG-sec-precalc:

Integrated quantities
=========================================================================================================

During the iterative process in HERCULES the potential must be calculated a large number of times. 
In the formulation of :cite:t:`Hubbard2013`, the :math:`J_i` can be computed using Gaussian quadrature at the start of each iteration, and are the only parameters required to calculate the potential at any point in the structure.
However, in our more general formulation, there are integrals whose limits depend on :math:`\mu_r`, which is dependent on the point for which the potential is being calculated.
It is not possible to precompute these integrals in full before each iteration, making calculation of the equilibrium structure more numerically expensive.
To minimize the computational intensity, HERCULES precomputes the integrals with an upper limit corresponding to each :math:`\mu` point. The integrands at each :math:`\mu` point are also recorded. A cubic-Hermite interpolation, constrained by the cumulative-integral values and their integrands at both ends of the enclosing interval, is used to find the value of a full integral for a given :math:`\mu_r` point when required. The partial integrals and integrands are recalculated at specific points between iterations.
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
   
