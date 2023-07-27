.. Theoretical background

   

Theoretical background
=========================================================================================================
   

The development of the theoretical basis for models such as HERCULES was largely done in preparation for the interpretation of results from the *Juno* mission. 
:cite:`Hubbard2012` developed a technique for calculating the potential due to a single, constant density, spheroid as an expansion in Legendre polynomials as an alternative to using a small parameter expansion.
Later, :cite:`Hubbard2013` built on this technique to describe the gravitational potential field from a series of nested concentric spheroids.
:cite:`Hubbard2013` also devised an iterative procedure to find the equilibrium shape and internal structure of a planet modeled as a series of uniform-density spheroids.
This concentric Maclaurin spheroid (CMS) model allowed for the calculation of the gravitational moments of a body to a high degree of precision, sufficient for interpreting the *Juno* mission data.

However, :cite:`Kong2013` demonstrated that the :cite:`Hubbard2012` model did not correctly calculate the potential for radii between the semi-major and semi-minor axis of an ellipsoid, and the series expansion used by :cite:`Hubbard2012` does not converge for planets with :math:`\ell>1`, where :math:`l` is defined by

.. math::
   :label: temp346s98f7
	   
   \ell^2 = \frac{a^2}{b^2} -1 \, ,

and :math:`a` and :math:`b` are the equatorial and polar radius respectively :cite:`Hubbard2014`. 
For Jupiter, the error in :cite:`Hubbard2012` is not significant as Jupiter is only moderately oblate :cite:`Hubbard2014`. But, for more rapidly rotating planets, the error in Hubbard's method is a significant issue.

We have used the work of :cite:`Kong2013` to develop a concentric spheroid model for planets that is stable for high rotation rates.
In this section we outline the theoretical framework for our new model.
We begin by considering the potential due to a single constant density spheroid.
Depending on the radius of the point at which the potential is being calculated relative to the equatorial radius, :math:`a`, and the polar radius, :math:`b`, there are a number of different regimes for calculating the potential and we describe each in turn. 
We then use our results for a single spheroid to produce a concentric layered planet model that converges for rapidly rotating planets.

We refer to each of the constant-density bodies that make up the planetary structure as spheroids, but the constituent bodies can be of a variety of shapes as long as the radius of the surface of the body monotonically increases from the pole to the equator.
It would be possible to generalize the solution to bodies with arbitrary shapes, but more regimes for calculating the potential due to a single, constant-density body would need to be included.

.. note::
   The notation used for the concentric spheroid models of planets in the literature is quite confused, with both :cite:`Hubbard2012, Hubbard2013` and :cite:`Kong2013` using different notation. 
   Here we attempt to use the notation from both groups when relevant and logical but have used our own notation when we feel there is a need for greater clarity.
   In some cases, we use slightly different definitions of some parameters for consistency.
   We have noted any differences in notation in the relevant sections and a table of relevant variables is given in Table~\ref{HUG:tab:var_theory}.






.. _SecTheory:

.. toctree::
   :maxdepth: 2
   :caption: Theoretical background
	     
   potential_single
   GCM_model

	 
