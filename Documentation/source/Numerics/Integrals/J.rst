.. Calculation of graviational moments (J_i,j) in different circumstances
   
.. _HUG-sec-Js:

Gravitational moments, :math:`J_{i,j}`
=========================================================================================================

In HERCULES, the :math:`J_{i,2k}` are defined for each spheroid to calculate the potential.
This definition of :math:`J_{i,2k}` is not the same as that typically used, e.g., in :cite:t:`Hubbard2013`. 
The two are straightforwardly related by a scaling factor

.. math::
   :label: temp3498skfj
      
	   \begin{align}
	   \begin{aligned}
	   J_{i,2k}^H  = \frac{M_i}{M} \left ( \frac{a_i}{a_0} \right )^{2k} J_{i,2k} \,,
	   \end{aligned}
	   \end{align}

where :math:`J_{i,2k}^H` is the definition used by Hubbard.

In order to calculate the true gravitational moment we take the definition

.. math::
   :label: tempsdvxcui348y
      
	   \begin{align}
	   \begin{aligned}
	   J_{n}  = -\frac{1}{M a_0^{n}} \int_{\mathcal{V}} \rho(\vec{r}) r^n P_n(\mu) \mathrm{d}V' \,.
	   \end{aligned}
	   \end{align}

Using the symmetry properties of the planet this reduces to

.. math::
   :label: temp1o38uqoq
      
	   \begin{align}
	   \begin{aligned}
	   J_{n}  = -\frac{1}{M a_0^{n}} 4 \pi  \sum_{i=0}^{N-1} \int_0^1 \int_0^{\tilde{r}_i} \delta \rho_i P_n(\mu') (r')^{n+2}  \mathrm{d}r' \mathrm{d}\mu' \,.
	   \end{aligned}
	   \end{align}

Integrating in :math:`r` 

.. math::
   :label: temp342587sfa
      
	   \begin{align}
	   \begin{aligned}
	   J_{n}  = -\frac{1}{M a_0^{n}} \frac{4 \pi}{n+3}  \sum_{i=0}^{N-1} \int_0^1 \delta \rho_i P_n(\mu') (\tilde{r})^{n+3}  \mathrm{d}\mu' \,.
	   \end{aligned}
	   \end{align}

Rearranging

.. math::
   :label: temp327as9fankx0
      
	   \begin{align}
	   \begin{aligned}
	   J_{n}  = \sum_{i=0}^{N-1} \frac{4 \pi}{3} \delta \rho_i \frac{\bar{M}_i}{M}  \frac{1}{a_0^n}  \frac{-3}{n+3} \frac{\int_0^1 P_n(\mu') (\tilde{\xi})^{n+3}  a_i^{n+3} \mathrm{d}\mu'} {\int_0^1 (\tilde{\xi})^{3}  \mathrm{d}\mu'} \,.
	   \end{aligned}
	   \end{align}

We can then substitute in the expression from Equation :eq:`HUG-eqn-Ji2k` to give

.. math::
   :label: temp398781dlkfs
      
	   \begin{align}
	   \begin{aligned}
	   J_{n}  = \sum_{i=0}^{N-1} \frac{4 \pi}{3} \delta \rho_i \frac{\bar{M}_i}{M}  \frac{a_i^{n+3}}{a_0^n} J_{i,n} \,,
	   \end{aligned}
	   \end{align}

which simplifies to

.. math::
   :label: tempafaw90udgj
      
	   \begin{align}
	   \begin{aligned}
	   J_{n}  = \sum_{i=0}^{N-1} \frac{M_i}{M} \left ( \frac{a_i}{a_0} \right )^{n} J_{i,n} \,.
	   \end{aligned}
	   \end{align}

This gives the whole planet's gravitational moment.

