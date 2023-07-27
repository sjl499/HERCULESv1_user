..  General concentic maclauren spheroid model
   

General concentric spheroid model
=========================================================================================================
   
.. _HUG-fig-concentric_model:
.. figure:: ../Figures/HERCULES_schematic4.png
   :align: left
	    
   \- Schematic of how an axisymmetric planetary structure is modeled in the HERCULES code. A body is described as a superposition of a number of constant-density spheroids of density :math:`\delta\rho_{\rm i}` (shown in gray). The superposition of the spheroids gives a body with increasing density with depth. The volumes between successive spheroids are called layers. Each layer has a constant density, :math:`\rho_{\rm i}`, given by the sum of the densities of all the spheroids larger than the spheroid that defines the inner edge of the layer. Each layer belongs to a material layer which determines the relationship between pressure and total density in that layer by use of the material's equation of state. Two material layers are shown separately in blues and oranges. 


Now that we have expressions for the potential due to a single spheroid, we can now build on on the work of :cite:t:`Hubbard2013` and develop a general model for a planet based on concentric Maclaurin spheroids.
After :cite:t:`Hubbard2013` we consider modeling a planet as a number of uniform density layers made up of an array of :math:`N_{\rm lay}` nested spheroids (:numref:`HUG-fig-concentric_model`).
The largest spheroid is numbered 0 and labels increase inwards. Layers are defined as the volume between two consecutive spheroids and are numbered by the spheroid that marks their outer surface.
The 'real' densities of the layers, :math:`\rho_i`, are given by the sum of the densities of each of the individual spheroids covering that layer. 
The density of each individual spheroid is therefore given by :math:`\delta \rho_i = \rho_i - \rho_{i-1}` for :math:`i>0` and :math:`\delta \rho_0 = \rho_0`.
Conversely

.. math::
   :label: HUG-eqn-rho_sum
	   
   \begin{align}
   \rho_k=\sum_{i\leq k} \delta\rho_i \, .
   \end{align}

The gravitational potential at any point is given by summing the gravitational potentials from each of the spheroids, accounting for fact that they are in different regimes:

.. math::
   :label: tempd3riu
	   
   \begin{align}
   \Phi (r, \mu) = \sum_{i=0}^{i_{I}} \Phi^{I}_i (r, \mu) + \sum_{i=i_{I}+1}^{i_{IV}-1} \Phi^{II}_i (r, \mu) +  \sum_{i=i_{IV}^{N_{\rm lay}-1}} \Phi^{IV}_i (r, \mu) \, ,
   \end{align}

where :math:`i_{I}` is the lowermost spheroid for which :math:`r < b_i`, :math:`i_{IV}` is the uppermost spheroid for which :math:`r > a_i` and :math:`N_{\rm lay}` is the total number of spheroids.
Note that as regime II and III have the same expression for potential, we have combined both into regime II here. 

To calculate the equilibrium structure we solve for the position of the surfaces of the constant density spheroids, assuming they are equipotential surfaces. 
The radius of a point on the surface of the :math:`i^{\mathrm{th}}` spheroid, :math:`\tilde{r}_i(\mu)`, is then given by equating the potential at a point on the surface with the potential of that surface at the equator

.. math::
   :label: tempdkfhsflkds34

   \begin{align}
   U (\tilde{r}_i(\mu), \mu) -U(a_i,0) = 0 \, ,
   \end{align}

where :math:`U=\Phi+Q` is the total potential. The centrifugal potential, :math:`Q`, for a corotating body is given by

.. math::
   :label: tempdfkhs334

   \begin{align}
   \begin{aligned}
   Q (r,\mu) =\frac{1}{3} r^2 \omega_{\rm rot}^2 \left [ 1 - P_2(\mu) \right ] \,,
   \end{aligned}
   \end{align}

where :math:`\omega_{\rm rot}` is the corotating angular velocity. The total potential :math:`U` is given by summing the gravitational and centrifugal potentials i.e.,  :math:`U=\Phi+Q`.

Combining our previous results, the equation that must be solved iteratively to find :math:`\tilde{r}_j (\mu)` is therefore

.. math::
   :label: HUG-eqn-all_start
	   
	   \begin{align}
	   \begin{aligned}
	   \Phi(\tilde{r}_j(\mu), \mu) + Q(\tilde{r}_j(\mu), \mu)-\Phi(a_j,0) - Q(a_j,0) = 0 \,,
	   \end{aligned}
	   \end{align}

with

.. math::
   :label: temp3r98dfjh
	   
	   \begin{align}
	   & \begin{aligned}
	   \Phi (r, \mu) & = \sum_{i=0}^{i_{I}} \Phi^{I}_i (r, \mu) + \sum_{i=i_{I}+1}^{i_{IV}-1} \Phi^{II}_i (r, \mu) +  \sum_{i=i_{IV}}^{N_{\rm lay}-1} \Phi^{IV}_i (r, \mu) \,,
	   \end{aligned}
	   \end{align}

.. math::
   :label: temp3r98dfjh1
   
   \begin{align}
   \begin{aligned}
   \Phi_i^I(r,\mu){}  =&  \frac{4\pi}{3} \delta\rho_i G r^2 \\
   & + \frac{G M_i}{r} \left [ \left ( \frac{r}{a_i} \right ) N_{i,0}(\xi_i, 1) \right . \left . - \sum_{k=1}^{\infty}  \left ( \frac{r}{a_i} \right )^{2k+1} N_{i,2k}(\xi_i,1) P_{2k}(\mu) \right ] \,,
   \end{aligned}
   \end{align}

.. math::
   :label: temp3r98dfjh2
   
   \begin{align}
   \begin{aligned}
   \Phi^{II}_i(r,\mu) = & \frac{G M_i}{r} \left \{ \left [ 1 - K_{i,0}(\xi_i, \mu_{r,i}) + \left ( \frac{r}{a_i} \right ) N_{i,0} (\xi_i, \mu_{r,i}) \right ] \right .\\
   & \left . - \sum_{k=1}^{\infty} \left [   \left (\frac{r}{a_i} \right )^{ \, 2 k + 1} N_{i,2k}(\xi_i, \mu_{r, i}) \right. \right. \left.  \left. + \left (\frac{a_i}{r} \right )^{2 k} (J_{i,2k}-K_{i,2k}(\xi_i, \mu_{r,i}) )\right ] P_{2k}(\mu) \right \} \,,
   \end{aligned}
   \end{align}

.. math::
   :label: temp3r98dfjh12
   
   \begin{align}
   & \begin{aligned}
   \Phi^{IV}_i(r,\mu) {} &= \frac{G M_i}{r} \left [ 1-\sum_{k=1}^{\infty} \left ( \frac{a_i}{r} \right )^{2k} J_{i,2k} P_{2k}(\mu) \right ] \,,
   \end{aligned}
   \end{align}

.. math::
   :label: temp3r98dfjh11
   
   \begin{align}
   & \begin{aligned}
   Q (r,\mu) =\frac{1}{3} r^2 \omega_{\rm rot}^2 \left [ 1 - P_2(\mu) \right ] \,,
   \end{aligned}
   \end{align}

.. math::
   :label: HUG:eqn:Ni0
   
   \begin{align}
   & \begin{aligned}
   N_{i,0}(\xi_i,\mu_r)  {} & = \left (  \frac{3}{2} \right ) \frac{ \int_{0}^{\mu_r} \left [ (\tilde{\xi_i}(\mu'))^2 - \xi_i^2 \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 {\rm d}\mu' } \,,
   \end{aligned}
   \end{align}

.. math::
   :label: HUG-eqn-Ni2
   
   \begin{align}
   & \begin{aligned}
   N_{i,2}(\xi_i,\mu_r) {} &= - \frac{ 3 \int_{0}^{\mu_r} \left [ \ln \left ( \tilde{\xi_i}(\mu') / \xi_i \right ) P_2(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 {\rm d}\mu' } \,,
   \end{aligned} \\[4ex]
   \end{align}

.. math::
   :label: HUG-eqn-Ni2k
   
   \begin{align}
   & \begin{aligned}
   N_{i,2k}(\xi_i,\mu_r) {} &=  -\left ( \frac{3}{2k-2} \right ) \frac{ \int_{0}^{\mu_r} \left [ \left ( \xi_i^{\, 2-2k} - (\tilde{\xi_i}(\mu'))^{\, 2-2k} \right ) P_{2k}(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 {\rm d}\mu' } \;\; \textrm{for} \; k \ge 2 \,,
   \end{aligned} \\[4ex]
   \end{align}

.. math::
   :label: HUG-eqn-Ki0
   
   \begin{align}
   & \begin{aligned}
   K_{i,0}(\xi_i,\mu_r)  {} &=  \frac{ \int_{0}^{\mu_r} \left [ (\tilde{\xi_i}(\mu'))^3 - \xi_i^3 \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 {\rm d}\mu' } \;\;,
   \end{aligned} 
   \end{align}

.. math::
   :label: HUG-eqn-Ki2k
   
   \begin{align}
   & \begin{aligned}
   K_{i,2k}(\xi_i,\mu_r) {} &=  - \left ( \frac{3}{2k+3} \right ) \frac{ \int_{0}^{\mu_r} \left [ \left ( (\tilde{\xi_i}(\mu'))^{\, 2k+3} - \xi_i^{\, 2k+3} \right ) P_{2k}(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 {\rm d}\mu' } \; \; \textrm{for} \; k \ge 1 \,,
   \end{aligned} 
   \end{align}

.. math::
   :label: HUG-eqn-Ji2k
   
   \begin{align}
   & \begin{aligned}
   J_{i,2k}  {} &=  - \left ( \frac{3}{2k+3} \right ) \frac{ \int_{0}^{1} \left [ (\tilde{\xi_i}(\mu'))^{\, 2k+3}  P_{2k}(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 {\rm d}\mu' } \,,
   \end{aligned}
   \end{align}

and

.. math::
   :label: HUG-eqn-Mi
   
	   \begin{align}
	   & \begin{aligned}
	   M_i {} &= \frac{4 \pi \delta \rho_i a_i^3}{3}  \int_{0}^{1} \left [ \tilde{\xi_i}(\mu') \right ]^3 {\rm d}\mu' \,.
	   \end{aligned}
	   \end{align}

A subscript :math:`i` indicates the quantity was calculated for the :math:`i^{\mathrm{th}}` spheroid. We define :math:`\xi_i=r/a_i`, unlike :cite:t:`Hubbard2013`, who normalizes all the :math:`\xi` to the equatorial radius of the outermost spheroid. :math:`\mu_{r,i}=\mu_{r,i}(r)` is different for each spheroid, :math:`i`, and each point :math:`r`.
Also note that the the :math:`J_{i,2k}` defined here for each spheroid are not the true gravitational moments as in :cite:t:`Hubbard2013`, but scaled versions of the moments.
For a discussion of this see Section~\ref{HUG:sec:Js}.
These changes have been made to allow the spheroids to remain independent of each other for ease of calculation.

The Equations :eq:`HUG-eqn-all_start`-:eq:`HUG-eqn-Mi` are much more complicated than in :cite:t:`Hubbard2013`, however they correctly account for all the different regimes for gravitational potential calculation and non-synchronous rotation. 
This allow HERCULES to calculate the structure of rapidly rotating and substantially more oblate structures.
