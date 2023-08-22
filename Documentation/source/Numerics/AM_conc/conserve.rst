.. Option for changing rotation rate to set AM
   

Angular momentum conservation
=========================================================================================================
   
If ``Iteration:flag_Lconc`` is 1, the angular velocity of the body is updated on each itteration to conserve the angular momentum of the body as specified in ``Planet:Ltot`` in the input file.

.. Warning::
   Support for variable rotational profiles as implemenented in the original HERCULES depreciated after v1.1, as the implementation violated potential field theory. However, for completeness, the flawed implementation for variable rotation rates is given below. Future updates to HERCULES may include an updated, self-consistent version.

  
In potential theory, a conserved field is achieved only if the angular velocity is purely a function of distance from the rotation axis. In the current version of HERCULES, each layer has its own rotation rate. To have a conservative field each layer must have the same angular velocity. However, while iterating to find the equilibrium structure, the angular velocity of the body may exceed the angular velocity of a Keplerian orbit at the equator, i.e., the body may exceed the CoRoL. A super-Keplerian angular velocity leads to negative pressure gradients in the structure which breaks the requirement for a monotonically decreasing density with radius. It is hence helpful to allow the outer layers of the structure to be on sub-Keplerian orbits at intermediate iteration steps to allow the iteration to continue, as long as the final body is corotating. Otherwise, the structure of the final body is not accurately determined using a potential field method. 

The form of the profile used for this routine is that of a corotating planet and a sub-Keplerian outer region.
The angular velocity of each layer is prescribed as:

.. math::
   :label: temp349814f
	   
	   
	   \begin{align}
	   \begin{aligned}
	   \omega=\min(\omega_{\rm orb}, \omega_{\rm rot}) \,,
	   \end{aligned}
	   \end{align}
	   
where :math:`\omega_{\rm orb}:math:` is the angular velocity of a particle in pressure supported keplerian orbit and :math:`\omega_{\rm rot}` is the angular velocity of the corotating body. 
In theory, :math:`\omega_{\rm orb}` is given by balancing the centrifugal force with the pressure gradient and the gravitational potential gradient in the equatorial plane

.. math::
   :label: temp4985dskjf
	   
	   \begin{align}
	   \begin{aligned}
	   \mathrm{acceleration}=-\omega_{\rm orb}^2 r = -\frac{1}{\rho} \frac{\partial p}{\partial r} + \frac{\partial \Phi}{\partial r} \, .
	   \end{aligned}
	   \end{align}

Solving for :math:`\omega_{\rm orb}` gives

.. math::
   :label: temp34591u92ue
	   
	   \begin{align}
	   \begin{aligned}
	   \omega_{\rm orb} = \sqrt{\frac{1}{r} \left [ \frac{1}{\rho} \frac{\partial p}{\partial r} - \frac{\partial \Phi}{\partial r} \right ] } \,.
	   \end{aligned}
	   \end{align}

However, the expression above for :math:`\omega_{\rm orb}` is effectively the same expression we use to enforce hydrostatic equilibrium in the structure (Equation :eq:`HUG-eqn-press`). 
The structure that satisfies conservation of AM is non-unique and, for this routine, we impose the orbital angular velocity profile to fully constrain the problem.


We define the orbital velocity by forcing it to be a fraction of the keplerian velocity that varies with radius

.. math::
   :label: temp2398daaf
	   
	   \begin{align}
	   \begin{aligned}
	   \omega_{\rm orb}=f \omega_{\rm kep} = f \sqrt{\frac{1}{r} \left [  - \frac{\partial \Phi}{\partial r} \right ] } \,,
	   \end{aligned}
	   \end{align}

where

.. math::
   :label: temp23049sflka
	   
	   \begin{align}
	   \begin{aligned}
	   f = \Omega_1- \Omega_2 \left (1 - \frac{r_{eq}}{a_0} \right ) ^{\Omega_3} \,,
	   \end{aligned}
	   \end{align}

and :math:`r_{eq}` is the radius in the equatorial plane and :math:`\Omega_i` are user defined constants. 
Note that as :math:`r_{eq} \rightarrow a_0`, :math:`f\rightarrow \Omega_1` and as :math:`r_{eq} \rightarrow 0`, :math:`f\rightarrow \Omega_1- \Omega_2`.
To calculate the structure of a body that is corotating except when it exceeds the CoRoL, set :math:`\Omega_1=1` and :math:`\Omega_{2}=0`.
Having defined :math:`\omega_{\rm orb}`, the only free parameter we have now is :math:`\omega_{\rm rot}` which can be solved for by conserving AM.

To find :math:`\omega_{\rm rot}`, we conserve AM, but to do this we need to know the moments of inertia of each layer and hence each spheroid.
The moment of inertia about the :math:`z` axis of the :math:`i^{\rm th}` constant-density spheroid is defined as

.. math::
   :label: temp3248fsakna
	   
	   \begin{align}
	   \begin{aligned}
	   I_i=\int_{\mathcal{V}} \frac{2}{3} \delta \rho_i r^2 (1-P_2(\mu)) \mathrm{d}V' \,,
	   \end{aligned}
	   \end{align}

or alternatively

.. math::
   :label: temp195418usf
	   
	   \begin{align}
	   \begin{aligned}
	   I_i=\frac{4 \pi}{3} \delta \rho_i  \int_{-1}^{1} \int_0^{\tilde{r_i}(\mu')} (r')^4 (1-P_2(\mu')) \mathrm{d}r' \mathrm{d}\mu' \,.
	   \end{aligned}
	   \end{align}

We use the symmetry of the spheroids and integrate over :math:`r` to give

.. math::
   :label: temp25918uasfkj
	   
	   \begin{align}
	   \begin{aligned}
	   I_i=\frac{8 \pi}{15} \delta \rho_i  \int_{0}^{1}  (\tilde{r_i}(\mu'))^5 (1-P_2(\mu')) \mathrm{d}\mu' \,.
	   \end{aligned}
	   \end{align}

This is the expression for the moment of inertia for a given spheroid. 

Each layer in HERCULES has a constant angular velocity.
We need to know the moment of inertia for each layer between two spheroids to calculate the AM.
Consider the moment of inertia of the material in the :math:`i^{\rm th}` spheroid that lies between the surfaces of the smaller spheroids :math:`n` and :math:`j`.
In this case the moment of inertia of the material in layer :math:`i` that lies between spheroids :math:`n` and :math:`j` is

.. math::
   :label: temp23598usjf
	   
	   \begin{align}
	   \begin{aligned}
	   I_{n\rightarrow j, i}=\frac{4 \pi}{3} \delta \rho_i  \int_{-1}^{1} \int_{\tilde{r}_{j}(\mu')}^{\tilde{r}_n(\mu')} (r')^4 (1-P_2(\mu'))\mathrm{d}r' \mathrm{d}\mu'  \,.
	   \end{aligned}
	   \end{align}

We use the symmetry of the spheroids and integrate over :math:`r` to give

.. math::
   :label: temp312948afj
	   
	   \begin{align}
	   \begin{aligned}
	   I_{n\rightarrow j,i}=\frac{8 \pi}{15} \delta \rho_i  \int_{0}^{1}  \left [ (\tilde{r}_n(\mu'))^5 -\tilde{r}_j(\mu'))^5 \right ] (1-P_2(\mu')) \mathrm{d}\mu' \,.
	   \end{aligned}
	   \end{align}

This is simply

.. math::
   :label: temp35987dflkj
	   
	   \begin{align}
	   \begin{aligned}
	   I_{n\rightarrow j,i}=\frac{\delta\rho_i}{\delta\rho_n} I_n - \frac{\delta\rho_i}{\delta\rho_j} I_j \,,
	   \end{aligned}
	   \end{align}

where :math:`i\leq n<j:math:`.

We can now write the AM of the structure as

.. math::
   :label: HUG-eqn-AMconc
	   
	   \begin{align}
	   \begin{aligned}
	   L_{\rm tot} = {} &  \sum_{i=i_{\rm out}^{\rm orb}}^{N-1} I_i  \omega_{\rm rot} + \sum_{i=0}^{i_{\rm out}^{\rm orb}-1}  \frac{\delta\rho_i}{\delta\rho_{i_{\rm out}^{\rm orb}}} I_{i_{\rm out}^{\rm orb}}  \omega_{\rm rot}  \\
	   & + \sum_{i=0}^{i_{\rm out}^{\rm orb}-1} \sum_{j=0}^{i}  \left [ \frac{\delta\rho_j}{\delta\rho_{i}} I_{i} - \frac{\delta\rho_j}{\delta\rho_{i+1}} I_{i+1} \right ] \omega_{{\rm orb},i} \,,
	   \end{aligned}
	   \end{align}

where :math:`i_{\rm out}^{\rm orb}` is the outermost layer that is corotating and :math:`\omega_{{\rm orb},i}` is the orbital angular velocity for layer :math:`i`. 
The first term is the AM of all the spheroids that lie wholly within the corotating region.
The second term is the AM of the material that lies within the corotating region but belongs to spheroids whose surfaces are not corotating.
The third term is the AM of the layers that are rotating with orbital angular velocities. 
The second sum in the third term takes into account that portions of different spheroids are rotating at different orbital velocities.
We can solve this equation to find the :math:`\omega_{\rm rot}` that conserves AM. 

The conservation procedure works as follows.
Firstly, the :math:`\omega_{\rm orb}` for each layer is calculated from the gravitational potential at the equator of the planet.
Then the :math:`\omega_{\rm orb}` are compared with the present :math:`\omega_{\rm rot}` to identify the outermost spheroid that has :math:`\omega_{\rm orb}>\omega_{\rm rot}`, hence determining :math:`i_{\rm out}^{\rm orb}`.
The :math:`\omega` of the non-corotating layers are then set to :math:`\omega_{\rm orb, i}`.
Equation :eq:`HUG-eqn-AMconc` is then solved to give the new :math:`\omega_{\rm rot}` that conserves AM.
The scheme is then iterated over to find an AM conserving angular velocity profile.


