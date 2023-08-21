.. Table of variables and notation used in the code/docs
   

Table of variables
=========================================================================================================


.. _HUG-tab-var_theory:
.. table:: Variables used in describing the theoretical underpinning of HERCULES
   :widths: auto

   ==========================================================  =======================================================
   Symbol                                                      Definition                                                                                             
   ==========================================================  =======================================================
                            Subscripts and superscripts
   -------------------------------------------------------------------------------------------------------------------
   :math:`I`                                                   Denotes regime 1, see Section :ref:`HUG-sec-R1`. 
   :math:`II`                                                  Denotes regime 2, see Section :ref:`HUG-sec-R2`. 
   :math:`III`                                                 Denotes regime 3, see Section :ref:`HUG-sec-R3`. 
   :math:`IV`                                                  Denotes regime 4, see Section :ref:`HUG-sec-R4`. 
   :math:`(i)`                                                 Denotes the layer/spheroid/material layer :math:`i`. 
   :math:`(i, 2k)`                                             Denotes the layer/spheroid :math:`i` and the harmonic degree :math:`2k`. 
   :math:`'`                                                   Prime usually donates dummy variable for integration. 
   
                            General variables
   -------------------------------------------------------------------------------------------------------------------
   :math:`G`                                                   Gravitational constant. 
   :math:`k`                                                   Generally used to indicate spherical harmonic degree. 
   :math:`l`                                                   Generally used to indicate spherical harmonic degree. 
   :math:`\mu`                                                 The cosine of the angle of the position vector measured from the rotation axis: :math:`\mu = \cos(\theta)`. 
   :math:`\omega`                                              Angular velocity. 
   :math:`vec{\omega}`                                         The rotation vector. 
   :math:`P_l`                                                 The Legendre polynomial of degree :math:`l`. 
   :math:`\phi`                                                The angle of the position vector in the equatorial plane relative to a fixed position. 
   :math:`Q`                                                   Rotational potential. 
   :math:`r`                                                   Radius from the origin. 
   :math:`vec{r}`                                              Position vector :math:`(r, \mu, \phi)`, or :math:`(r, \mu)` if axisymmetry is assumed. 
   :math:`\theta`                                              Angle of the position vector measured from the rotation axis. 
   :math:`U`                                                   Total potential: :math:`U=\Phi+Q`. 
   :math:`\Phi`                                                Gravitational potential. 
   :math:`\mathcal{V}`                                         Integration volume. 
   
   
                            Single Body
   -------------------------------------------------------------------------------------------------------------------
   :math:`a`                                                   Equatorial radius (for a spheroid is equivalent to semi-major axis). 
   :math:`\mathcal{A}`                                         Aspect ratio of body: :math:`\mathcal{A}= b/a`. 
   :math:`b`                                                   Polar radius (for a spheroid is equivalent to semi-minor axis). 
   :math:`J_l`                                                 Gravitational moment of degree :math:`l`. For definition see Equation :eq:`HUG-eqn-1lay_J2k`. 
   :math:`K_l (\xi, \mu_r)`                                    For definition see Equations :eq:`HUG-eqn-1lay_K0` and :eq:`HUG-eqn-1lay_K2k`. 
   :math:`M`                                                   Mass of body. For definition see Equation :eq:`HUG-eqn-1lay_M`. 
   :math:`\mu_r`                                               :math:`\mu` at which the radius of the observation intersects the surface of the body i.e. :math:`tilde{r}(\mu_r)=r`. 
   :math:`N_l (\xi, \mu_r)`                                    For definition see Equations :eq:`HUG-eqn-1lay_N0`, :eq:`HUG-eqn-1lay_N1` and :eq:`HUG-eqn-1lay_N2k`. 
   :math:`\tilde{r} (\mu)`                                     Radius of the surface of the body at :math:`\mu`.
   :math:`\rho`                                                Density of the body. 
   :math:`\xi`                                                 Normalized radius: :math:`\xi = r/a`. 
   :math:`\tilde{\xi} (\mu)`                                   Normalized radius of the surface of the body at :math:`\mu`: :math:`\tilde{\xi} = \tilde{r}/a`. 
   
   
                            Concentric layer model
   -------------------------------------------------------------------------------------------------------------------
   :math:`a_i`                                                 Equatorial radius of spheroid/layer :math:`i`. 
   :math:`\mathcal{A}_i`                                       Aspect ratio of spheroid :math:`i`: :math:`\mathcal{A}_i = b_i/a_i`. 
   :math:`b_i`                                                 Polar radius of spheroid/layer :math:`i`. 
   :math:`i_{I}`                                               The lowermost spheroid for which :math:`r < b_i` for a given :math:`r`. 
   :math:`i_{IV}`                                              The uppermost spheroid for which :math:`r > a_i` for a given `r`. 
   :math:`J_{i, 2k}`                                           Scaled gravitational moment of degree :math:`2k` for spheroid :math:`i`. For definition see Equation :eq:`HUG-eqn-Ji2k`. 
   :math:`J_{2k}`                                              Gravitational moment of degree :math:`2k` for whole body. 
   :math:`K_{i, 2k} (\xi_i, \mu_r)`                            For definition see Equation :eq:`HUG-eqn-Ki0` and Equation :eq:`HUG-eqn-Ki2k`. 
   :math:`M_i`                                                 Mass of concentric spheroid :math:`i`. For definition see Equation :eq:`HUG-eqn-Mi`. 
   :math:`N` or `N_{\rm lay}`                                  The number of layers/spheroids. 
   :math:`N_{i, 2k} (\xi_i, \mu_r)`                            For definition see Equations :eq:`HUG-eqn-Ni0`, :eq:`HUG-eqn-Ni2`, and :eq:`HUG-eqn-Ni2k`.
   :math:`\tilde{r}_i (\mu)`                                   Radius of the surface of spheroid :math:`i` at :math:`\mu`.
   :math:`\rho_i`                                              `Real' density of layer :math:`i`. 
   :math:`\delta \rho_i`                                       Density of spheroid :math:`i`. 
   :math:`\Phi_i(r, \mu)`                                      The gravitational potential at a point :math:`(r, \mu)` due to spheroid `i`. 
   :math:`\xi_i`                                               Radius normalized to the equatorial radius of spheroid :math:`i`: :math:`\xi_i = r/a_i`. 
   :math:`\tilde{\xi}_i (\mu)`                                 Radius of surface of spheroid :math:`i` at :math:`\mu` normalized to the equatorial radius of spheroid :math:`i`: :math:`\xi_i = \tilde{r}_i/a_i`.
   
   ==========================================================  =======================================================
