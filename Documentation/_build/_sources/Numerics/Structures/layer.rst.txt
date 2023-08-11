.. Overview of the concentric layer class used in HERCULES
   

.. _HUG-sec-layer_class:
   
Concentric layer
=========================================================================================================


The \texttt{concentric\_layer} class is used to store the parameters for each of the layers/spheroids in a planet and includes functions to calculate properties for a single layer/spheroid. The properties of the layer and spheroid that share an exterior surface are stored in the same structure. 
The variables and functions in the \texttt{concentric\_layer} class are given in Table~\ref{HUG:tab:concentric_layer_class}.


.. Use this for html. May need to use the below for latex
.. _HUG-tab-concentric_layer_class:
.. table:: Concentric layer class
   :widths: auto


   =============================  =============================  =======================================================  =========================================================================================================
   Name                           Type                           Symbol                                                   Description                                                                                             
   =============================  =============================  =======================================================  =========================================================================================================
                            Variables
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   ``Nmu``                        **int**                        :math:`N_{\mu}`                                          Number of :math:`mu` points used to describe the surface of the spheroid. Same as in planet class. 
   ``kmax``                       **int**                        :math:`k_{\rm max}`                                      Maximum value of `k` considered. :math:`2k_{\rm max}` is the maximum spherical harmonic degree included in the calculation. Same as in ``planet`` class. 
   ``omega``                      **double**                     :math:`\omega_i`                                         Rotation rate of layer.  
   ``rho``                        **double**                     :math:`\delta \rho_i`                                    Density of concentric spheroid. 
   ``M``                          **double**                     :math:`M_i`                                              Mass of the concentric spheroid. 
   ``V``                          **double**                     :math:`V_i`                                              Volume of the concentric spheroid. 
   ``a``                          **double**                     :math:`a_i`                                              Equatorial radius of the spheroid. 
   ``b``                          **double**                     :math:`b_i`                                              Polar radius of the spheroid. 
   ``I``                          **double**                     :math:`I_i`                                              Moment of inertia of the spheroid. 
   ``Mbar``                       **double**                     :math:`\bar{M}_i`                                        Precomputed integral for the spheroid. See Section :ref:`HUG-sec-precalc`. 


                              Vectors
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``mu``                         **vec<double>**                :math:`\mu_j`                                            :math:`mu` for each of the points on the surface of the spheroid. 
   ``xi``                         **vec<double>**                :math:`\tilde{\xi}_i (\mu_j)`                            Array of :math:`xi_i` for each :math:`mu_j` point. 
   ``Js``                         **vec<double>**                :math:`J_{2k}`                                           The scaled gravitational moments for the spheroid. See Section :ref:`HUG-sec-Js`. 
   ``Nbar_mu``                    **vec<vec<double>>**           :math:`\bar{N}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`    Array of  :math:`\bar{N}_{i,2k}` for each of the surface points. 
   ``Kbar_mu``                    **vec<vec<double>>**           :math:`\bar{K}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`    Array of  :math:`\bar{K}_{i,2k}` for each of the surface points. 
   ``Nbar_integrand``             **vec<vec<double>>**                                                                    Array of the integrand to calculate :math:`\bar{N}_{i,2k}` evaluated at each surface point.   
   ``Kbar_integrand``             **vec<vec<double>>**                                                                    Array of the integrand to calculate :math:`\bar{K}_{i,2k}` evaluated at each surface point. 
   
                              Functions
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``calc_I``                                                                                                             Function to calculate the moments of inertia, :math:`I_i`, of the spheroid. 
   ``calc_Mbar``                                                                                                          Function to calculate :math:`\bar{M}_i` for the spheroid. 
   ``calc_M``                                                                                                             Function to calculate :math:`M_i` for the spheroid. Requires the calculation of :math:`\bar{M}_i` before being called. 
   ``calc_Js``                                                                                                            Function to calculate :math:`\bar{J}_{i,2k}` for the spheroid. 
   ``precalc_Nbar``                                                                                                       Function to precalculate ``Nbar_mu``  and ``Nbar_integrand``. 
   ``precalc_Kbar``                                                                                                       Function to precalculate ``Kbar_mu``  and ``Kbar_integrand``. 
   ``calc_Pbar``                                                                                                          Function to calculate :math:`\bar{P}_{2k}(\mu_r)`. 
   ``calc_VRegI``                                                                                                         Function to calculate the gravitational potential for a point in Regime I. Requires calling ``precalc_Nbar``, ``precalc_Kbar``, ``calc_Mbar`` and ``calc_Js`` before being called.  
   ``calc_VRegII``                                                                                                        Function to calculate the gravitational potential for a point in Regime II or III. Requires calling ``precalc_Nbar``, ``precalc_Kbar``, ``calc_Mbar`` and ``calc_Js`` before being called.   
   ``calc_VRegIV``                                                                                                        Function to calculate the gravitational potential for a point in Regime IV. Requires calling ``precalc_Nbar``, ``precalc_Kbar``, ``calc_Mbar`` and ``calc_Js`` before being called. 
   ``calc_mu_r``                                                                                                          Function to calculate :math:`mu_r` for a given point for this spheroid. 
   ``calc_N``                                                                                                             Function to calculate :math:`N_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling ``precalc_Nbar`` before being called. 
   ``calc_K``                                                                                                             Function to calculate :math:`K_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling ``precalc_Kbar`` before being called. 
   ``write_binary``                                                                                                       Function to write out a layer to a binary file. See Section :ref:`HUG-sec-output`. 
   ``read_binary``                                                                                                        Function to read in a layer from a binary output file. 
  
   =============================  =============================  =======================================================  =========================================================================================================




