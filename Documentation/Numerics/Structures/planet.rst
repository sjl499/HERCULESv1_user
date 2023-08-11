.. Overview of the planet class used in HERCULES


.. _HUG-sec-planet_class:

Planet
=========================================================================================================

The ``planet`` class is used to store the properties of the planet and contains the functions to calculate the properties of the planet.
The information about each of the layers/spheroids is also included as a vector containing ``concentric_layer`` classes.
The variables and functions in the ``planet`` class are given in the table below.



.. Use this for html. May need to use the below for latex
.. _HUG-tab-planet_class:
.. table:: Planet class
   :widths: auto


   =============================  =============================  ===================================  =========================================================================================================
   Name                           Type                           Symbol                               Description                                                                                             
   =============================  =============================  ===================================  =========================================================================================================
                            Variables
   ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``Nmu``                        **int**                        :math:`N_{\mu}`                      Number of :math:`\mu` points used to describe surfaces. 
   ``Nlayer``                     **int**                        :math:`N_{\rm lay}`                  Number of concentric layers/spheroids. 
   ``Nmaterial``                  **int**                        :math:`N_{\rm mat}`                  Number of material layers. 
   ``kmax``                       **int**                        :math:`k_{\rm max}`                  Maximum value of `k` considered. :math:`2k_{\rm max}` is the maximum spherical harmonic degree included in the calculation. 
   ``Mtot``                       **double**                     :math:`M`                            Total mass of the body. 
   ``Ltot``                       **double**                     :math:`L`                            Total AM of the body. 
   ``omega_rot``                  **double**                     :math:`\omega_{\rm rot}`             Rotation rate of corotating section of planet. 
   ``pmin``                       **double**                     :math:`p_{\rm min}`                  Imposed pressure at the outside of the outermost surface of the structure. See Sectionm :ref:`HUG-sec-press_calc`. 
   ``amax``                       **double**                     :math:`a_0`                          The equatorial radius of the outermost spheroid. 
   ``aspect``                     **double**                     :math:`\mathcal{A}_0`                Aspect ratio of the outermost spheroid. 
   ``ref_rho``                    **double**                     :math:`\rho_{\rm ref}`               Reference density for some mass control routines. See Section :ref:`HUG-sec-Mconc`. 
   ``Mtot_tar``                   **double**                     :math:`\sum M_{\rm tar}^i`           Target mass of the whole body for mass conservation routines. 
   ``Ltot_tar``                   **double**                     :math:`\sum L_{\rm tar}^i`           Target AM of the whole body for AM conservation routines. 
   ``Ucore``                      **double**                     :math:`U_{\rm core}`                 Total potential at the centre of the body. 
   ``pcore``                      **double**                     :math:`p_{\rm core}`                 Pressure at the centre of the body. 
   
                              Vectors
   ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``real_rho``                   **vec<double>**                :math:`\rho_i`                       The 'real' densities of each of the layers. 
   ``press``                      **vec<double>**                :math:`p_i`                          Pressure at the top of each of the layers. 
   ``dpdr``                       **vec<double>**                :math:`\mathrm{d}p/\mathrm{d}r`      Equatorial pressure gradient. 
   ``mu``                         **vec<double>**                :math:`\mu_i`                        Array of :math:`\mu` points. 
   ``Ulayers``                    **vec<double>**                :math:`U(a_i, 0)`                    Total potential at the equator of each spheroid.
   ``flag_material``              **vec<int>**                                                        Flag for each layer as to what material layer it belongs to. Starting from 0 for the outside material layer. 
   ``M_materials``                **vec<double>**                :math:`M_{\rm tar}^i`                The target mass for each of the material layers so they can be conserved separately. 
   ``material_lay``               **vec<int>**                   :math:`N_{\rm lay}^{\rm mat}`        Number of layers in each material. 
   ``layers``                     **vec<concentric_layer>**                                           Vector of ``concentric_layer`` classes containing the details of each of the layers/spheroids in the planet. 
   ``materials``                  **vec<EOS>**                                                        Vector of EOS classes containing the EOS for each of the materials.
   ``thermo_profiles``            **vec<thermo_profile>**                                             Vector of thermo_profile classes containing the thermal profile for each of the materials. 
   ``Plegendre``                  **vec<double>**                :math:`P_{2k}(\mu_i)`                Array of precomputed Legendre Polynomials for each :math:`\mu` point. 
   ``Mout``                       **vec<double>**                :math:`M_{\rm out}^i`                Mass of material at cylindrical radii greater than the equatorial radius of each spheroid.
   ``Lout``                       **vec<double>**                :math:`L_{\rm out}^i`                AM at cylindrical radii greater than the equatorial radius of each spheroid.
   ``Mint_material``              **vec<double>**                :math:`M_{\rm int}^j_i`              Mass of the current  material (the material of a given spheroid, :math:`j`) that is in layers outside the current layer, :math:`i`. 
   ``Js``                         **vec<double>**                :math:`J_{2k}`                       The gravitational moments for the whole structure. 

   
                              Functions
   ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``precalc_Plegendre``          **void**                                                            Function to pre-calculate the Legendre polynomials for each :math:`\mu` point. 
   ``initialise_ellipsoids``      **void**                                                            Initialization routine for constant density ellipsoids. 
   ``calc_V``                     **double**                                                          Function to calculate the gravitational potential at a point. Requires calculation of :math:`\bar{M}_i`, :math:`\bar{N}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{K}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{P}_{2k}` and :math:`\bar{J}_{i,2k}` for each spheroid (``concentric_layer.calc_M``, ``concentric_layer.precalc_Nbar``, ``concentric_layer.precalc_Kbar`` and ``concentric_layer.calc_Js``) before being called. 
   ``calc_Q``                     **double**                                                          Function to calculate the rotational potential at a point. 
   ``calc_X``                     **double**                                                          Function to calculate :math:`U(r, \mu)-U(a_i, 0)` for the shape iteration. Requires calculation of :math:`U(a_i, 0)` before being called. 
   ``calc_Mtot``                  **void**                                                            Function to calculate the present mass of the body. Requires calculation of :math:`M_i` for each spheroid (``concentric_layer.calc_M``) before being called. 
   ``calc_Ltot``                  **void**                                                            Function to calculate the total AM of the body. Requires calculation of :math:`I_i` for each spheroid (``concentric_layer.calc_I``) before being called. 
   ``calc_Mout``                  **void**                                                            Function to calculate :math:`M_{\rm out}^i` for each layer. Requires calculation of :math:`M_i` for each spheroid (``concentric_layer.calc_M``) before being called.  
   ``calc_Lout``                  **void**                                                            Function to calculate :math:`L_{\rm out}^i` for each layer. Requires calculation of :math:`I_i` for each spheroid (``concentric_layer.calc_I``) before being called. 
   ``calc_Js``                    **void**                                                            Function to calculate the gravitational moments, :math:`J_{2k}`, for the whole body. Requires calculation of `J_{i, 2k}` for each layer (``concentric_layer.calc_Js``) before being called.
   ``calc_Mint_material``         **void**                                                            Function to calculate :math:`M_{\rm int}^j_i`, the integrated mass of the current material layer, :math:`j`, outside the given spheroid, :math:`i` for each layer (Section :ref:`HUG-sec-Mout`).
   ``write_binary``               **void**                                                            Function to write out the structure to a binary file. See Section :ref:`HUG-sec-output`. 
   ``read_binary``                **void**                                                            Function to read in a structure from a binary file. 



   =============================  =============================  ===================================  =========================================================================================================


