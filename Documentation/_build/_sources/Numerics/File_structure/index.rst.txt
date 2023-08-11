.. Outline of the code structure in HERCULES

.. _UG-sec-file_structure:

Code structure
=========================================================================================================
   

The code for HERCULES is split between several files. 
The table below outlines the contents of each of these files for easy reference.



.. Use this for html. May need to use the below for latex
.. _HUG-tab-files:
.. table:: HERCULES file structure.
   :widths: auto

   
   ====================================================  =====================================================  ============================================================================================
   File name                                             Item                                                   Description
   ====================================================  =====================================================  ============================================================================================
   ``concentric_layer_class.h``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    ``concentric_layer``                                   ``concentric_layer`` class. For description see Section :ref:`HUG-sec-layer_class`.
   
   ``concentric_layer_functions.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``concentric_layer.calc_I``                            Function to calculate the moments of inertia, :math:`I_i`, of the spheroid. 
   ..                                                    ``concentric_layer.calc_Mbar``                         Function to calculate :math:`\bar{M}_i` for the spheroid. 
   ..                                                    ``concentric_layer.calc_M``                            Function to calculate :math:`M_i` for the spheroid. Requires the calculation of :math:`\bar{M}_i` before being called. 
   ..                                                    ``concentric_layer.precalc_Nbar``                      Function to precalculate ``Nbar_mu``  and ``Nbar_integrand``. 
   ..                                                    ``concentric_layer.precalc_Kbar``                      Function to precalculate ``Kbar_mu``  and ``Kbar_integrand``. 
   ..                                                    ``concentric_layer.calc_Pbar``                         Function to calculate :math:`\bar{P}_{2k}(\mu_r)`. 
   ..                                                    ``concentric_layer.calc_Js``                           Function to calculate :math:`\bar{J}_{i,2k}` for the spheroid. 
   ..                                                    ``concentric_layer.calc_VRegI``                        Function to calculate the gravitational potential for a point in Regime I. Requires calling ``precalc_Nbar``, ``precalc_Kbar``, ``calc_Mbar`` and ``calc_Js`` before being called.  
   ..                                                    ``concentric_layer.calc_VRegII``                       Function to calculate the gravitational potential for a point in Regime II or III. Requires calling ``precalc_Nbar``, ``precalc_Kbar``, ``calc_Mbar`` and ``calc_Js`` before being called.  
   ..                                                    ``concentric_layer.calc_VRegIV``                       Function to calculate the gravitational potential for a point in Regime IV. Requires calling ``precalc_Nbar``, ``precalc_Kbar``, ``calc_Mbar`` and ``calc_Js`` before being called. 
   ..                                                    ``concentric_layer.calc_mu_r``                         Function to calculate :math:`\mu_r` for a given point for this spheroid. 
   ..                                                    ``concentric_layer.calc_N``                            Function to calculate :math:`N_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling ``precalc_Nbar`` before being called. 
   ..                                                    ``concentric_layer.calc_K``                            Function to calculate :math:`K_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling ``precalc_Kbar`` before being called. 
   ..                                                    ``concentric_layer.write_binary``                      Function to write out a layer to a binary file. See Section :ref:`HUG-sec-output`. 
   ..                                                    ``concentric_layer.read_binary``                       Function to read in a layer from a binary output file. 

 
   ``constants.h``                
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``CONST``                                              ``CONST`` namespace. Used to store values not used in standard C++ libraries. 


   ``EOS_class.h``     
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``EOS``                                                 ``EOS`` class. For description see Section :ref:`HUG-sec-EOS_class`. 

   ``EOS_functions.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``EOS.read_EOSfile``                                    Read in a HERCULES EOS file into the ``EOS`` class. 
   .. 							 ``EOS.write_binary``                                    Function to write out a layer to a binary output file. See Section :ref:`HUG-sec-output`. 
   ..							 ``EOS.read_binary``                                     Function to read in a layer from a binary output file. 
   .. 							 ``EOS.calc_rho``                                        Calculate the density from a given pressure point by interpolating the EOS points. 


   ``general_functions.h``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``integrate``                                           See below. 

   ``general_functions.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``integrate``                                           Function to integrate an array with equally spaced points between two given elements. Uses the most accurate method available for the number of points: Bode's rule; Simpson's '3/8'ths rule; Simpson's rule; or the extended Simpson's rule :cite:`Ziegel2007`. 


   ``header.h``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``initialization``                                      See below. 
   ..                                                    ``itterate``                                            See below. 

   ``hercules.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``main``                                                Root for HERCULES. Initializes the data structures, calls both ``initialisation`` and ``itterate`` and deals with the timing of the code. 

   ``initialisation.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``initialisation``                                      Function that orchestrates the initialization of the structure depending on the start flag (see Section :ref:`HUG-sec-init`). 


   ``io_routines.h``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``read_input``                                          See below. 
   ..           					 ``write_binary_structure``                              See below. 
   ..							 ``read_binary_structure``                               See below. 

   ``io_routines.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``read_input``                                          Read the HERCULES input file (see Section :ref:`HUG-sec-input`). 
   ..							 ``write_binary_structure``                              Writes the structure out to a binary output file. This function relies on the class specific ``write_binary`` functions. 
   ..							 ``read_binary_structure``                               Read in a structure from a binary output file. This function relies on the class specific ``read_binary`` functions. 

   ``itterate.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``itterate``                                            Function that orchestrates the iteration section of the code. This includes the shape (see Section :ref:`HUG-sec-shape`) and mass/AM control iterations (see Sections :ref:`HUG-sec-Mconc` and :ref:`HUG-sec-AMconc`). 

   ``parameters_class.h``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``parameters``                                          For description of class see Section :ref:`HUG-sec-param_class`. 

   ``parameters_functions.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``parameters.write_binary``                             Function to write out the ``parameter`` class to a binary output file. See Section :ref:`HUG-sec-output`. 
   ..							 ``parameters.read_binary``                              Function to read in a ``parameter`` class from a binary output file. 


   ``planet_class.h``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    ``planet``                                              For description of class see Section :ref:`HUG-sec-planet_class`.

   ``planet_functions.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                     ``planet.precalc_Plegendre``                           Function to precalculate the Legendre polynomials. 
   ..							  ``planet.initialise_ellipsoids``                       Initialization routine for constant density ellipsoids. 
   ..							  ``planet.calc_V``                                      Function to calculate the gravitational potential at a point. Requires calculation of :math:`\bar{M}_i`, :math:`\bar{N}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{K}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{P}_{2k}` and :math:`\bar{J}_{i,2k}` for each spheroid (``concentric_layer.calc_M``, ``concentric_layer.precalc_Nbar``, ``concentric_layer.precalc_Kbar`` and ``concentric_layer.calc_Js``) before being called. 
   ..							  ``planet.calc_Q``                                      Function to calculate the rotational potential at a point. 
   ..							  ``planet.calc_X``                                      Function to calculate :math:`U(r, \mu)-U(a_i, 0)` for the shape iteration. Requires calculation of :math:`U(a_i, 0)` before being called. 
   ..							  ``planet.calc_Mtot``                                   Function to calculate the present mass of the body. Requires calculation of :math:`M_i` for each spheroid (``concentric_layer.calc_M``) before being called. 
   ..							  ``planet.calc_Ltot``                                   Function to calculate the total AM of the body. Requires calculation of :math:`I_i` for each spheroid (``concentric_layer.calc_I``) before being called. 
   ..							  ``planet.calc_Mout``                                   Function to calculate :math:`M_{\rm out}^i` for each spheroid. Requires calculation of :math:`M_i` for each spheroid (``concentric_layer.calc_M``) before being called.  
   ..							  ``planet.calc_Lout``                                   Function to calculate :math:`L_{\rm out}^i` for each spheroid. Requires calculation of :math:`I_i` for each spheroid (``concentric_layer.calc_I``) before being called. 
   ..							  ``planet.calc_Js``                                     Function to calculate the gravitational moments, :math:`J_{2k}`, for the whole body. Requires calculation of :math:`J_{i, 2k}` for each spheroid (``concentric_layer.calc_Js``) before being called.
   ..							  ``planet.write_binary``                                Function to write out the structure to a binary output file. See Section :ref:`HUG-sec-output`. 
   ..							  ``planet.read_binary``                                 Function to read in a structure from a binary output file. 

   ``vector_operations.h``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    ..                                                    ``VecDoub.VecMultiply``                                See below. 
    ..							  ``VecDoub.VecDivide``                                  See below. 
    ..							  ``VecDoub.ScalMultiply``                               See below. 
    ..							  ``VecDoub.VecExp``                                     See below. 
    ..							  ``VecDoub.VecSum``                                     See below. 
    ..							  ``VecDoub.VecPow``                                     See below. 
    ..							  ``VecDoub.VecAdd``                                     See below. 
    ..							  ``VecDoub.VecSubtract``                                See below. 
    ..							  ``VecDoub.VecExponent``                                See below. 
    ..							  ``VecDoub.ScalAdd``                                    See below. 
    ..							  ``VecDoub.VecGrad2``                                   See below. 

   ``vector_operations.cc``
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    ..                                                    ``VecDoub.VecMultiply``                                A function to multiply two vectors of doubles element-wise.
    ..							  ``VecDoub.VecDivide``                                  A function to divide two vectors of doubles element-wise. 
    ..							  ``VecDoub.ScalMultiply``                               A function to multiply all the elements in a vector of doubles by a single scalar. 
    ..							  ``VecDoub.VecExp``                                     A function to take the exponential of a vector of doubles element wise i.e. :math:`e^{x_i}`. 
    ..							  ``VecDoub.VecSum``                                     A function to sum an array of doubles. 
    ..							  ``VecDoub.VecPow``                                     A function to take the elements of a vector of doubles to a given power (:math:`\alpha`), i.e., :math:`x_i^{\alpha}`. 
    ..							  ``VecDoub.VecAdd``                                     A function to add two vectors of doubles element-wise.
    ..							  ``VecDoub.VecSubtract``                                A function to subtract one vector of doubles from another element-wise.  
    ..							  ``VecDoub.VecExponent``                                A function to take a vector of doubles and put each element as the exponent of a constant to create a new vector of doubles i.e. :math:`c^{x_i}`. 
    ..							  ``VecDoub.ScalAdd``                                    Add a scalar to each element of a vector of doubles. 
    ..							  ``VecDoub.VecGrad2``                                   Take the gradient of an unevenly spaced vector of doubles to second order in :math:`\mathrm{d}x`. 



   ====================================================  =====================================================  ============================================================================================						       
