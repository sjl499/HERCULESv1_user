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
   :file:`concentric_layer_class.h`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:class:`concentric_layer`                          :cpp:class:`concentric_layer` class.
   
   :file:`concentric_layer_functions.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    :cpp:func:`concentric_layer::calc_I`                    Function to calculate the moments of inertia, :math:`I_i`, of the spheroid. 
   ..                                                    :cpp:func:`concentric_layer::calc_Mbar`                 Function to calculate :math:`\bar{M}_i` for the spheroid. 
   ..                                                    :cpp:func:`concentric_layer::calc_M`                    Function to calculate :math:`M_i` for the spheroid. Requires the calculation of :math:`\bar{M}_i` by :cpp:func:`concentric_layer::calc_Mbar` before being called. 
   ..                                                    :cpp:func:`concentric_layer::precalc_Nbar`              Function to precalculate :cpp:var:`concentric_layer::Nbar_mu`  and :cpp:var:`concentric_layer::Nbar_integrand`. 
   ..                                                    :cpp:func:`concentric_layer::precalc_Kbar`              Function to precalculate :cpp:var:`concentric_layer::Kbar_mu`  and :cpp:var:`concentric_layer::Kbar_integrand`. 
   ..                                                    :cpp:func:`concentric_layer::calc_Pbar`                 Function to calculate :math:`\bar{P}_{2k}(\mu_r)`. 
   ..                                                    :cpp:func:`concentric_layer::calc_Js`                   Function to calculate :math:`\bar{J}_{i,2k}` for the spheroid. 
   ..                                                    :cpp:func:`concentric_layer::calc_VRegI`                Function to calculate the gravitational potential for a point in Regime I. Requires calling :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar`, :cpp:func:`concentric_layer::calc_Mbar` and :cpp:func:`concentric_layer::calc_Js` before being called.  
   ..                                                    :cpp:func:`concentric_layer::calc_VRegII`               Function to calculate the gravitational potential for a point in Regime II or III. Requires calling :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar`, :cpp:func:`concentric_layer::calc_Mbar` and :cpp:func:`concentric_layer::calc_Js` before being called.  
   ..                                                    :cpp:func:`concentric_layer::calc_VRegIV`               Function to calculate the gravitational potential for a point in Regime IV. Requires calling :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar`, :cpp:func:`concentric_layer::calc_Mbar` and :cpp:func:`concentric_layer::calc_Js` before being called. 
   ..                                                    :cpp:func:`concentric_layer::calc_mu_r`                 Function to calculate :math:`\mu_r` for a given point for this spheroid. 
   ..                                                    :cpp:func:`concentric_layer::calc_N`                    Function to calculate :math:`N_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling `:cpp:func:`concentric_layer::precalc_Nbar` before being called. 
   ..                                                    :cpp:func:`concentric_layer::calc_K`                    Function to calculate :math:`K_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling :cpp:func:`concentric_layer::precalc_Kbar` before being called. 
   ..                                                    :cpp:func:`concentric_layer::write_binary`              Function to write out a layer to a binary file. See Section :ref:`HUG-sec-output`. 
   ..                                                    :cpp:func:`concentric_layer::read_binary`               Function to read in a layer from a binary output file. 

 
   :file:`constants.h`                
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:any:`CONST`                                        Namespace used to store values not used in standard C++ libraries. 
   

   :file:`EOS_class.h`     
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:struct:`EOS`                                       Class for holding and processing the thermodynamic state of a given material. For description see Section :ref:`HUG-sec-EOS_class`. 
   
   :file:`EOS_functions.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:func:`EOS::read_EOSfile`                            Read in a HERCULES EOS file into the :cpp:struct:`EOS` class. 
   .. 							 :cpp:func:`EOS::write_binary`                            Function to write out a layer to a binary output file. See Section :ref:`HUG-sec-output`. 
   ..							 :cpp:func:`EOS::read_binary`                             Function to read in a layer from a binary output file. 
   .. 							 :cpp:func:`EOS::calc_rho`                                Calculate the density from a given pressure point by interpolating the EOS points. 
   
   
   :file:`general_functions.h`  
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:func:`integrate`                                    See below. 
   
   :file:`general_functions.cc`  
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:func:`integrate`                                     Function to integrate an array with equally spaced points between two given elements. Uses the most accurate method available for the number of points: Bode's rule; Simpson's '3/8'ths rule; Simpson's rule; or the extended Simpson's rule :cite:`Ziegel2007`. 
   
   
   :file:`header.h` 
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:func:`initialization`                               See below. 
   ..                                                    :cpp:func:`itterate`                                     See below. 
   
   :file:`hercules.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    :cpp:func:`main`                                          Root for HERCULES. Initializes the data structures, calls both :cpp:func:`initialisation` and :cpp:func:`itterate` and deals with the timing of the code. 

   :file:`initialisation.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    :cpp:func:`initialisation`                                Function that orchestrates the initialization of the structure depending on the start flag (see Section :ref:`HUG-sec-init`). 


   :file:`io_routines.h`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    :cpp:func:`read_input`                                    See below. 
   ..           					 :cpp:func:`write_binary_structure`                        See below. 
   ..							 :cpp:func:`read_binary_structure`                         See below. 

   :file:`io_routines.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:func:`read_input`                                    Read the HERCULES input file (see Section :ref:`HUG-sec-input`). 
   ..							 :cpp:func:`write_binary_structure`                        Writes the structure out to a binary output file. This function relies on the class specific write functions. 
   ..							 :cpp:func:`read_binary_structure`                         Read in a structure from a binary output file. This function relies on the class specific read functions. 
   
   :file:`itterate.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    :cpp:func:`itterate`                                      Function that orchestrates the iteration section of the code. This includes the shape (see Section :ref:`HUG-sec-shape`) and mass/AM control iterations (see Sections :ref:`HUG-sec-Mconc` and :ref:`HUG-sec-AMconc`). 

   :file:`parameters_class.h`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    :cpp:class:`parameters`                                   For description of class see Section :ref:`HUG-sec-param_class`. 

   :file:`parameters_functions.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                    :cpp:func:`parameters::write_binary`                      Function to write out the :cpp:class:`parameters` class to a binary output file. See Section :ref:`HUG-sec-output`. 
   ..							 :cpp:func:`parameters::read_binary`                       Function to read in a :cpp:class:`parameters` class from a binary output file. 


   :file:`planet_class.h`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ..                                                    :cpp:class:`planet`                                       For description of class see Section :ref:`HUG-sec-planet_class`.
   
   :file:`planet_functions.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ..                                                     :cpp:func:`planet::precalc_Plegendre`                    Function to precalculate the Legendre polynomials. 
   ..							  :cpp:func:`planet::initialise_ellipsoids`                Initialization routine for constant density ellipsoids. 
   ..							  :cpp:func:`planet::calc_V`                               Function to calculate the gravitational potential at a point. Requires calculation of :math:`\bar{M}_i`, :math:`\bar{N}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{K}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{P}_{2k}` and :math:`\bar{J}_{i,2k}` for each spheroid (:cpp:func:`concentric_layer::calc_M`, :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar` and :cpp:func:`concentric_layer::calc_Js`) before being called. 
   ..							  :cpp:func:`planet::calc_Q`                               Function to calculate the rotational potential at a point. 
   ..							  :cpp:func:`planet::calc_X`                               Function to calculate :math:`U(r, \mu)-U(a_i, 0)` for the shape iteration. Requires calculation of :math:`U(a_i, 0)` before being called. 
   ..							  :cpp:func:`planet::calc_Mtot`                            Function to calculate the present mass of the body. Requires calculation of :math:`M_i` for each spheroid (:cpp:func:`concentric_layer::calc_M`) before being called. 
   ..							  :cpp:func:`planet::calc_Ltot`                            Function to calculate the total AM of the body. Requires calculation of :math:`I_i` for each spheroid (:cpp:func:`concentric_layer::calc_I`) before being called. 
   ..							  :cpp:func:`planet::calc_Mout`                            Function to calculate :math:`M_{\rm out}^i` for each spheroid. Requires calculation of :math:`M_i` for each spheroid (:cpp:func:`concentric_layer::calc_M`) before being called.  
   ..							  :cpp:func:`planet::calc_Lout`                            Function to calculate :math:`L_{\rm out}^i` for each spheroid. Requires calculation of :math:`I_i` for each spheroid (:cpp:func:`concentric_layer::calc_I`) before being called. 
   ..							  :cpp:func:`planet::calc_Js`                              Function to calculate the gravitational moments, :math:`J_{2k}`, for the whole body. Requires calculation of :math:`J_{i, 2k}` for each spheroid (:cpp:func:`concentric_layer::calc_Js`) before being called.
   ..							  :cpp:func:`planet::write_binary`                         Function to write out the structure to a binary output file. See Section :ref:`HUG-sec-output`. 
   ..							  :cpp:func:`planet::read_binary`                          Function to read in a structure from a binary output file. 

   :file:`vector_operations.h`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    ..                                                    :cpp:any:`VecDoub`                                       Namespace for vector operations

   :file:`vector_operations.cc`
   ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

    ..                                                    :cpp:func:`VecDoub::VecMultiply`                         A function to multiply two vectors of doubles element-wise.
    ..							  :cpp:func:`VecDoub::VecDivide`                           A function to divide two vectors of doubles element-wise. 
    ..							  :cpp:func:`VecDoub::ScalMultiply`                        A function to multiply all the elements in a vector of doubles by a single scalar. 
    ..							  :cpp:func:`VecDoub::VecExp`                              A function to take the exponential of a vector of doubles element wise i.e. :math:`e^{x_i}`. 
    ..							  :cpp:func:`VecDoub::VecSum`                              A function to sum an array of doubles. 
    ..							  :cpp:func:`VecDoub::VecPow`                              A function to take the elements of a vector of doubles to a given power (:math:`\alpha`), i.e., :math:`x_i^{\alpha}`. 
    ..							  :cpp:func:`VecDoub::VecAdd`                              A function to add two vectors of doubles element-wise.
    ..							  :cpp:func:`VecDoub::VecSubtract`                         A function to subtract one vector of doubles from another element-wise.  
    ..							  :cpp:func:`VecDoub::VecExponent`                         A function to take a vector of doubles and put each element as the exponent of a constant to create a new vector of doubles i.e. :math:`c^{x_i}`. 
    ..							  :cpp:func:`VecDoub::ScalAdd`                             Add a scalar to each element of a vector of doubles. 
    ..							  :cpp:func:`VecDoub::VecGrad2`                            Take the gradient of an unevenly spaced vector of doubles to second order in :math:`\mathrm{d}x`. 



   ====================================================  =====================================================  ============================================================================================						       
