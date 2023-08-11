.. Overview of the materials class used in HERCULES

.. _HUG-sec-EOS_class:

EOS/material class
=========================================================================================================
   


The ``EOS`` class contains the information needed for a material EOS in HERCULES.
The variables and functions in the ``EOS`` class are given below.




.. Use this for html. May need to use the below for latex
.. _HUG-tab-EOS_class:
.. table:: EOS/material class
   :widths: auto


   =============================  =============================  =======================================================  =========================================================================================================
   Name                           Type                           Symbol                                                   Description                                                                                             
   =============================  =============================  =======================================================  =========================================================================================================
                            Variables
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``std_fname``                   **str**                                                                                Name and location of EOS file used. If more than one SESAME file are provided this is the standard format file.
   ``ext_fname``                   **str**                                                                                Name and location of an extended output SESAME EOS file if needed.
   ``flag_EOS``                    **int**                                                                                Flag as to which EOS option to use (see Section :ref:`HUG-sec-EOS`).
   ``flag_ext``                    **int**                                                                                Flag as to whether an extended EOS is provided 
   ``EOS_type``                    **int**                                                                                Flag for the type of EOS used. See Sections :ref:`HUG-sec-thermo` and :ref:`HUG-sec-EOS_files`.
   ``flag_interp``                 **int**                                                                                Flag to determine which routine to use to interpolate between EOS points. Used in some EOS options.
   ``rho_interp_min``              **int**                                                                                Density cutoff between different interpolation routines, used in some EOS options
   ``Ndata``                       **int**                                                                                Number of EOS points in primary direction of EOS.
   ``Ndata2``                      **int**                                                                                If used in EOS, number of EOS points in secondary direction. 

                              Vectors
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``p``                           **vec<double>**                :math:`p`                                                Pressure for EOS points for 1D EOSs. 
   ``rho``                         **vec<double>**                :math:`\rho`                                             Density for EOS points for 1D EOSs. 
   ``T``                           **vec<double>**                :math:`T`                                                Temperature for EOS points for 1D EOSs. 
   ``S``                           **vec<double>**                :math:`S`                                                Entropy for EOS points for 1D EOSs.
   ``parr``                        **vec<vec<double>>**                                                                    Pressure array for 2D EOS. 
   ``rhoarr``                      **vec<vec<double>>**                                                                    Density array for 2D EOS. 
   ``Tarr``                        **vec<vec<double>>**                                                                    Temperature array for 2D EOS. 
   ``Sarr``                        **vec<vec<double>>**                                                                    Entropy array for 2D EOS.
   ``Earr``                        **vec<vec<double>>**                                                                    Internal energy array for 2D EOS. 
   ``carr``                        **vec<vec<double>>**                                                                    Sound speed for 2D EOS. 
   ``Farr``                        **vec<vec<double>>**                                                                    Helmholtz free energy array for 2D EOS. 
   ``cvarr``                       **vec<vec<double>>**                                                                    Heat capacity array for 2D EOS.
   ``KPAflag_arr``                 **vec<vec<int>>**                                                                       Array of KPA flags for some 2D EOS. 
   ``MDQflag_arr``                 **vec<vec<int>>**                                                                       Array of MDQ flags for some 2D EOS.
   ``parrT``                       **vec<vec<double>>**                                                                    Transpose of pressure array for 2D EOS. 
   ``rhoarrT``                     **vec<vec<double>>**                                                                    Transpose of density array for 2D EOS. 
   ``TarrT``                       **vec<vec<double>>**                                                                    Transpose of temperature array for 2D EOS. 
   ``SarrT``                       **vec<vec<double>>**                                                                    Transpose of entropy array for 2D EOS.
   ``EarrT``                       **vec<vec<double>>**                                                                    Transpose of internal energy array for 2D EOS. 
   ``carrT``                       **vec<vec<double>>**                                                                    Transpose of sound speed for 2D EOS. 
   ``FarrT``                       **vec<vec<double>>**                                                                    Transpose of Helmholtz free energy array for 2D EOS. 
   ``cvarrT``                      **vec<vec<double>>**                                                                    Transpose of heat capacity array for 2D EOS.
   ``KPAflag_arrT``                **vec<vec<int>>**                                                                       Transpose of array of KPA flags for some 2D EOS. 
   ``MDQflag_arrT``                **vec<vec<int>>**                                                                       Transpose of array of MDQ flags for some 2D EOS.

                              Functions
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``read_EOSfile``                **void**                                                                                Read in a HERCULES EOS file into the ``EOS`` structure. 
   ``write_binary``                **void**                                                                                Function to write out a layer to a binary file. See Section :ref:`HUG-sec-output`. 
   ``read_binary``                 **void**                                                                                Function to read in an EOS from a binary output file.
   ``calc_var``                    **vec<double>**                                                                         Calculate thermodynamics properties from other properties

   =============================  =============================  =======================================================  =========================================================================================================




