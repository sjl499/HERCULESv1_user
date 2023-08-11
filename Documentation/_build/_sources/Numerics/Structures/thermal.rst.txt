.. Overview of the thermal profile class used in HERCULES
   

Thermal profile
=========================================================================================================
   
The ``thermo_profile`` class describes the thermal profile for a given material, and contains functions for the manipulation of the same. The parameters and functions of the class are given in the table below.




.. Use this for html. May need to use the below for latex
.. _HUG-tab-thermo_profile_class:
.. table:: Thermo profile class
   :widths: auto


   =============================  =============================  =======================================================  =========================================================================================================
   Name                           Type                           Symbol                                                   Description                                                                                             
   =============================  =============================  =======================================================  =========================================================================================================
                            Variables
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``flag_type``                  **int**                                                                                 Flag for determining the type of thermal profile used
   ``Npoints``                    **int**                                                                                 Number of points describing the thermal profile
   ``file_name``                  **str**                                                                                 File name (and location) for thermal profile (if used). 

                              Vectors
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``m``                          **vec<double>**                :math:`M_{\rm int}`                                      Integrated mass that defines the thermal profile for some options. 
   ``S``                          **vec<double>**                :math:`S`                                                Entropy points for thermal profile. 
   ``rho``                        **vec<double>**                :math:`rho`                                              Density points for thermal profile. 
   ``GPE``                        **vec<double>**                :math:`E_{\rm g}`                                        Gravitational potential energy.
   ``U``                          **vec<vec<double>>**           :math:`E`                                                Internal energy.
   ``KE``                         **vec<vec<double>>**           :math:`E_{\rm K}`                                        Kinetic energy.
   ``Etot``                       **vec<vec<double>>**           :math:`E_{\rm tot}`                                      Total energy.

                              Functions
   --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``read_ascii``                 **void**                                                                                Read in a thermal profile structure from a given ascii file
   ``write_binary``               **void**                                                                                Function to write out a thermal profile to a binary file. See Section :ref:`HUG-sec-output`. 
   ``read_binary``                **void**                                                                                Function to read in a thermal profile from a binary output file.
   ``calc_S_flag1``               **double**                                                                              Calculate the entropy for a given integrated mass in the routine described in Kleine & Lock XXXXX

   =============================  =============================  =======================================================  =========================================================================================================





