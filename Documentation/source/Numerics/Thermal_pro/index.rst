.. Overview of thermal profile options
   
.. _HUG-sec-thermo:
   
Thermal profile options
=========================================================================================================
   
HERCULES can solve for the structure of bodies with defined thermal profiles. The exact thermal profile can be set in a number of ways that we outline below. The key input parameters used in controlling the thermal profile are

``Planet:flag_thermo_profile``
    Array of integers, one for each material, begining from the outside of the planet.
   
      0: Fixed :math:`\rho`-:math:`p` profile as set by the EOS (see :ref:`HUG-sec-EOS_files`)
      
      1: Given function of entropy as a function of integrated mass

``Planet:thermo_profile_files``
   Array of thermal profile files, one for each material begining from the outside of the planet, needed for some thermal profile options.




.. toctree::
   :maxdepth: 2
   :caption: Options

   rhop
   kleine23_MS
   
