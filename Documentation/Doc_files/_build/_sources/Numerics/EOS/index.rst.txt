.. Outline of available equation of state options
   
.. _HUG-sec-EOS:
   
Equations of state (EOS)
=========================================================================================================

In HERCULES, there are options to treat the concentric layers as being made of a real material with a defined EOS. 
Generally this is done in the mass control routines that change the density of a layer depending on the pressure and material within that layer (see Section~\ref{HUG:sec:Mconc}). The EOS to be used is controlled by the following input parameters

``Planet:material_flag_EOS``
   Array of integers, one for each material, begining from the outside of the planet.
   
      0: Fixed :math:`\rho`-:math:`p` profile
      
      1: SESAME format :math:`\rho`-:math:`T` tabulated EOS
      
      2: GADGET format :math:`p`-:math:`S` tabulated EOS
      
      3: :math:`\rho`-:math:`T` tabulated EOS in the format of :cite:t:`Senft2008`

``Planet:EOS_files_std``
   Array of EOS files, one for each material begining from the outside of the planet.

``Planet:EOS_files_ext``
   Array of additional EOS files used for some EOS options, one for each material begining from the outside of the planet.

In the following sections we outline how the pressure of a given layer is calculated from the equatorial potential and density, and then describe the structure of the EOSs that HERCULES can use.


.. toctree::
   :maxdepth: 2
   :caption: EOS options

   pcalc
   rhop
   SESAME
   GADGET
   SS08
