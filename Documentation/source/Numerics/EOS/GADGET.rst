.. Overview of p-S GADGET EOS
   
.. _HUG-sec-GADGET-EOS:


Standard GADGET-2 (:math:`p`-:math:`S`)
=========================================================================================================
   
If ``Planet:material_flag_EOS[i]`` is 2, the thermodynamics of material :math:`i` is determined by a standard `GADGET-2 <https://doi.org/10.1063/12.0000946>`_ :math:`p`-:math:`S` EOS table with the location of the table given in the input file as ``Planet:EOS_files_std[i]``. Use of a GADGET EOS must be accompanied by a specified thermal profile (see :ref:`HUG-sec-thermo`).

In order to calculate the density at a given pressure, the function ``EOS::calc_var`` takes another thermodynamic variable (entropy, temperature, etc.) from the thermal profile and interpolates or itteratively solves to find the corresponding density from the table. The exact procedure depends on the thermal profile type specified.
