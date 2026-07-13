.. Overview of rho-T SESAME EOS
   

Standard SESAME (:math:`\rho`-:math:`T`)
=========================================================================================================

.. Caution::
   WARNING: This option is under development and is not currently fully functional. ``EOS::calc_var`` needs to be updated with different input/output options.
   
If ``Planet:material_flag_EOS[i]`` is 1, the thermodynamics of material :math:`i` is determined by a standard `SESAME <https://www.lanl.gov/org/ddste/aldsc/theoretical/physics-chemistry-materials/sesame-database.php>`_ :math:`\rho`-:math:`T` EOS table with the location of the table given in the input file as ``Planet:EOS_files_std[i]``. Use of a SESAME EOS must be accompanied by a specified thermal profile (see :ref:`HUG-sec-thermo`).
