.. Imposed rho-p function
   

Fixed :math:`\rho`-:math:`p` relation
=========================================================================================================
   
If ``Planet:flag_thermo_profile[i]`` is 0, the thermal state of material :math:`i` is set by the :math:`\rho`-:math:`p` relation given in the EOS file. For this option ``Planet:material_flag_EOS[i]`` must also be set to 0, and the required :math:`\rho`-:math:`p` relation passed to the code in ``Planet:EOS_files_std[i]`` (see :ref:`HUG-sec-EOS_files`).
