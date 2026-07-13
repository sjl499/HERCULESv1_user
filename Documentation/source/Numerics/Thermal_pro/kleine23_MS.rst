.. Imposed S-mass fraction profiles from Kleine & Lock (20XX)
   

Mass - entropy relation
=========================================================================================================
   

If ``Planet:flag_thermo_profile[i]`` is 1, the thermal profile of material :math:`i` is controlled by a relationship between entropy and the cumulative mass given in the file ``Planet:thermo_profile_files[i]``. This routine was developed for CITE, and, in effect, allows for isentropic itteration of a complex planetary structure to find equilibrium. The given :math:`M_{\rm int}`-:math:`S` profile is interpolated to find the entropy of each concentric layer given the integrated mass up to that layer. The specified :math:`p`-:math:`S` EOS (see :ref:`HUG-sec-GADGET-EOS`) is then used to determine the density for that entropy and the average pressure in the layer.
