.. No mass conservation option when spheroids are kept the same density
   

Constant density spheroids
=========================================================================================================
   
If ``Iteration:flag_Mconc`` is 0, the density of each concentric layer is set to be the same density, given to the code as ``Planet:ref_rho``, on every iteration.

After the final shape iteration, HERCULES recalculates the pressure profile, core potential, and core pressure from the converged shape before writing the final structure. The prescribed layer densities are not changed.

.. Note::
   Using this option overalls all EOS or thermal profile options and the only compatible AM conservation option is an imposed, constant rotation rate: AM control routine option ``flag_AMconc`` :math:`=0` (:ref:`HUG-sec-AMconc`). This routine does not conserve the mass of the body or of material layers.
