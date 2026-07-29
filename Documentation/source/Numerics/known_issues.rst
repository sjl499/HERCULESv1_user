.. List of known issues with HERCULES
   
.. _HUG-sec-known-issues:


Known issues
=========================================================================================================
   

If you find an error in either the code or this documentation, please report them to `Simon J. Lock <https://sjl499.github.io/>`_ or via the public or development `GitHub repository <https://github.com/sjl499/HERCULESv1_user>`_. 
We are keen to make the code and this manual as understandable and usable as possible so if you are confused about anything please get in touch. An incomplete list of known issues is below


Mass and/or AM not conserved
    Occasionally there is a small difference between the desired mass and/or AM of the body and its actual properties. This is due to the mass and AM iteration exiting after a forced re-scaling of the spheroids in one or more material layers (Section :ref:`HUG-sec-Mconc`). There is currently no flag in the code to stop such behavior. The error is typically small and can be negated by using an initial structure closer to the equilibrium structure.
    
Failure to start with no error flag
   Occasionally the code will begin to run but not get past the initialization steps. This is usually associated with :math:`\mathcal{F}_{\rm start}=1` and occurs if the start file does not exist. Check the given start file location. A similar error is found if the EOS file does not exist.
   
Failure after first few iterations
   This failure is often associated with properties of the planets being returned as ``NAN`` or ``INF``. This error is usually solved by using a different starting structure, closer to the equilibrium structure. The actual cause of this error is not yet known.

Optimisation-sensitive planet-array iteration
   Detailed profiles in AM and mass arrays can vary with compiler and optimisation-level numerical differences, even when the same array sequence, mass conservation, and AM conservation are recovered. This is most apparent near CoRoL, but also occurs in the ``Arrays/AM_arrays`` and ``Arrays/Mass_arrays`` regression calculations. These cases therefore have documented output-comparison exceptions. This should be addressed in a future release by making planet-array iteration less sensitive to numerical differences.

Shape-point iteration limits
   Each per-point shape Newton iteration uses the scaled equipotential residual as its convergence criterion and a second-order finite-difference estimate of the potential derivative. It can still reach ``xi_nint_max`` for difficult structures, for example when the Newton step is poorly conditioned. This is reported at high verbosity, while non-finite residuals and derivatives are fatal. A future release should add a safeguarded step-selection method to improve convergence in these cases.
   
Drift in polar points
   In some cases it has been observed that the surface point that defines the pole can drift away from the rotation axis by about 100 m for Earth-mass bodies. Cause unknown. Error introduced unknown.

   
