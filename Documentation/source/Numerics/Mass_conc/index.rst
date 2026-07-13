.. Overview of mass conservation options
   
.. _HUG-sec-Mconc:
   
Mass control options
=========================================================================================================
   
HERCULES contains a number of different routines to alter the density of spheroids to control the mass of each material layer. Typically these routines attempt to conserve the mass in each material layer, and are applied in the mass/AM iteration after the shape iteration and are in the ``itterate`` function. The properties of the planet are recalculated after mass control. The parameters that determine the mass conservation options are


``Iteration:flag_Mconc``
    Integer that sets the mass control routine used.
   
      0: Mass is not conserved. The density of each concentric layer is kept constant at the specified reference density ``Planet:ref_rho``.
      
      1: Density scaling. The equitorial radius of each concentric layer is kept constant and the density of each concentric layer is scaled by a constant factor (one for each material) on each itteration to conserve the mass given in ``Planet:Mass``. By using this option the final planetary structure is likely not consistent with the provided EOS.

      2: Radius/volume scaling. The equitorial radius of each concentric layer is scaled by a constant factor (one for each material) on each itteration to conserve the mass given in ``Planet:Mass``. The density of each spheroid is given by the EOS used.

``Planet:ref_rho``
    Float. If ``Iteration:flag_Mconc[i]`` is 0, the density of all layers within a material are kept constant at the value given to this input parameter.
      
``Planet:Mass``
    Array of floats, one for each material begining from the outside of the planet, that dictates the mass of that layer in some mass conservation options. This array also sets the mass of the planet when using some :ref:`initialization <HUG-sec-init>` options, regardless of mass conservation option.


``Iteration:nint_max``
    Integer that sets the maximum number of itterations used in implementing mass conservation options

``Iteration:toll``
    Float that sets the tollerance used in implementing mass conservation options. The exact implementation depends on the mass conservation option.



.. toctree::
   :maxdepth: 2
   :caption: Options
	     
   const_rho
   rho_scal
   rad_scal
