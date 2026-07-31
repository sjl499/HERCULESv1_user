.. Overivew of the different initialization routines

.. _HUG-sec-init:

Initialization
=========================================================================================================
   
HERCULES provides three initialization modes: equal-density spheroids, constant absolute density within each material layer, or a HERCULES binary output file. The initialization routine is controlled by a number of input variables.

``Initialization:flag_start``
    Integer that sets the mode of initialization.

        0: Equal-density spheroids. This routine initializes a planet by setting the density increment of each spheroid to the same value within a material, as set by the need for mass conservation.

        1: Initialization from a start file. This routine takes an initial guess to the planet from a previous HERCULES output file.

        2: Constant material density. This routine assigns a constant absolute (real) density within each material layer from the requested material masses and the initial material volumes. It requires ``Iteration:flag_Mconc`` to be 1 or 2.

``Initialization:flag_force_relayer``
    Integer used only with ``Initialization:flag_start = 1``. A value of 0 (the default) retains the radial grid from the start file when every material has the requested number of spheroids. A value of 1 forces HERCULES to place equally spaced equatorial radii within every material, even when the layer counts already match.


``Initialization:aspect_init``
    Float. If ``Initialization:flag_start`` is 0 or 2, the initial aspect ratio assumed for all concentric layers in the body when constructing the initial guess at the planetary structure.

``Initialization:material_amax_init``
    Array of floats. If ``Initialization:flag_start`` is 0 or 2, the initial outer equatorial radius of each of the material layers in the planet, starting from the surface inwards.

``Initialization:flag_format_start_file``
    Integer. If ``Initialization:flag_start`` is 1, this gives the format of the HERCULES output file that is being passed as the initialization file. The format of output files in a format newer than version 1 is determined automatically.



.. toctree::
   :maxdepth: 2
   :caption: Initialization options
	     
   spheroids
   input_file
