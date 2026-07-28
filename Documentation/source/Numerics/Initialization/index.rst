.. Overivew of the different initialization routines

.. _HUG-sec-init:

Initialization
=========================================================================================================
   
HERCULES allows for two different ways of initializing a structure, either assuming a constant density for all spheroids or from a HERCULES binary output file. The initialization routine is controlled by a number of input variables

``Initialization:flag_start``
    Integer that sets the mode of initialization.

        0: Constant density spheroids. This routine initializes a planet by setting the density of each spheroid to the same value, as set by the need for mass conservation.

	1: Initialization from a start file. This routine takes an initial guess to the planet from a previous HERCULES output file.


``Initialization:aspect_init``
    Float. If ``Initialization:flag_start`` is 0, the initial aspect ratio assumed for all concentric layers in the body when constructing the initial guess at the planetary structure. 

``Initialization:material_amax_init``
    Array of floats. If ``Initialization:flag_start`` is 0, the initial outer equatorial radius of each of the material layers in the planet, starting from the surface inwards.

``Initialization:flag_format_start_file``
    Integer. If ``Initialization:flag_start`` is 1, this gives the format of the HERCULES output file that is being passed as the initialization file. The format of output files in a format newer than version 1 is determined automatically.



.. toctree::
   :maxdepth: 2
   :caption: Initialization options
	     
   spheroids
   input_file
