.. Overview of output format
   

.. _HUG-sec-output:

Output files
=========================================================================================================

.. role:: darkorchid

.. note::

   HERCULES uses a custom binary file to store planetary structures.
   These files are intended to be read with the HERCULES binary readers or
   compatible analysis scripts.

The initial, final, and/or intermediate HERCULES structures can be output as bespoke binary planetary structure files. This file contains metadata about the run and the properties of the body e.g., the position of all the surface points, the thermodynamic properties of all the layers, etc. Each of the class structures in the code (Section :ref:`HUG-sec-structures`) have ``write_binary`` and ``read_binary`` structures which are used to read and write these files.

The structure of the output file changes markedly between v1 (output format 0) and later versions. There is therefore an input parameter, ``Output:flag_output_format``, that determines what format the code should output in. There is a corresponding parameter, ``Initialization:flag_format_start_file``, that can be used to specify the format of a file if the code is starting from a previously calculated structure (i.e., ``Initialization:flag_start`` is 1), but this is identified automatically from output format 1 onwards. Both default to the most recent output format.

Output file names
---------------------------------------------------------------------------------------------------------

There are a number of options for how the filenames of output files are constructed, and it is straightforward to add more conventions to the ``read_input`` function in ``io_routines.cc``.

   0: The file name is taken as that given in the parameter file as ``Output:run_name_base``.

   1: The file name includes the key parameters of the run as follows

      :darkorchid:`run_name_base` _L :math:`{\color[rgb]{0.598, 0.195, 0.776}L_{\rm tot}^{\rm tar}}` _N :math:`{\color[rgb]{0.598, 0.195, 0.776} N_{\rm lay}}` _Nm :math:`{\color[rgb]{0.598, 0.195, 0.776}N_{\mu}}` _k :math:`{\color[rgb]{0.598, 0.195, 0.776}k_{\rm max}}` _f :math:`{\color[rgb]{0.598, 0.195, 0.776}\mathcal{F}_{\rm start} \mathcal{F}_{\rm Mconc} \mathcal{F}_{\rm Lconc}}` _p :math:`{\color[rgb]{0.598, 0.195, 0.776}p {\rm [bar]}}` _l :math:`{\color[rgb]{0.598, 0.195, 0.776}\Omega_0}` _ :math:`{\color[rgb]{0.598, 0.195, 0.776}\Omega_1}` _ :math:`{\color[rgb]{0.598, 0.195, 0.776}\Omega_2}`

      where the :darkorchid:`purple items` are obtained from the parameters of the run.

In all cases the iteration number, or ``final`` for the converged structure, is appended to the file name. When calculating mass of AM arrays (Section :ref:`HUG-sec-mode`), the mass of AM is additionally appended.

The output files are written to a directory ``Output`` in the run directory or in a directory specified in the parameter file as ``Output:output_dir``. The output directory must be created before running the code.

Reading/writing HERCULES binary
---------------------------------------------------------------------------------------------------------

HERCULES binary structure files contain the parameters of the run followed by the planet structure. The planet structure then contains the layer, material, and thermal profile data needed to restart a calculation or analyse the final state. The routines below are the top-level read/write functions for these files; they call the binary read/write functions attached to the relevant class structures.

The legacy v1-compatible format, format 0, does not store the file-format flag at the start of the file and must therefore be identified by the caller. Later formats write the file-format flag as the first item in the file, allowing ``read_binary_structure`` to check and use the stored format.

Extra thermodynamic variables requested through ``params.thermo_var_output`` are included in later-format files and should be read with matching HERCULES readers.

.. doxygenfunction:: write_binary_structure(planet& p, parameters& params, std::string fileID, int flag_file_format, bool flag_final_EOS)
   :project: hercules

.. doxygenfunction:: read_binary_structure(planet& p, parameters& params, std::string file_name, int flag_file_format)
   :project: hercules
