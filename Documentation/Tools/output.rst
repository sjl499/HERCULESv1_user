.. Overview of output format
   

.. _HUG-sec-output:

Output files
=========================================================================================================

.. role:: darkorchid

The intial, final, and/or intermediate HERCULES structures can be output as bespoke binary planetary structure files. This file contains metadata about the run and the properties of the body e.g., the position of all the surface points, the thermodynamic properties of all the layers, etc. Each of the class structures in the code (Section :ref:`HUG-sec-structures`) have ``write_binary`` and ``read_binary`` structures which are used to read and write these file.

The structure of the output file changes markedly between v1 (output format 0) and later versions. There is therefore an input parameter, ``Output:flag_output_format``, that determines what format the code should output in. There is a corresponding parameter, ``Initialization:flag_format_start_file``, that can be used to specify the format of a file if the code is starting from a previously calculated structure (i.e., ``Initialization:flag_start`` is 1), but this is identified automatically from output format 1 onwards. Both default to the most recent output format.

There are a number of options for how the filenames of output files are constructed, and it is straightforward to add more conventions to the ``read_input`` function in ``io_routines.cc``. 

   0: The file name is taken as that given in the parameter file as ``Output:run_name_base``. 
   
   1: The file name includes the key parameters of the run as follows :math:`{\color[rgb]{0.598, 0.195, 0.776}L_{\rm tot}}`. :darkorchid:`fish`
   
      :darkorchid:`run_name_base` _L :math:`{\color[rgb]{0.598, 0.195, 0.776}L_{\rm tot}^{\rm tar}}` _N :math:`{\color[rgb]{0.598, 0.195, 0.776} N_{\rm lay}}` _Nm :math:`{\color[rgb]{0.598, 0.195, 0.776}N_{\mu}}` _k :math:`{\color[rgb]{0.598, 0.195, 0.776}k_{\rm max}}` _f :math:`{\color[rgb]{0.598, 0.195, 0.776}\mathcal{F}_{\rm start} \mathcal{F}_{\rm Mconc} \mathcal{F}_{\rm Lconc}}` _p :math:`{\color[rgb]{0.598, 0.195, 0.776}p {\rm [bar]}}` _l :math:`{\color[rgb]{0.598, 0.195, 0.776}\Omega_0}` _ :math:`{\color[rgb]{0.598, 0.195, 0.776}\Omega_1}` _ :math:`{\color[rgb]{0.598, 0.195, 0.776}\Omega_2}`

      where the :darkorchid:`purple items` are obtained from the parameters of the run.

In all cases the itteration number, or ``final`` for the converged structure, is appended to the file name. When calculating mass of AM arrays (Section :ref:`HUG-sec-mode`), the mass of AM is additionally appended.

The output files are written to a directory ``Output`` in the run directory or in a directory specified in the parameter file as ``Output:output_dir``. The output directory must be created before running the code.
