.. Top-level program flow through the HERCULES executable

.. _HUG-sec-program-flow:

Top-level program flow
=========================================================================================================

This page describes the code-level flow through the HERCULES executable.
It complements the :ref:`numerical algorithm <SecNumAlgo>` page, which describes the physical and numerical method used to find the equilibrium structure.

The top-level routines are deliberately simple roots for the larger workflows.
The ``main`` function handles command-line options and run-mode selection, ``initialisation`` prepares the starting structure, and ``iterate`` advances the structure toward equilibrium.

.. _HUG-fig-program-flow:

.. figure:: ../Figures/HERCULES_program_flow.svg
   :align: center
   :width: 100%

   Top-level control flow through the HERCULES executable.


Executable entry point
---------------------------------------------------------------------------------------------------------

The executable starts in ``main`` in ``hercules.cc``.
The command-line options are read before the parameter file is parsed so that the requested input file and verbosity level are known.
The currently handled command-line options are:

* ``--verbosity``, ``-v``, ``-vv`` and ``-vvv``: set the amount of terminal output.
* ``--input-version`` or ``-iv``: set the input file version.
* ``--input-file`` or ``-if``: set the input file name.

The executable then constructs the main ``planet`` and ``parameters`` objects and calls ``initialisation``.
After initialization, ``main`` dispatches the calculation according to ``Main:flag_run_mode``.


Initialization
---------------------------------------------------------------------------------------------------------

The ``initialisation`` function first calls ``read_input`` to read the parameter file, allocate the main arrays, define the material layers, and read the EOS data.
The starting structure is then selected using ``Initialization:flag_start``.

``Initialization:flag_start = 0`` initializes the structure from concentric spheroids using the parameter file values.
If AM conservation is selected, the starting rotation rate is adjusted so that the initial structure has the requested AM.

``Initialization:flag_start = 2`` also initializes the structure from concentric spheroids using the parameter file geometry. It assigns constant absolute density within each material layer using the requested material masses and initial material volumes.

``Initialization:flag_start = 1`` initializes the structure from a HERCULES binary start file using ``read_binary_structure``.
The start file may use a different number of spheroids in each material and a different number of :math:`\mu` points. When the requested layer counts match in every material, HERCULES retains the start-file radial grid unless ``Initialization:flag_force_relayer`` is 1; otherwise it resamples the radial and shape profiles onto the requested discretization.
The start file supplies the shape, density, pressure, and rotation state of the initial structure; the current input file supplies the run options and material information.

Once the starting structure has been selected, HERCULES recalculates the layer and planet properties needed by the iteration.
This includes the mass, AM, gravitational moments, moments of inertia, and potential at the equator of each spheroid.


Run modes
---------------------------------------------------------------------------------------------------------

The ``Main:flag_run_mode`` option controls how many structures are calculated.

``Main:flag_run_mode = 0``
   Find a single equilibrium structure.
   The executable calls ``iterate`` once and writes the final binary output.

``Main:flag_run_mode = 1``
   Calculate an array of structures with different target AM.
   After each successful structure, the target AM is advanced by ``Main:Xstep`` until ``Main:Xfinal`` is reached.
   If a trial structure fails, the executable restarts from the last successful structure and divides the AM step.

``Main:flag_run_mode = 2``
   Calculate an array of structures with different target mass.
   After each successful structure, the target mass is advanced by ``Main:Xstep`` until ``Main:Xfinal`` is reached.
   If a trial structure fails, the executable restarts from the last successful structure and divides the mass step.

For array calculations, ``Main:Ndiv_Xstep`` limits the number of step divisions.
If ``Iteration:flag_array_toll`` is selected, HERCULES can use looser tolerances for the early array steps and switch to the final tolerances after the first failed trial structure.


Main iteration
---------------------------------------------------------------------------------------------------------

The ``iterate`` function contains the main equilibrium iteration.
For a single-structure run, it first writes the initial structure to a binary output file.
It then repeats the following sequence until the convergence criterion is met or the iteration limit is reached:

#. Calculate the new equipotential surface of each spheroid using the shape iteration.
#. Assign those equipotential surfaces as the new density surfaces.
#. Recalculate the layer and planet properties.
#. Apply the selected mass control routine.
#. Apply the selected AM control routine.
#. Recalculate the convergence criterion and, if requested, write iteration output.

For ``Iteration:flag_Mconc = 1`` or ``Iteration:flag_Mconc = 2``, HERCULES also performs a nested mass/AM control iteration.
In this loop, the pressure and density structure are updated, mass conservation is applied, AM conservation is applied if selected, and the central pressure convergence is checked.


API reference
---------------------------------------------------------------------------------------------------------

.. doxygenfile:: hercules.cc
   :project: hercules
   :sections: func

.. doxygenfunction:: initialisation(planet& p, parameters& params)
   :project: hercules

.. doxygenfunction:: iterate(planet& p, parameters& params)
   :project: hercules
