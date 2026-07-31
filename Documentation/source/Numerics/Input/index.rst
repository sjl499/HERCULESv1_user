.. Overivew of the input file for HERCULES (v1.1 and later)

.. _HUG-sec-input:

Parameter file
=========================================================================================================

The main parameter file for HERCULES is in a modified `YAML <https://yaml.org/>`_ format, as used in the `SWIFT <https://swift.dur.ac.uk/>`_ smoothed particle hydrodynamics code :cite:`Schaller2018`. We have adapted some modules from SWIFT for reading the parameter file, as permitted under the `LGPL version 3 <https://www.gnu.org/licenses/lgpl-3.0-standalone.html>`_ license. The input parameters are divided into sections with each option listed in an indented column, followed by a colon and the value of that parameter. For example, the input parameters ``Nlegs`` and ``leg_length`` in section ``Legs`` would be given as:

.. code:: yaml
	  
   Legs:
      Nlegs:          3
      leg_length:    [3.6, 5.2, 1.0]


   

.. Use this for html. May need to use the below for latex
.. _HUG-tab-input:
.. table:: HERCULES input file
   :widths: auto

   =============================  ===================================  =========================================================================================================
   Input parameter                Symbol (if applicable)               Description
   =============================  ===================================  =========================================================================================================
   Main:
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``flag_version``                                                    Version of HERCULES to use. Defaults to most recent stable version.
   ``flag_subversion``                                                 Subversion of HERCULES to use.
   ``flag_run_mode``                                                   Flag to determine whether to calculate a single structure, multiple planets etc. (Section :ref:`HUG-sec-mode`).
   
   Initialization:
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``flag_start``                 :math:`\mathcal{F}_{\rm start}`      Start flag (see Section :ref:`HUG-sec-init`). 
   ``flag_force_relayer``                                              Force equally spaced radial relayering of a start file, even with matching layer counts (Section :ref:`HUG-sec-init`).
   ``start_file``                                                      HERCULES structure file to use to initialize the structure if ``flag_start`` is 1. Unused otherwise.
   ``flag_format_start_file``                                          If using a start file, what format is that HERCULES output file in (Section :ref:`HUG-sec-output`).
   ``aspect_init``                :math:`\mathcal{A}`                  The initial aspect ratio used for ``flag_start`` 0 and 2 (Section :ref:`HUG-sec-init`).
   ``material_amax_init``         :math:`a_{\rm mat}`                  The outer equatorial radii of each material layer used for ``flag_start`` 0 and 2 (Section :ref:`HUG-sec-init`). Units [m].
   
   Output:
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``run_name_base``                                                   Root of the run name. All output files are labelled with this run name and (optionally) a string describing the parameters of the run (Section :ref:`HUG-sec-output`).
   ``flag_naming``                                                     Flag for how to name the output files (Section :ref:`HUG-sec-output`).
   ``flag_output_format``                                              Flag that specifies the format of the output files (Section :ref:`HUG-sec-output`).
   ``output_dir``                                                      Output directory.
   ``flag_iter_print``            :math:`\mathcal{F}_{\rm print}`      Flag as to whether to print the structure of the body at the end of each main iteration (Section :ref:`HUG-sec-output`).
   ``thermo_var_output``                                               Array of additional thermodynamic variables to include in output files.
   
   
   Iteration:
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``nint_max``                   :math:`n_{\rm int}`                  Maximum number of iterations for both the main iteration and the mass and AM iteration. 
   ``toll``                       :math:`\chi_{\rm toll}`              Desired value of the convergence criterion for both the main iteration and the mass and AM iteration. 
   ``xi_nint_max``                :math:`n_{\rm int}^{\xi}`            Maximum number of iterations allowed for each point in the shape iteration. 
   ``xi_toll``                    :math:`\chi_{\rm toll}^{\xi}`        Scaled update tolerance used to diagnose a stalled shape iteration and the default for ``xi_residual_toll``.
   ``xi_residual_toll``           :math:`\chi_{\rm toll}^{X}`           Desired scaled equipotential residual for shape-iteration convergence. Defaults to ``xi_toll``.
   ``dxi``                        :math:`\delta\xi`                    Step size for calculation of the potential gradient in the shape iteration (Section :ref:`HUG-sec-shape`).
   ``flag_Mconc``                 :math:`\mathcal{F}_{\rm Mconc}`      Mass control flag (see Section :ref:`HUG-sec-Mconc`). 
   ``flag_Lconc``                 :math:`\mathcal{F}_{\rm Lconc}`      AM control flag (see Section :ref:`HUG-sec-AMconc`). 
   ``omega_param``                :math:`\Omega_i`                     Deprecated. Array of parameters used to set the angular velocity profile.
   
   
   Planet:
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``Nlayers``                    :math:`N_{\rm lay}`                  Total number of layers/spheroids. 
   ``Nmaterial``                  :math:`N_{\rm mat}`                  Number of material layers. 
   ``Nmaterial_lay``              :math:`N_{\rm lay}^{\rm mat}`        Array of the number of layers in each material layer. Values are given with the upper most material layer first.
   ``material_flag_EOS``                                               Flags for the type of EOS for each material. Flags are given with the upper most material layer first.
   ``EOS_files_std``                                                   An array of the standard EOS files to be read in for each material (Section :ref:`HUG-sec-EOS_files`). Upper most material layer first.
   ``EOS_files_ext``                                                   An array of the extended EOS files that are required for some EOS (Section :ref:`HUG-sec-EOS_files`). Upper most material layer first.
   ``flag_thermo_profile``                                             Array of flags for which thermal profile options to use for each material, upper most material first (Section :ref:`HUG-sec-thermo`).
   ``thermo_profile_files``                                            Array of files needed for some thermal profile options (Section :ref:`HUG-sec-thermo`).
   ``Mass``                       :math:`M_{\rm tar}^i`                An array of the desired masses for each material layer, used in many mass control options (Section :ref:`HUG-sec-Mconc`). Units [kg]. 
   ``ref_rho``                    :math:`\rho_{\rm ref}`               The reference density for the structure, used in some mass control options (Section :ref:`HUG-sec-Mconc`). Units [kg m :math:`^{-3}`]. 
   ``kmax``                       :math:`k_{\rm max}`                  The maximum :math:`k` to use in calculating the structure. This corresponds to a maximum spherical harmonic degree of :math:`2k_{\rm max}`. 
   ``Nmu``                        :math:`N_{\mu}`                      The number of :math:`\mu` points to describe each surface. 
   ``omega_rot``                  :math:`\omega_{\rm rot}`             The corotating angular velocity of the planet, used to set the rotation rate in some AM control options (Section :ref:`HUG-sec-AMconc`). Units [rad s :math:`^{-1}`].
   ``Ltot``                       :math:`L_{\rm tot}`                  Total desired AM of the planet used in some AM control options (Section :ref:`HUG-sec-AMconc`). Units [kg m :math:`^2` s :math:`^{-1}`]. 
   ``pmin``                       :math:`p_{\rm min}`                  Pressure at the outside of the outermost surface of the structure. Units [Pa].
   
   
   Planet_array_calc:
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``Xfinal``                                                          Final AM or mass if calculating an array of planets (Section :ref:`HUG-sec-mode`)
   ``Xstep``                      :math:`\Delta X`                     AM or mass step for calculating arrays of planets (Section :ref:`HUG-sec-mode`).
   ``Ndiv_Xstep``                                                      Number of times step can be divided when calculating planet arrays (Section :ref:`HUG-sec-mode`).
   ``flag_array_toll``                                                 Flag for whether to use a different initial tolerance for planet arrays before step division (Section :ref:`HUG-sec-mode`).
   ``toll_array``                                                      Tolerance for main and mass/AM iterations (Section :ref:`SecNumAlgo`) to use when calculating planet arrays until step division begins (Section :ref:`HUG-sec-mode`).
    ``xi_toll_array``                                                  Tolerance for shape iteration (Section :ref:`SecNumAlgo`) to use when calculating planet arrays until step division begins (Section :ref:`HUG-sec-mode`).

   
   =============================  ===================================  =========================================================================================================


Reading the parameter file
---------------------------------------------------------------------------------------------------------

The ``read_input`` routine reads the parameter file named by ``parameters::input_file`` and populates the main ``parameters`` and ``planet`` structures. The selected input format is controlled by ``parameters::flag_input_version``; the current default is the modified YAML format described above, while the legacy v1 format is retained for older input files.

In addition to reading the scalar and array input parameters, ``read_input`` reads the EOS files and thermal profile files needed by the material layers, constructs ``parameters::run_name`` from the selected naming option, checks basic consistency conditions, and allocates the main planet and layer arrays.

.. doxygenfunction:: read_input(planet& p, parameters& param)
   :project: hercules


.. toctree::
   :maxdepth: 2
   :caption: Deprecated input format
	     
   v1_input
