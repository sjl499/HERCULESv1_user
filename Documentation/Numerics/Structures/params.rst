.. Overview of the parametes class used in HERCULES



.. _HUG-sec-param_class:

Parameters
=========================================================================================================


The ``parameters`` class is used to store the parameters for an individual code run. 
The variables and functions in the ``parameters`` class are given in Table :ref:`HUG-tab-parameters_class`.

.. Use this for html. May need to use the below for latex
.. _HUG-tab-parameters_class:
.. table:: Parameter class
   :widths: auto


   =============================  =====================  ===================================  =========================================================================================================
   Name                           Type                   Symbol                               Description                                                                                             
   =============================  =====================  ===================================  =========================================================================================================
                            Variables
   ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   ``flag_version``               **int**                                                       Version of Hercules used in calculation.

   ``flag_subversion``            **int**                                                       Subversion of Hercules used in calculation.

   ``flag_input_version``         **int**                                                       Flag specifying the format of the input file used.

   ``input_file``                 **str**                                                       Name of input file for simulation run.

   ``flag_verbosity``             **int**                                                       Flag for how verbose the command line output from the code should be (0: silent to 3: full output)

   ``run_name_base``              **str**                                                       Base name for the run_name used in some naming routines.

   ``flag_naming``                **str**                                                       Flag for the naming routine used for naming output files
   
   ``run_name``                   **str**                                                       Name of the code run (in v1 limited to 80 characters)

   ``flag_output_format``         **int**                                                       The format of the output file(s) produced by the code

   ``output_dir``                 **str**                                                       Directory to put output files
   
   ``nint_max``                   **int**                  :math:`n_{\rm int}`                  Maximum number of iterations for the main iteration and mass/AM control iteration.
   
   ``toll``                       **double**               :math:`\chi_{\rm toll}`              Desired value of the convergence criterion for both the main iteration and the mass and AM iteration.

   ``xi_nint_max``                **int**                  :math:`n_{\rm int}^{\xi}`            Maximum number of iterations for shape iteration.
   
   ``xi_toll``                    **double**               :math:`\chi_{\rm toll}^{\xi}`        Desired value of convergence criterion for the shape iteration.
   
   ``dxi``                        **double**               :math:`\delta \xi`                   :math:`\xi` step used to calculate the :math:`\mathrm{d}U/\mathrm{d}\xi` used in shape iteration.
   
   ``flag_start``                 **int**                  :math:`\mathcal{F}_{\rm start}`      Flag for how to initiate the structure. See Section :ref:`HUG-sec-init`.

   ``flag_format_start_file``     **int**                                                       The format of the start file passed to HERCULES
   
   ``start_file``                 **str**                                                       File to use in some initialization routines. See Section :ref:`HUG-sec-init`.
   
   ``flag_Mconc``                 **int**                  :math:`\mathcal{F}_{\rm Mconc}`      Flag for mass control option. See Section :ref:`HUG-sec-Mconc`.
   
   ``flag_Lconc``                 **int**                  :math:`\mathcal{F}_{\rm Lconc}`      Flag for AM control option. See Section :ref:`HUG-sec-AMconc`.
   
   ``flag_iter_print``            **int**                  :math:`\mathcal{F}_{\rm print}`      Flag for whether to print an output file on every iteration. See Section :ref:`HUG-sec-output`.

   ``flag_run_mode``              **int**                                                       Run mode flag (0: single planet; 1: array of AM, 2: array of mass)

   ``Ndiv_Xstep``                 **int**                                                       Number of times to reduce the step used in calculating an array of AM or mass

   ``Xstep``                      **double**               :math:`\Delta X`                     Initial step sized used in calculating an array of AM or mass

   ``Xfinal``                     **double**                                                    Final value of AM or mass to calculate in AM or mass array

   ``flag_array_toll``            **int**                                                       Flag as to use different tollerances (``toll_array``, ``xi_toll_array``) for initial AM or mass array calculations (1) or not (0)

   ``toll_array``                 **double**                                                    Desired value of the convergence criterion when calculating initial AM or mass arrays, for both the main iteration and the mass and AM iteration.

   ``xi_toll``                    **double**                                                    Desired value of convergence criterion for the shape iteration when calculating initial AM or mass arrays.
   
   
                              Vectors
   ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``thermo_var_output``          **vector<str>**                                               Array of strings (or ``None``) giving the thermodynamic variables to be output.
   
   ``omega_param``                **vector<double>**       :math:`\lambda_i`                    Depreciated after v1. Parameters for angular velocity profile used in some AM control options. See Section :ref:`HUG-sec-AMconc`.

   
                              Functions
   ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

   ``write_binary``               **void**                                                      Function to write out the parameter class to a binary file. See Section :ref:`HUG-sec-output`.

   ``read_binary``                **void**                                                      Function to read in a parameter class from a binary file.


   =============================  =====================  ===================================  =========================================================================================================


..
    .. tabularcolumns:: p{1cm} p{1cm} p{2cm}

			.. _HUG-tab-parameters_class:
			.. csv-table:: Lorem Ipsum
				       :file: ../../Tables/params.csv
					      :header-rows: 1
							    :class: longtable
