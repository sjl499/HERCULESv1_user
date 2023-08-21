.. Overview of the parametes class used in HERCULES



.. _HUG-sec-param_class:

Parameters
=========================================================================================================



.. _HUG-tab-parameters_class:


.. cpp:class:: parameters
	       
   Class to store the parameters for an individual code run. 


   .. cpp:var:: int flag_version

	Version of Hercules used in calculation.

   .. cpp:var:: int flag_subversion

	Subversion of Hercules used in calculation.

   .. cpp:var:: int flag_input_version

	Flag specifying the format of the input file used.

   .. cpp:var:: std::string input_file

	Name of input file for simulation run.

   .. cpp:var:: int flag_verbosity

	Flag for how verbose the command line output from the code should be (0: silent to 3: full output)

   .. cpp:var:: std::string run_name_base

	Base name for the run_name used in some naming routines.

   .. cpp:var:: int flag_naming

	Flag for the naming routine used for naming output files
   
   .. cpp:var:: std::string run_name

	Name of the code run (in v1 limited to 80 characters)

   .. cpp:var:: int flag_output_format

	The format of the output file(s) produced by the code

   .. cpp:var:: std::string output_dir

	Directory to put output files
   
   .. cpp:var:: int nint_max

	Maximum number of iterations for the main iteration and mass/AM control iteration.

	Symbol in theory: :math:`n_{\rm int}`                  
   
   .. cpp:var:: double toll

	Desired value of the convergence criterion for both the main iteration and the mass and AM iteration.

	Symbol in theory: :math:`\chi_{\rm toll}`              

   .. cpp:var:: int xi_nint_max

	Maximum number of iterations for shape iteration.

	Symbol in theory: :math:`n_{\rm int}^{\xi}`           
   
   .. cpp:var:: double xi_toll

	Desired value of convergence criterion for the shape iteration.

	Symbol in theory: :math:`\chi_{\rm toll}^{\xi}`        
   
   .. cpp:var:: double dxi

	:math:`\xi` step used to calculate the :math:`\mathrm{d}U/\mathrm{d}\xi` used in shape iteration.

	Symbol in theory: :math:`\delta \xi`                   
   
   .. cpp:var:: std::string flag_start

	Flag for how to initiate the structure. See Section :ref:`HUG-sec-init`.

	Symbol in theory: :math:`\mathcal{F}_{\rm start}`      

   .. cpp:var:: int flag_format_start_file

	The format of the start file passed to HERCULES
   
   .. cpp:var:: std::string start_file

	File to use in some initialization routines. See Section :ref:`HUG-sec-init`.
   
   .. cpp:var:: int flag_Mconc

	Flag for mass control option. See Section :ref:`HUG-sec-Mconc`.

	Symbol in theory: :math:`\mathcal{F}_{\rm Mconc}`      
   
   .. cpp:var:: int flag_Lconc

	Flag for AM control option. See Section :ref:`HUG-sec-AMconc`.

	Symbol in theory: :math:`\mathcal{F}_{\rm Lconc}`      
   
   .. cpp:var:: int flag_iter_print

	Flag for whether to print an output file on every iteration. See Section :ref:`HUG-sec-output`.

	Symbol in theory: :math:`\mathcal{F}_{\rm print}`      

   .. cpp:var:: int flag_run_mode

	Run mode flag (0: single planet; 1: array of AM, 2: array of mass)

   .. cpp:var:: int Ndiv_Xstep

	Number of times to reduce the step used in calculating an array of AM or mass

   .. cpp:var:: double Xstep

	Initial step sized used in calculating an array of AM or mass

	Symbol in theory: :math:`\Delta X`                     

   .. cpp:var:: double Xfinal

	Final value of AM or mass to calculate in AM or mass array

   .. cpp:var:: int flag_array_toll

	Flag as to use different tollerances (:cpp:var:`parameters::toll_array`, :cpp:var:`parameters::xi_toll_array`) for initial AM or mass array calculations (1) or not (0)

   .. cpp:var:: double toll_array

	Desired value of the convergence criterion when calculating initial AM or mass arrays, for both the main iteration and the mass and AM iteration.

   .. cpp:var:: double xi_toll_array

	Desired value of convergence criterion for the shape iteration when calculating initial AM or mass arrays.
   

   .. cpp:var:: std::vector< std::string > thermo_var_output

	Array of strings (or :code:`None`) giving the thermodynamic variables to be output.
   
   .. cpp:var:: std::vector< double > omega_param

	Depreciated after v1. Parameters for angular velocity profile used in some AM control options. See Section :ref:`HUG-sec-AMconc`.

	Symbol in theory: :math:`\lambda_i`                    

   .. cpp:function:: void write_binary(std::ofstream& file, int flag_file_format)

	Function to write out the parameter class to a binary file. See Section :ref:`HUG-sec-output`.

   .. cpp:function:: void read_binary(std::ifstream& file, int flag_file_format)

	Function to read in a parameter class from a binary file.

