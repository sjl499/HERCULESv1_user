//SJL: 10/15
/**
 * \file parameters_class.h
 * \brief Class structure for the parameters for the HERCULES code.
 */

#ifndef PARAMETERS_H
#define PARAMETERS_H

/**
 * \brief Class to store the parameters for an individual code run.
 */
class parameters
{
 public:
  /**
   * \var int parameters::flag_version
   * \rst
   * Version of Hercules used in calculation.
   * \endrst
   */
  /**
   * \var int parameters::flag_subversion
   * \rst
   * Subversion of Hercules used in calculation.
   * \endrst
   */
  //Version of HERCULES
  int flag_version=1;
  int flag_subversion=0;

  /**
   * \var int parameters::flag_input_version
   * \rst
   * Flag specifying the format of the input file used.
   * \endrst
   */
  /**
   * \var std::string parameters::input_file
   * \rst
   * Name of input file for simulation run.
   * \endrst
   */
  //Version of input file
  int flag_input_version=2;
  std::string input_file="HERCULES_input.yml";

  /**
   * \var int parameters::flag_verbosity
   * \rst
   * Flag for how verbose the command line output from the code should be (0: silent to 3: full output)
   * \endrst
   */
  //How much runtime information to print out
  int flag_verbosity=0;

  /**
   * \var std::string parameters::run_name_base
   * \rst
   * Base name for the run_name used in some naming routines.
   * \endrst
   */
  /**
   * \var int parameters::flag_naming
   * \rst
   * Flag for the naming routine used for naming output files
   * \endrst
   */
  /**
   * \var std::string parameters::run_name
   * \rst
   * Name of the code run (in v1 limited to 80 characters)
   * \endrst
   */
  //run name and run nameing flag for output file
  std::string run_name_base;
  int flag_naming=1;
  std::string run_name="";

  /**
   * \var int parameters::flag_output_format
   * \rst
   * The format of the output file(s) produced by the code
   * \endrst
   */
  /**
   * \var std::vector< std::string > parameters::thermo_var_output
   * \rst
   * Array of strings (or ``None``) giving the thermodynamic variables to be output.
   * \endrst
   */
  //format used for output
  int flag_output_format=1;
  std::vector<std::string> thermo_var_output;

  /**
   * \var std::string parameters::output_dir
   * \rst
   * Directory to put output files
   * \endrst
   */
  //Output directory
  std::string output_dir="Output/";

  /**
   * \var int parameters::nint_max
   * \rst
   * Maximum number of iterations for the main iteration and mass/AM control iteration.
   *
   * Symbol in theory: :math:`n_{\rm int}`
   * \endrst
   */
  //max iterations of whole model iteration
  int nint_max;

  /**
   * \var double parameters::toll
   * \rst
   * Desired value of the convergence criterion for both the main iteration and the mass and AM iteration.
   *
   * Symbol in theory: :math:`\chi_{\rm toll}`
   * \endrst
   */
  //tolerance for whole model iteration
  double toll;

  /**
   * \var int parameters::xi_nint_max
   * \rst
   * Maximum number of iterations for shape iteration.
   *
   * Symbol in theory: :math:`n_{\rm int}^{\xi}`
   * \endrst
   */
  //Max number of iterations for each xi point
  int xi_nint_max;

  /**
   * \var double parameters::xi_toll
   * \rst
   * Scaled update tolerance used to identify a stalled shape iteration. It is
   * also the default value of :cpp:var:`parameters::xi_residual_toll` when no
   * residual tolerance is given in the input file.
   *
   * Symbol in theory: :math:`\chi_{\rm toll}^{\xi}`
   * \endrst
   */
  //tolerance for a stalled xi update and default residual tolerance
  double xi_toll;

  /**
   * \var double parameters::xi_residual_toll
   * \rst
   * Desired scaled equipotential residual for the shape iteration.
   * \endrst
   */
  //tolerance as to when the equipotential residual has converged
  double xi_residual_toll=1E-12;

  /**
   * \var double parameters::dxi
   * \rst
   * :math:`\xi` step used to calculate the :math:`\mathrm{d}U/\mathrm{d}\xi` used in shape iteration.
   *
   * Symbol in theory: :math:`\delta \xi`
   * \endrst
   */
  //Initial stepsize for dQdxi
  double dxi;

  /**
   * \var int parameters::flag_start
   * \rst
   * Flag for how to initiate the structure: 0 for equal-density spheroids, 1
   * for a HERCULES start file, or 2 for constant real density within each
   * material layer. See Section :ref:`HUG-sec-init`.
   *
   * Symbol in theory: :math:`\mathcal{F}_{\rm start}`
   * \endrst
   */
  /**
   * \var int parameters::flag_format_start_file
   * \rst
   * The format of the start file passed to HERCULES
   * \endrst
   */
  /**
   * \var int parameters::flag_force_relayer
   * \rst
   * Flag to force radial relayering of a restart structure even when every
   * material has the requested number of spheroids. See Section
   * :ref:`HUG-sec-init`.
   * \endrst
   */
  //flags for different parts of the code
  int flag_start=0, flag_format_start_file=1;
  int flag_force_relayer=0;

  /**
   * \var std::string parameters::start_file
   * \rst
   * File to use in some initialization routines. See Section :ref:`HUG-sec-init`.
   * \endrst
   */
  std::string start_file="";

  /**
   * \var int parameters::flag_Mconc
   * \rst
   * Flag for mass control option. See Section :ref:`HUG-sec-Mconc`.
   *
   * Symbol in theory: :math:`\mathcal{F}_{\rm Mconc}`
   * \endrst
   */
  /**
   * \var int parameters::flag_Lconc
   * \rst
   * Flag for AM control option. See Section :ref:`HUG-sec-AMconc`.
   *
   * Symbol in theory: :math:`\mathcal{F}_{\rm Lconc}`
   * \endrst
   */
  /**
   * \var int parameters::flag_iter_print
   * \rst
   * Flag for whether to print an output file on every iteration. See Section :ref:`HUG-sec-output`.
   *
   * Symbol in theory: :math:`\mathcal{F}_{\rm print}`
   * \endrst
   */
  int flag_Mconc, flag_Lconc, flag_iter_print;

  // std::vector<int> flag_thermo_profile;
  // std::vector<std::string> thermo_profile_files;

  /**
   * \var int parameters::flag_run_mode
   * \rst
   * Run mode flag (0: single planet; 1: array of AM, 2: array of mass)
   * \endrst
   */
  //Run mode flag (0: single planet; 1: Increasing AM, 2: Increasing mass)
  int flag_run_mode=0;

  /**
   * \var int parameters::Ndiv_Xstep
   * \rst
   * Number of times to reduce the step used in calculating an array of AM or mass
   * \endrst
   */
  int Ndiv_Xstep;

  /**
   * \var double parameters::Xstep
   * \rst
   * Initial step sized used in calculating an array of AM or mass
   *
   * Symbol in theory: :math:`\Delta X`
   * \endrst
   */
  /**
   * \var double parameters::Xfinal
   * \rst
   * Final value of AM or mass to calculate in AM or mass array
   * \endrst
   */
  double Xstep, Xfinal;

  /**
   * \var int parameters::flag_array_toll
   * \rst
   * Flag as to use different tolerances (:cpp:var:`parameters::toll_array`, :cpp:var:`parameters::xi_toll_array`) for initial AM or mass array calculations (1) or not (0)
   * \endrst
   */
  int flag_array_toll=0; //whether to use a different tolerance for array before the step size is decreased

  /**
   * \var double parameters::toll_array
   * \rst
   * Desired value of the convergence criterion when calculating initial AM or mass arrays, for both the main iteration and the mass and AM iteration.
   * \endrst
   */
  /**
   * \var double parameters::xi_toll_array
   * \rst
   * Desired value of convergence criterion for the shape iteration when calculating initial AM or mass arrays.
   * \endrst
   */
  double toll_array, xi_toll_array; //tolerance for array calculation before step size is decreased

  /**
   * \var std::vector< double > parameters::omega_param
   * \rst
   * Deprecated after v1. Parameters for angular velocity profile used in some AM control options. See Section :ref:`HUG-sec-AMconc`.
   *
   * Symbol in theory: :math:`\lambda_i`
   * \endrst
   */
  //Rotational profile properties
  std::vector<double> omega_param;

  /**
   * \brief Function to write out the parameter class to a binary file.
   *
   * \param[in,out] file Binary output stream to write to. The stream should
   * already be open in binary mode and positioned where the parameter block
   * should begin.
   * \param[in] flag_file_format Flag for which binary structure file format to write.
   * Supported values are 1 for the current HERCULES format, and 0 only for the
   * legacy v1-compatible format.
   * \rst
   * .. raw:: html
   *
   *    <div style="height: 1.0em;"></div>
   *
   * This value normally follows ``Output:flag_output_format``. See Section
   * :ref:`HUG-sec-output`.
   * \endrst
   */
  //functions
  void write_binary(std::ofstream& file, int flag_file_format);

  /**
   * \brief Function to read in a parameter class from a binary file.
   *
   * \param[in,out] file Binary input stream to read from. The stream should
   * already be open in binary mode and positioned at the start of the parameter
   * block.
   * \param[in] flag_file_format Flag for which binary structure file format to read.
   * Supported values are 1 for the current HERCULES format, and 0 only for the
   * legacy v1-compatible format.
   * \rst
   * .. raw:: html
   *
   *    <div style="height: 1.0em;"></div>
   *
   * When reading a full structure file, ``read_binary_structure`` detects the
   * stored format automatically for format 1 and later. The
   * ``Initialization:flag_format_start_file`` input parameter is only needed
   * for legacy format 0 files. See Section :ref:`HUG-sec-output`.
   * \endrst
   */
  void read_binary(std::ifstream& file, int flag_file_format);

  
  //parameters();
  //~parameters();

};


#endif
