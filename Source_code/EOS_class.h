//SJL: 10/15
/**
 * \file EOS_class.h
 * \brief Class structure for an EOS/material for the HERCULES code.
 */

#ifndef EOS_H
#define EOS_H

/**
 * \brief Exception raised when an EOS interpolation request is invalid or ambiguous.
 */
class EOS_bounds_error : public std::domain_error
{
public:
  /**
   * \brief Construct an EOS bounds error with a description of the invalid request.
   *
   * \param message Description of the invalid interpolation request.
   */
  explicit EOS_bounds_error(const std::string& message)
    : std::domain_error(message) {}
};

/**
 * \brief Class to store the information needed for a material EOS in HERCULES.
 *
 * \rst
 * The ``EOS`` class stores the input file names, format flags, tabulated EOS
 * arrays, and interpolation routines used to calculate thermodynamic variables
 * for a material layer.
 * \endrst
 */
class EOS
{
public:
  /**
   * \var std::string EOS::std_fname
   * \rst
   * Name and location of EOS file used. If more than one SESAME file is
   * provided, this is the standard-format file.
   * \endrst
   */
  std::string std_fname;
  /**
   * \var std::string EOS::ext_fname
   * \rst
   * Name and location of an extended output SESAME or GADGET EOS file if needed.
   * \endrst
   */
  std::string ext_fname;

  //std::string EOS_file_header=""; //Records the header for the material file
 

  /**
   * \var int EOS::flag_EOS
   * \rst
   * Flag as to which EOS option to use. See Section :ref:`HUG-sec-EOS`.
   *
   * 0: Fixed :math:`\rho`-:math:`p` profile.
   *
   * 1: Tabulated SESAME :math:`\rho`-:math:`T` EOS.
   *
   * 2: Tabulated GADGET :math:`\rho`-:math:`S` EOS.
   *
   * 3: Tabulated EOS in the style of the Senft & Stewart 2008 water table.
   * \endrst
   */
  int flag_EOS=0;
  /**
   * \var int EOS::flag_ext
   * \rst
   * Flag as to whether an extended EOS file is provided.
   * \endrst
   */
  int flag_ext=0;
  /**
   * \var int EOS::EOS_type
   * \rst
   * Flag for the type of EOS used. See Sections :ref:`HUG-sec-thermo` and
   * :ref:`HUG-sec-EOS_files`.
   *
   * For ``flag_EOS`` 0 this gives the subtype of the fixed
   * :math:`\rho`-:math:`p` profile: 0 for standard linear interpolation, 1 for
   * mixed log and linear interpolation, and 2 for the Hubbard-style table.
   * \endrst
   */
  int EOS_type=0;
  /**
   * \var int EOS::flag_interp
   * \rst
   * Flag to determine which routine to use to interpolate between EOS points.
   * Used in some EOS options.
   * \endrst
   */
  int flag_interp=0;
  /**
   * \var double EOS::rho_interp_min
   * \rst
   * Density cutoff between different interpolation routines, used in some EOS
   * options.
   * \endrst
   */
  double rho_interp_min=3E3;

  /**
   * \var int EOS::Ndata
   * \rst
   * Number of EOS points in the primary direction of the EOS.
   * \endrst
   */
  int Ndata;
  /**
   * \var int EOS::Ndata2
   * \rst
   * If used in EOS, number of EOS points in the secondary direction.
   * \endrst
   */
  int Ndata2;

  /**
   * \var std::vector<double> EOS::p
   * \rst
   * Pressure for EOS points for 1D EOSs.
   *
   * Symbol in theory: :math:`p`
   * \endrst
   */
  std::vector<double> p;
  /**
   * \var std::vector<double> EOS::rho
   * \rst
   * Density for EOS points for 1D EOSs.
   *
   * Symbol in theory: :math:`\rho`
   * \endrst
   */
  std::vector<double> rho;
  /**
   * \var std::vector<double> EOS::T
   * \rst
   * Temperature for EOS points for 1D EOSs.
   *
   * Symbol in theory: :math:`T`
   * \endrst
   */
  std::vector<double> T;
  /**
   * \var std::vector<double> EOS::S
   * \rst
   * Entropy for EOS points for 1D EOSs.
   *
   * Symbol in theory: :math:`S`
   * \endrst
   */
  std::vector<double> S;

  /**
   * \var std::vector< std::vector<double> > EOS::parr
   * \rst
   * Pressure array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::rhoarr
   * \rst
   * Density array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::Tarr
   * \rst
   * Temperature array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::Sarr
   * \rst
   * Entropy array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::Earr
   * \rst
   * Internal energy array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::carr
   * \rst
   * Sound speed array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::Farr
   * \rst
   * Helmholtz free energy array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::cvarr
   * \rst
   * Heat capacity array for 2D EOS.
   * \endrst
   */
  std::vector< std::vector<double> > parr, rhoarr, Tarr, Sarr, Earr, carr, Farr, cvarr;
  /**
   * \var std::vector< std::vector<int> > EOS::KPAflag_arr
   * \rst
   * Array of KPA flags for some 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<int> > EOS::MDQflag_arr
   * \rst
   * Array of MDQ flags for some 2D EOS.
   * \endrst
   */
  std::vector< std::vector<int >> KPAflag_arr, MDQflag_arr;
  /**
   * \var std::vector< std::vector<double> > EOS::parrT
   * \rst
   * Transpose of pressure array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::rhoarrT
   * \rst
   * Transpose of density array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::TarrT
   * \rst
   * Transpose of temperature array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::SarrT
   * \rst
   * Transpose of entropy array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::EarrT
   * \rst
   * Transpose of internal energy array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::carrT
   * \rst
   * Transpose of sound speed array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::FarrT
   * \rst
   * Transpose of Helmholtz free energy array for 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<double> > EOS::cvarrT
   * \rst
   * Transpose of heat capacity array for 2D EOS.
   * \endrst
   */
  std::vector< std::vector<double> > parrT, rhoarrT, TarrT, SarrT, EarrT, carrT, FarrT, cvarrT;
  /**
   * \var std::vector< std::vector<int> > EOS::KPAflag_arrT
   * \rst
   * Transpose of array of KPA flags for some 2D EOS.
   * \endrst
   */
  /**
   * \var std::vector< std::vector<int> > EOS::MDQflag_arrT
   * \rst
   * Transpose of array of MDQ flags for some 2D EOS.
   * \endrst
   */
  std::vector< std::vector<int >> KPAflag_arrT, MDQflag_arrT;


  //Functions
  /**
   * \brief Function to read a HERCULES EOS file into the EOS class.
   *
   * \param std_file_name Name and location of the standard EOS file.
   * \param ext_file_name Name and location of the extended EOS file. Pass an
   * empty string when no extended file is used.
   *
   * \rst
   * The file format is selected by :cpp:member:`EOS::flag_EOS`. Values read
   * from the file are converted into SI units before being stored.
   * \endrst
   */
  void read_EOSfile(std::string std_file_name, std::string ext_file_name);

  /**
   * \brief Function to write an EOS record to a binary file.
   *
   * \param file Open binary output stream positioned at the place where the EOS
   * record should be written.
   * \param flag_file_format File format flag. If 1, write the current binary
   * format, including standard and extended file names, EOS flags, interpolation
   * options, and table dimensions. Other values write the legacy binary format.
   *
   * \rst
   * See Section :ref:`HUG-sec-output`.
   * \endrst
   */
  void write_binary(std::ofstream& file, int flag_file_format);
  /**
   * \brief Function to read an EOS record from a binary file.
   *
   * \param file Open binary input stream positioned at the start of the EOS
   * record.
   * \param flag_file_format File format flag. If 1, read the current binary
   * format. Other values read the legacy binary format.
   */
  void read_binary(std::ifstream& file, int flag_file_format);

  /**
   * \brief Function to calculate thermodynamic properties from other properties.
   *
   * \param var Array of input thermodynamic values in the same order as
   * ``var_in``.
   * \param var_in Array of input variable names.
   * \param var_out Array of requested output variable names.
   * \param flag_intermediate If true, clamp out-of-range requests and permit
   * the first branch of a multiple match for EOS types 1 and 2.
   * \param flag_verbosity Output verbosity used for intermediate EOS warnings.
   * \return Array of requested values in the same order as ``var_out``. Values
   * that are not calculated remain ``NaN``.
   *
   * \rst
   * Recognised variable names include ``p``, ``rho``, ``T``, ``S``, ``E``,
   * ``c``, ``F``, ``cv``, ``KPAflag``, and ``MDQflag``. The accepted
   * combinations depend on :cpp:member:`EOS::flag_EOS`:
   *
   * 0: input ``p``; output ``rho``.
   *
   * 1: input ``rho`` and ``T`` in either order; outputs ``p``, ``E``, and ``F``.
   * If an extended EOS is present, outputs ``S``, ``c``, ``cv``, and
   * ``KPAflag`` are also available.
   *
   * 2: input ``rho`` and ``S``, ``p`` and ``S``, or ``p`` and ``rho`` in either
   * order; outputs ``p``, ``rho``, ``S``, ``T``, ``E``, and ``c`` are available
   * where consistent with the input pair. If an extended EOS is present, outputs
   * ``F``, ``KPAflag``, and ``MDQflag`` are also available. The ``p`` and ``E``
   * input pair is recognised but is not currently implemented.
   *
   * 3: input ``rho`` and ``T`` in either order; outputs ``p``, ``E``, and ``S``.
   * \endrst
   */
  std::vector<double> calc_var(std::vector<double> var,
			       std::vector<std::string> var_in,
			       std::vector<std::string> var_out,
			       bool flag_intermediate=false,
			       int flag_verbosity=0);

  //EOS();
  //~EOS();
  
};

#endif
