//SJL: 9/22
/**
 * \file thermo_profile_class.h
 * \brief Class structure for thermal profiles in HERCULES.
 */

#ifndef THERMO_PROFILE_H
#define THERMO_PROFILE_H

/**
 * \brief Class to store the thermal profile for a material.
 *
 * \rst
 * The ``thermo_profile`` class stores the data needed to set the thermal state
 * of a material layer. The profile option is selected by
 * ``Planet:flag_thermo_profile`` and the profile file, if used, is specified
 * by ``Planet:thermo_profile_files``. See Section :ref:`HUG-sec-thermo`.
 * \endrst
 */
class thermo_profile
{
 public:
  /**
   * \var int thermo_profile::flag_type
   * \rst
   * Flag for determining the type of thermal profile used.
   *
   * 0: Fixed :math:`\rho`-:math:`p` profile as set by the EOS.
   *
   * 1: Entropy as a function of integrated mass.
   * \endrst
   */
  int flag_type=0;

  /**
   * \var int thermo_profile::Npoints
   * \rst
   * Number of points describing the thermal profile.
   * \endrst
   */
  int Npoints=0;

  /**
   * \var std::string thermo_profile::file_name
   * \rst
   * File name and location for the thermal profile, if used.
   * \endrst
   */
  std::string file_name;

  /**
   * \var std::vector<double> thermo_profile::m
   * \rst
   * Integrated mass that defines the thermal profile for some options.
   *
   * Symbol in theory: :math:`M_{\rm int}`
   * \endrst
   */
  /**
   * \var std::vector<double> thermo_profile::S
   * \rst
   * Entropy points for the thermal profile.
   *
   * Symbol in theory: :math:`S`
   * \endrst
   */
  /**
   * \var std::vector<double> thermo_profile::rho
   * \rst
   * Density points for the thermal profile.
   *
   * Symbol in theory: :math:`\rho`
   * \endrst
   */
  /**
   * \var std::vector<double> thermo_profile::GPE
   * \rst
   * Gravitational potential energy.
   *
   * Symbol in theory: :math:`E_{\rm g}`
   * \endrst
   */
  /**
   * \var std::vector<double> thermo_profile::U
   * \rst
   * Internal energy.
   *
   * Symbol in theory: :math:`E`
   * \endrst
   */
  /**
   * \var std::vector<double> thermo_profile::KE
   * \rst
   * Kinetic energy.
   *
   * Symbol in theory: :math:`E_{\rm K}`
   * \endrst
   */
  /**
   * \var std::vector<double> thermo_profile::Etot
   * \rst
   * Total energy.
   *
   * Symbol in theory: :math:`E_{\rm tot}`
   * \endrst
   */
  std::vector<double> m, S, rho, GPE, U, KE, Etot;

  //functions
  /**
   * \brief Function to write a thermal profile record to a binary file.
   *
   * \param file Open binary output stream positioned at the place where the
   * thermal profile record should be written.
   * \param flag_file_format File format flag. If 1, write the current binary
   * format, including the profile type, number of points, and file name.
   *
   * \rst
   * See Section :ref:`HUG-sec-output`.
   * \endrst
   */
  void write_binary(std::ofstream& file, int flag_file_format);
  /**
   * \brief Function to read a thermal profile record from a binary file.
   *
   * \param file Open binary input stream positioned at the start of the thermal
   * profile record.
   * \param flag_file_format File format flag. If 1, read the current binary
   * format.
   */
  void read_binary(std::ifstream& file, int flag_file_format);

  //void write_ascii(std::string file);
  /**
   * \brief Function to read a thermal profile structure from a given ASCII file.
   *
   * \rst
   * Reads the file specified by :cpp:member:`thermo_profile::file_name`. For
   * ``flag_type`` 1, the file is expected to contain nine header lines followed
   * by comma-separated columns for ``m``, ``S``, ``rho``, ``GPE``, ``U``,
   * ``KE``, and ``Etot``. The function populates the corresponding arrays and
   * sets :cpp:member:`thermo_profile::Npoints`.
   * \endrst
   */
  void read_ascii();

  /**
   * \brief Function to calculate entropy for a given integrated mass.
   *
   * \param m Integrated mass at which to calculate entropy.
   * \return Entropy interpolated from the stored mass-entropy profile, or the
   * nearest endpoint value if the input lies outside the tabulated range.
   * \throws std::runtime_error If the mass-entropy profile is empty or its
   * stored array sizes are inconsistent with ``Npoints``.
   *
   * \rst
   * Used for ``flag_type`` 1, the mass-entropy relation described in
   * Section :ref:`HUG-sec-thermo`.
   * \endrst
   */
  double calc_S_flag1(double m);

  //thermo_profile();
  //~thermo_profile();
  

};


#endif
