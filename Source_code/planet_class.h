//SJL: 10/15
/**
 * \file planet_class.h
 * \brief Class structure for a planet for the HERCULES code.
 */

#ifndef PLANET_H
#define PLANET_H

/**
 * \brief Class to store a planetary structure and calculate its whole-body properties.
 *
 * \rst
 * The ``planet`` class stores the global properties of the structure, the arrays
 * shared across all spheroids, and the vectors of :cpp:class:`concentric_layer`,
 * :cpp:class:`EOS`, and :cpp:class:`thermo_profile` objects that define the
 * layered body. It also contains the routines used to initialize a structure,
 * calculate whole-body quantities, and read/write binary HERCULES structure files.
 * \endrst
 */
class planet 
{
 public:
  //planet();
  //~planet();
  
  /**
   * \var int planet::Nmu
   * \rst
   * Number of :math:`\mu` points used to describe surfaces.
   *
   * Symbol in theory: :math:`N_{\mu}`
   * \endrst
   */
  /**
   * \var int planet::Nlayer
   * \rst
   * Number of concentric layers/spheroids.
   *
   * Symbol in theory: :math:`N_{\rm lay}`
   * \endrst
   */
  /**
   * \var int planet::Nmaterial
   * \rst
   * Number of material layers.
   *
   * Symbol in theory: :math:`N_{\rm mat}`
   * \endrst
   */
  int Nmu, Nlayer, Nmaterial;
  /**
   * \var int planet::kmax
   * \rst
   * Maximum value of :math:`k` considered. :math:`2 k_{\rm max}` is the maximum
   * spherical harmonic degree included in the calculation.
   *
   * Symbol in theory: :math:`k_{\rm max}`
   * \endrst
   */
  int kmax;
  /**
   * \var double planet::Mtot
   * \rst
   * Total mass of the body.
   *
   * Symbol in theory: :math:`M`
   * \endrst
   */
  /**
   * \var double planet::Ltot
   * \rst
   * Total AM of the body.
   *
   * Symbol in theory: :math:`L`
   * \endrst
   */
  double Mtot, Ltot;
  /**
   * \var double planet::omega_rot
   * \rst
   * Rotation rate of the corotating section of the planet.
   *
   * Symbol in theory: :math:`\omega_{\rm rot}`
   * \endrst
   */
  /**
   * \var double planet::pmin
   * \rst
   * Imposed pressure at the outside of the outermost surface of the structure.
   * See Section :ref:`HUG-sec-press_calc`.
   *
   * Symbol in theory: :math:`p_{\rm min}`
   * \endrst
   */
  double omega_rot, pmin;
  /**
   * \var double planet::amax
   * \rst
   * Equatorial radius of the outermost spheroid.
   *
   * Symbol in theory: :math:`a_0`
   * \endrst
   */
  /**
   * \var double planet::aspect
   * \rst
   * Aspect ratio, :math:`b/a`, of the outermost spheroid.
   *
   * Symbol in theory: :math:`\mathcal{A}_0`
   * \endrst
   */
  double amax, aspect;
  /**
   * \var double planet::ref_rho
   * \rst
   * Reference density for some mass control routines. See Section :ref:`HUG-sec-Mconc`.
   *
   * Symbol in theory: :math:`\rho_{\rm ref}`
   * \endrst
   */
  double ref_rho;
  /**
   * \var double planet::Mtot_tar
   * \rst
   * Target mass of the whole body for mass conservation routines.
   *
   * Symbol in theory: :math:`\sum M_{\rm tar}^i`
   * \endrst
   */
  /**
   * \var double planet::Ltot_tar
   * \rst
   * Target AM of the whole body for AM conservation routines.
   *
   * Symbol in theory: :math:`\sum L_{\rm tar}^i`
   * \endrst
   */
  double Mtot_tar, Ltot_tar;
  /**
   * \var double planet::Ucore
   * \rst
   * Total potential at the centre of the body.
   *
   * Symbol in theory: :math:`U_{\rm core}`
   * \endrst
   */
  /**
   * \var double planet::pcore
   * \rst
   * Pressure at the centre of the body.
   *
   * Symbol in theory: :math:`p_{\rm core}`
   * \endrst
   */
  double Ucore, pcore;

  /**
   * \var std::vector<double> planet::real_rho
   * \rst
   * The real densities of each layer, after summing over the superimposed
   * spheroids that contribute to that layer.
   *
   * Symbol in theory: :math:`\rho_i`
   * \endrst
   */
  /**
   * \var std::vector<double> planet::press
   * \rst
   * Pressure at the top of each layer.
   *
   * Symbol in theory: :math:`p_i`
   * \endrst
   */
  /**
   * \var std::vector<double> planet::dpdr
   * \rst
   * Equatorial pressure gradient.
   *
   * Symbol in theory: :math:`\mathrm{d}p/\mathrm{d}r`
   * \endrst
   */
  /**
   * \var std::vector<double> planet::mu
   * \rst
   * Array of :math:`\mu` points.
   *
   * Symbol in theory: :math:`\mu_i`
   * \endrst
   */
  /**
   * \var std::vector<double> planet::Ulayers
   * \rst
   * Total potential at the equator of each spheroid.
   *
   * Symbol in theory: :math:`U(a_i, 0)`
   * \endrst
   */
  std::vector<double> real_rho, press, dpdr, mu, Ulayers;
  /**
   * \var std::vector<double> planet::Mint_material
   * \rst
   * Integrated mass fraction of the current material, :math:`j`, outside the
   * current layer, :math:`i`.
   *
   * Symbol in theory: :math:`M_{{\rm int}, i}^j`
   * \endrst
   */
  std::vector<double> Mint_material;
  /**
   * \var std::vector<int> planet::flag_material
   * \rst
   * Flag for the material layer that each layer belongs to, starting from 0 for
   * the outermost material layer.
   * \endrst
   */
  std::vector<int> flag_material;

  /**
   * \var std::vector<double> planet::M_materials
   * \rst
   * Target mass for each material layer so that material layers can be conserved
   * separately.
   *
   * Symbol in theory: :math:`M_{\rm tar}^i`
   * \endrst
   */
  std::vector<double> M_materials;
  /**
   * \var std::vector<int> planet::material_lay
   * \rst
   * Number of layers in each material.
   *
   * Symbol in theory: :math:`N_{\rm lay}^{\rm mat}`
   * \endrst
   */
  std::vector<int> material_lay;

  /**
   * \var std::vector<concentric_layer> planet::layers
   * \rst
   * Vector of :cpp:class:`concentric_layer` classes containing the details of
   * each of the layers/spheroids in the planet.
   * \endrst
   */
  std::vector<concentric_layer> layers;
  /**
   * \var std::vector<EOS> planet::materials
   * \rst
   * Vector of :cpp:class:`EOS` classes containing the EOS for each material.
   * \endrst
   */
  std::vector<EOS> materials;
  /**
   * \var std::vector<thermo_profile> planet::thermo_profiles
   * \rst
   * Vector of :cpp:class:`thermo_profile` classes containing the thermal profile
   * for each material.
   * \endrst
   */
  std::vector<thermo_profile> thermo_profiles;

  /**
   * \var std::vector< std::vector<double> > planet::Plegendre
   * \rst
   * Array of precomputed Legendre polynomials for each :math:`\mu` point.
   *
   * Symbol in theory: :math:`P_{2k}(\mu_i)`
   * \endrst
   */
  std::vector< std::vector<double> > Plegendre;
  
  /**
   * \var std::vector<double> planet::Mout
   * \rst
   * Mass of material at cylindrical radii greater than the equatorial radius of
   * each spheroid.
   *
   * Symbol in theory: :math:`M_{\rm out}^i`
   * \endrst
   */
  /**
   * \var std::vector<double> planet::Lout
   * \rst
   * AM at cylindrical radii greater than the equatorial radius of each spheroid.
   *
   * Symbol in theory: :math:`L_{\rm out}^i`
   * \endrst
   */
  std::vector<double> Mout, Lout;

  /**
   * \var std::vector<double> planet::Js
   * \rst
   * Gravitational moments for the whole structure.
   *
   * Symbol in theory: :math:`J_{2k}`
   * \endrst
   */
  std::vector<double> Js;
  
  /////////////////////////////////////////
  //functions
  /**
   * \brief Function to pre-calculate the Legendre polynomials for each mu point.
   *
   * \rst
   * Stores :math:`P_{2k}(\mu_i)` in :cpp:member:`planet::Plegendre` for
   * :math:`0 \leq k \leq k_{\rm max}`.
   * \endrst
   */
  void precalc_Plegendre();
  /**
   * \brief Initialization routine for constant density ellipsoids.
   *
   * \param params Parameters for the current HERCULES run. The mass control flag
   * controls how initial densities are assigned and the verbosity flag controls
   * screen output.
   *
   * \rst
   * Sets the :math:`\mu` grid, layer radii, layer densities, precomputed layer
   * quantities, and the initial mass, AM, and gravitational moments.
   * \endrst
   */
  void initialise_ellipsoids(parameters& params);
  /**
   * \brief Function to calculate the gravitational potential at a point.
   *
   * \param calc_r Radius at which to calculate the potential.
   * \param ind_mu Index of the mu point at which to calculate the potential.
   * \return Gravitational potential at the requested point.
   *
   * \rst
   * Requires calculation of :math:`\bar{M}_i`,
   * :math:`\bar{N}_{i,2k}(\tilde{\xi}_i(\mu_j), \mu_j)`,
   * :math:`\bar{K}_{i,2k}(\tilde{\xi}_i(\mu_j), \mu_j)`,
   * :math:`\bar{P}_{2k}`, and :math:`\bar{J}_{i,2k}` for each spheroid before
   * being called.
   * \endrst
   */
  double calc_V(double calc_r, int ind_mu);
  /**
   * \brief Function to calculate the rotational potential at a point.
   *
   * \param calc_r Radius at which to calculate the potential.
   * \param ind_mu Index of the mu point at which to calculate the potential.
   * \param ind_layer Index of the layer whose angular velocity and shape are used.
   * \return Rotational potential at the requested point.
   */
  double calc_Q(double calc_r, int ind_mu, int ind_layer);
  /**
   * \brief Function to calculate the value used in the shape iteration.
   *
   * \param calc_r Radius at which to evaluate the shape-iteration residual.
   * \param ind_mu Index of the mu point.
   * \param ind_layer Index of the layer being updated.
   * \return U(r, mu)-U(a_i, 0) for the requested layer and point.
   *
   * \rst
   * Requires calculation of :math:`U(a_i, 0)` before being called.
   * \endrst
   */
  double calc_X(double calc_r, int ind_mu, int ind_layer);
  /**
   * \brief Function to calculate the present mass of the body.
   *
   * \rst
   * Requires calculation of :math:`M_i` for each spheroid before being called.
   * \endrst
   */
  void calc_Mtot();
  /**
   * \brief Function to calculate the total AM of the body.
   *
   * \rst
   * Requires calculation of :math:`I_i` for each spheroid before being called.
   * \endrst
   */
  void calc_Ltot();
  /**
   * \brief Function to calculate M_out for each layer.
   *
   * \rst
   * Requires calculation of :math:`M_i` for each spheroid before being called.
   * \endrst
   */
  void calc_Mout();
  /**
   * \brief Function to calculate L_out for each layer.
   *
   * \rst
   * Requires calculation of :math:`I_i` for each spheroid before being called.
   * \endrst
   */
  void calc_Lout();
  /**
   * \brief Function to calculate the gravitational moments for the whole body.
   *
   * \rst
   * Requires calculation of :math:`J_{i,2k}` for each layer before being called.
   * \endrst
   */
  void calc_Js();
  /**
   * \brief Function to calculate the integrated mass fraction of the current material.
   *
   * \rst
   * Calculates :math:`M_{{\rm int},i}^j`, the fraction of the current material
   * layer, :math:`j`, outside the given spheroid, :math:`i`, for each layer. See
   * Section :ref:`HUG-sec-Mout`.
   * \endrst
   */
  void calc_Mint_material();
  
  /**
   * \brief Function to write the structure to a binary file.
   *
   * \param file Open binary output stream positioned at the place where the
   * planet record should be written.
   * \param flag_file_format File format flag. If 1, use the current binary
   * format, including material-layer counts, thermal profiles, and any requested
   * extra thermodynamic variables. Other values use the legacy binary format.
   * \param thermo_var_output Array of strings giving the thermodynamic variables
   * to append when ``flag_file_format`` is 1. Recognised options include
   * temperature, entropy, and internal energy aliases.
   * \param flag_final_EOS If true, require all EOS output calculations to have
   * unique in-range interpolation brackets.
   * \param flag_verbosity Output verbosity used for non-final EOS warnings.
   *
   * \rst
   * See Section :ref:`HUG-sec-output`.
   * \endrst
   */
  void write_binary(std::ofstream& file, int flag_file_format,
		    std::vector<std::string> thermo_var_output,
		    bool flag_final_EOS, int flag_verbosity);
  /**
   * \brief Function to read the structure from a binary file.
   *
   * \param file Open binary input stream positioned at the start of the planet
   * record.
   * \param flag_file_format File format flag. If 1, read the current binary
   * format, including material-layer counts, thermal profiles, and any requested
   * extra thermodynamic variables. Other values read the legacy binary format.
   * \param thermo_var_output Array of strings giving the extra thermodynamic
   * variables expected in the file when ``flag_file_format`` is 1. These values
   * are read to advance the stream but are not stored in the class.
   */
  void read_binary(std::ifstream& file, int flag_file_format, std::vector<std::string> thermo_var_output);


  
};


#endif
