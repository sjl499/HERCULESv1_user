//SJL: 10/15
/**
 * \file concentric_layer_class.h
 * \brief Class structure for a layer for the HERCULES code.
 */

#ifndef LAYER_H
#define LAYER_H

/**
 * \brief Class to store the properties of a concentric layer/spheroid.
 *
 * \rst
 * The ``concentric_layer`` class stores the properties of one layer/spheroid
 * in the HERCULES structure and contains the functions used to calculate its
 * mass, moment of inertia, gravitational moments, and contribution to the
 * gravitational potential. The properties of the layer and the spheroid that
 * share an exterior surface are stored in the same structure.
 * \endrst
 */
class concentric_layer 
{
 public:
  /**
   * \var int concentric_layer::Nmu
   * \rst
   * Number of :math:`\mu` points used to describe the surface of the spheroid.
   * Same as in :cpp:class:`planet` class.
   *
   * Symbol in theory: :math:`N_{\mu}`
   * \endrst
   */
  /**
   * \var int concentric_layer::kmax
   * \rst
   * Maximum value of :math:`k` considered. :math:`2 k_{\rm max}` is the maximum
   * spherical harmonic degree included in the calculation. Same as in
   * :cpp:class:`planet` class.
   *
   * Symbol in theory: :math:`k_{\rm max}`
   * \endrst
   */
  int Nmu, kmax;
  /**
   * \var double concentric_layer::omega
   * \rst
   * Rotation rate of the layer.
   *
   * Symbol in theory: :math:`\omega_i`
   * \endrst
   */
  /**
   * \var double concentric_layer::rho
   * \rst
   * Density of the concentric spheroid.
   *
   * Symbol in theory: :math:`\delta \rho_i`
   * \endrst
   */
  /**
   * \var double concentric_layer::M
   * \rst
   * Mass of the concentric spheroid.
   *
   * Symbol in theory: :math:`M_i`
   * \endrst
   */
  /**
   * \var double concentric_layer::Vol
   * \rst
   * Volume of the concentric spheroid.
   *
   * Symbol in theory: :math:`V_i`
   * \endrst
   */
  double omega, rho, M, Vol;
  /**
   * \var double concentric_layer::a
   * \rst
   * Equatorial radius of the spheroid.
   *
   * Symbol in theory: :math:`a_i`
   * \endrst
   */
  /**
   * \var double concentric_layer::b
   * \rst
   * Polar radius of the spheroid.
   *
   * Symbol in theory: :math:`b_i`
   * \endrst
   */
  double a, b;
  /**
   * \var double concentric_layer::I
   * \rst
   * Moment of inertia of the spheroid.
   *
   * Symbol in theory: :math:`I_i`
   * \endrst
   */
  double I;
  /**
   * \var double concentric_layer::Ibar
   * \rst
   * Density-independent moment-of-inertia integral of the spheroid. This is
   * used when calculating the angular momentum to avoid dividing by a small
   * density increment.
   *
   * Symbol in theory: :math:`\bar{I}_i`
   * \endrst
   */
  double Ibar;
  /**
   * \var std::vector<double> concentric_layer::mu
   * \rst
   * :math:`\mu` for each of the points on the surface of the spheroid.
   *
   * Symbol in theory: :math:`\mu_j`
   * \endrst
   */
  std::vector<double> mu;
  
  /**
   * \var std::vector<double> concentric_layer::xi
   * \rst
   * Array of :math:`\xi_i` for each :math:`\mu_j` point.
   *
   * Symbol in theory: :math:`\tilde{\xi}_i(\mu_j)`
   * \endrst
   */
  std::vector<double> xi;
  
  /**
   * \var double concentric_layer::Mbar
   * \rst
   * Precomputed integral for the spheroid. See Section :ref:`HUG-sec-precalc`.
   *
   * Symbol in theory: :math:`\bar{M}_i`
   * \endrst
   */
  double Mbar;
  /**
   * \var std::vector<double> concentric_layer::Js
   * \rst
   * Scaled gravitational moments for the spheroid. See Section :ref:`HUG-sec-Js`.
   *
   * Symbol in theory: :math:`J_{2k}`
   * \endrst
   */
  std::vector<double> Js;
  /**
   * \var std::vector< std::vector<double> > concentric_layer::Nbar_mu
   * \rst
   * Array of :math:`\bar{N}_{i,2k}` for each surface point.
   *
   * Symbol in theory: :math:`\bar{N}_{i,2k}(\tilde{\xi}_i(\mu_j), \mu_j)`
   * \endrst
   */
  std::vector< std::vector<double> > Nbar_mu;
  /**
   * \var std::vector< std::vector<double> > concentric_layer::Kbar_mu
   * \rst
   * Array of :math:`\bar{K}_{i,2k}` for each surface point.
   *
   * Symbol in theory: :math:`\bar{K}_{i,2k}(\tilde{\xi}_i(\mu_j), \mu_j)`
   * \endrst
   */
  std::vector< std::vector<double> > Kbar_mu;
  /**
   * \var std::vector< std::vector<double> > concentric_layer::Nbar_integrand
   * \rst
   * Array of the integrand used to calculate :math:`\bar{N}_{i,2k}`,
   * evaluated at each surface point.
   * \endrst
   */
  std::vector< std::vector<double> > Nbar_integrand;
  /**
   * \var std::vector< std::vector<double> > concentric_layer::Kbar_integrand
   * \rst
   * Array of the integrand used to calculate :math:`\bar{K}_{i,2k}`,
   * evaluated at each surface point.
   * \endrst
   */
  std::vector< std::vector<double> > Kbar_integrand;
  
  //functions
  /**
   * \brief Function to calculate the moment of inertia of the spheroid.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   */
  void calc_I(std::vector< std::vector<double> >& Plegendre);
  /**
   * \brief Function to calculate Mbar for the spheroid.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   */
  void calc_Mbar(std::vector< std::vector<double> >& Plegendre);
  /**
   * \brief Function to calculate the mass and volume of the spheroid.
   *
   * \rst
   * Requires calculation of :math:`\bar{M}_i` before being called.
   * \endrst
   */
  void calc_M();
  /**
   * \brief Function to calculate the scaled gravitational moments for the spheroid.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   *
   * \rst
   * Requires calculation of :math:`\bar{M}_i` before being called.
   * \endrst
   */
  void calc_Js(std::vector< std::vector<double> >& Plegendre);
  /**
   * \brief Function to precalculate Nbar values and their integrands.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   *
   * \rst
   * Populates :cpp:member:`concentric_layer::Nbar_mu` and
   * :cpp:member:`concentric_layer::Nbar_integrand`.
   * \endrst
   */
  void precalc_Nbar(std::vector< std::vector<double> >& Plegendre);
  /**
   * \brief Function to precalculate Kbar values and their integrands.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   *
   * \rst
   * Populates :cpp:member:`concentric_layer::Kbar_mu` and
   * :cpp:member:`concentric_layer::Kbar_integrand`.
   * \endrst
   */
  void precalc_Kbar(std::vector< std::vector<double> >& Plegendre);
  /**
   * \brief Function to calculate Pbar for a given harmonic degree and mu value.
   *
   * \param k Index of the even harmonic degree. The function returns the value
   * associated with degree 2k.
   * \param mu_r Value of mu at the surface intersection radius.
   * \return Pbar for the requested k and mu value.
   */
  double calc_Pbar(int k, double mu_r);

  /**
   * \brief Function to calculate Pbar for every harmonic order at a given mu value.
   *
   * The values are generated from one ascending Legendre-polynomial recurrence,
   * avoiding repeated evaluation of the lower orders for each value of k.
   *
   * \param mu_r Value of mu at the surface intersection radius.
   * \return Pbar values from k=0 through kmax.
   */
  std::vector<double> calc_Pbars(double mu_r);

  /**
   * \brief Function to calculate the gravitational potential for a point in Regime I.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   * \param calc_r Radius at which to calculate the potential.
   * \param ind_mu Index of the mu point at which to calculate the potential.
   * \return Contribution of this spheroid to the gravitational potential.
   *
   * \rst
   * Regime I corresponds to :math:`r \leq b`. Requires calling
   * :cpp:func:`concentric_layer::precalc_Nbar`,
   * :cpp:func:`concentric_layer::precalc_Kbar`,
   * :cpp:func:`concentric_layer::calc_Mbar`, and
   * :cpp:func:`concentric_layer::calc_Js` before being called.
   * \endrst
   */
  double calc_VRegI(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu);
  /**
   * \brief Function to calculate the gravitational potential for a point in Regime II or III.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   * \param calc_r Radius at which to calculate the potential.
   * \param ind_mu Index of the mu point at which to calculate the potential.
   * \return Contribution of this spheroid to the gravitational potential.
   *
   * \rst
   * Regimes II and III correspond to :math:`b < r < a`. Requires calling
   * :cpp:func:`concentric_layer::precalc_Nbar`,
   * :cpp:func:`concentric_layer::precalc_Kbar`,
   * :cpp:func:`concentric_layer::calc_Mbar`, and
   * :cpp:func:`concentric_layer::calc_Js` before being called.
   * \endrst
   */
  double calc_VRegII(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu);
  /**
   * \brief Function to calculate the gravitational potential for a point in Regime IV.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   * \param calc_r Radius at which to calculate the potential.
   * \param ind_mu Index of the mu point at which to calculate the potential.
   * \return Contribution of this spheroid to the gravitational potential.
   *
   * \rst
   * Regime IV corresponds to :math:`r \geq a`. Requires calling
   * :cpp:func:`concentric_layer::precalc_Nbar`,
   * :cpp:func:`concentric_layer::precalc_Kbar`,
   * :cpp:func:`concentric_layer::calc_Mbar`, and
   * :cpp:func:`concentric_layer::calc_Js` before being called.
   * \endrst
   */
  double calc_VRegIV(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu);
  /**
   * \brief Function to calculate mu_r for a given point for this spheroid.
   *
   * \param xi_calc Dimensionless radius, r/a, of the point being evaluated.
   * \param mu_r_pos Iterator set to the surface grid point used for interpolation.
   * \param mu_r_ind Index set to the surface grid point used for interpolation.
   * \return Value of mu where the observation radius intersects the spheroid surface.
   */
  double calc_mu_r(double xi_calc, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind);
  /**
   * \brief Function to calculate N for a given point in Regime II or III.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   * \param mu_r Value of mu where the observation radius intersects the spheroid surface.
   * \param mu_r_pos Iterator to the surface grid point used for interpolation.
   * \param mu_r_ind Index of the surface grid point used for interpolation.
   * \param xi_cal Dimensionless radius, r/a, of the point being evaluated.
   * \return Array of N values for the harmonic degrees used in the calculation.
   *
   * \rst
   * Calculates :math:`N_{i,2k}(\tilde{\xi}_i(\mu), \mu)`. Requires calling
   * :cpp:func:`concentric_layer::precalc_Nbar` before being called.
   * \endrst
   */
  std::vector<double> calc_N(std::vector< std::vector<double> >& Plegendre, double mu_r, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind, double xi_cal);
  /**
   * \brief Function to calculate K for a given point in Regime II or III.
   *
   * \param Plegendre Precomputed Legendre polynomial array from the planet class.
   * \param mu_r Value of mu where the observation radius intersects the spheroid surface.
   * \param mu_r_pos Iterator to the surface grid point used for interpolation.
   * \param mu_r_ind Index of the surface grid point used for interpolation.
   * \param xi_cal Dimensionless radius, r/a, of the point being evaluated.
   * \return Array of K values for the harmonic degrees used in the calculation.
   *
   * \rst
   * Calculates :math:`K_{i,2k}(\tilde{\xi}_i(\mu), \mu)`. Requires calling
   * :cpp:func:`concentric_layer::precalc_Kbar` before being called.
   * \endrst
   */
  std::vector<double> calc_K(std::vector< std::vector<double> >& Plegendre, double mu_r, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind, double xi_cal);

  /**
   * \brief Function to write a layer to a binary file.
   *
   * \param file Open binary output stream positioned at the place where the
   * layer record should be written.
   * \param flag_file_format File format flag. Supported values are 0 and 1.
   *
   * \rst
   * See Section :ref:`HUG-sec-output`.
   * \endrst
   */
  void write_binary(std::ofstream& file, int flag_file_format);
  /**
   * \brief Function to read a layer from a binary file.
   *
   * \param file Open binary input stream positioned at the start of the layer
   * record.
   * \param flag_file_format File format flag. Supported values are 0 and 1.
   */
  void read_binary(std::ifstream& file, int flag_file_format);

  //concentric_layer();
  //~concentric_layer();

};


#endif
