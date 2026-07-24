//SJL 10/15
/**
 * \file constants.h
 * \brief Fixed constants used in HERCULES.
 */


#ifndef CONSTANTS_H
#define CONSTANTS_H

/**
 * \brief Namespace used to store fixed constants.
 */
namespace CONST{
  
  /**
   * \var const double CONST::G
   * \rst
   * Gravitational constant in SI units.
   *
   * Units: :math:`\mathrm{m}^3\,\mathrm{kg}^{-1}\,\mathrm{s}^{-2}`
   * \endrst
   */
  const double G=6.67408E-11;
  /**
   * \var const double CONST::LEM
   * \rst
   * Reference angular momentum of the Earth-Moon system, used to normalize AM
   * output.
   *
   * Symbol in theory: :math:`L_{\rm EM}`
   *
   * Units: :math:`\mathrm{kg}\,\mathrm{m}^2\,\mathrm{s}^{-1}`
   * \endrst
   */
  const double LEM=3.5E34;
  /**
   * \var const double CONST::MEarth
   * \rst
   * Earth mass, used to normalize mass output.
   *
   * Units: :math:`\mathrm{kg}`
   * \endrst
   */
  const double MEarth=5.9722E24;
  /**
   * \var const double CONST::MMoon
   * \rst
   * Lunar mass.
   *
   * Units: :math:`\mathrm{kg}`
   * \endrst
   */
  const double MMoon=7.34767309245735E22;

};

#endif
