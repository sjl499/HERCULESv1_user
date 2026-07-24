//SJL: 10/15
/*
The header file for the HERCULES code
*/

//USe a header gaurd to avoid recompiling
#ifndef HERCULES_H
#define HERCULES_H

//Added for compilation on oddysey
#include <cstdlib>
#include <sstream>

//Standard algorithms and iterators
#include <algorithm>
#include <iterator>

//Numeric limits and standard exceptions
#include <limits>
#include <memory>
#include <stdexcept>

//include io
#include <iostream>
#include <fstream>
//cmath include maths functions
#include <cmath>
//Vector
#include <vector>
//Allows some numeric functions on vectors
#include <numeric>
//Strings
#include <string>



//Legendre polynomials
#include <boost/math/special_functions/legendre.hpp>

//Header for my self defined vector namespaces
#include "vector_operations.h"

//Header for general constants
#include "constants.h"

//Header for other general functions
#include "general_functions.h"

//include the planet and layer classes
#include "parameters_class.h"
#include "concentric_layer_class.h"
#include "EOS_class.h"
#include "thermo_profile_class.h"
#include "planet_class.h"

//include the io functions
#include "io_routines.h"
#include "parser.h"


//For development only
#include <ctime>
#include <typeinfo>

/**
 * \brief Exception raised when an equilibrium iteration reaches its limit without converging.
 */
class iteration_convergence_error : public std::runtime_error
{
public:
  explicit iteration_convergence_error(const std::string& description)
    : std::runtime_error(description) {}
};

//functions defined in other files
/**
 * \brief Initialize the HERCULES structure before iteration.
 *
 * \param p Planet structure populated during initialization.
 * \param params Parameters controlling the run.
 *
 * \rst
 * The initialization routine reads the parameter file, sets up the starting
 * structure according to ``Initialization:flag_start``, calculates the initial
 * structure properties, and prepares the potential at each spheroid equator.
 * See Section :ref:`HUG-sec-program-flow`.
 * \endrst
 */
void initialisation(planet& p, parameters& params);

/**
 * \brief Iterate the HERCULES structure toward equilibrium.
 *
 * \param p Planet structure to update.
 * \param params Parameters controlling convergence, output, mass control, and
 * AM control.
 *
 * \rst
 * This routine performs the main shape iteration and the nested mass/AM control
 * iteration until their convergence criteria are met. It throws
 * ``iteration_convergence_error`` when the main or mass/AM iteration reaches
 * its limit first, or when a shape iteration becomes non-finite. See Section
 * :ref:`HUG-sec-program-flow`.
 * \endrst
 */
void iterate(planet& p, parameters& params);




//end protected segment
#endif
