.. Outline of algorithm
   

Outline of algorithm
=========================================================================================================

.. _SecNumAlgo:
 

Finding the equilibrium planetary structure in HERCULES is divided into a number of steps, outlined below and in :numref:`HUG-fig-algorythm`.


#. **Initialization**: This section reads in the input files and initializes the structure before the iteration routine begins. The root for this section is the ``initialisation`` function.
   
    #. **Read input**: The input file is read in and from it the lengths of various vectors are defined. This is done in the ``read_input`` function. This function also defines the material layers and reads in the EOS files. For a discussion of the input file see Section~\ref{HUG:sec:input}.   
    #. **Initialize the structure:** Next, an initial approximation of the planet's structure is made. This can be done assuming a single density for all spheroids, a constant density body or by reading in a binary output file (see Section~\ref{HUG:sec:init}).
    #. **Calculate structure properties:** Calculate various properties of the structure. This includes: the precomputed integrals (see Section~\ref{HUG:sec:precalc}); the mass, AM, gravitational moments and moments of inertia for each spheroid ``concentric_layer.calc_M``, ``planet.calc_Mtot``,  ``planet.calc_Ltot``, ``concentric_layer.calc_Js`` and ``concentric_layer.calc_I``); and the potential at the equator of each spheroid. With the exception of the latter, the calculation of these properties is done in the routine for initializing the structure in Section~\ref{item:init}. The initial structure is output to a binary file.
       
#. **Iteration:** The main body of the code is a single iteration to find the equilibrium structure with two nested iterations for calculating the shape of each of the spheroids and controlling the mass and AM of the body. A schematic of the iteration is given in Figure~\ref{HUG:fig:algorythm} and we will describe the main steps below. The root for the iteration section of the code is the function ``iterate``.

    #. **Shape iteration:** The shape of the equipotential surfaces, corresponding to the potential at the equator of each of the spheroids from the previous iteration/initialization, is found. A Newton-Raphson method is used to find the :math:`\xi_i` point corresponding to the solution for Equation :eq:`HUG-eqn-all_start` at each :math:`\mu_i` point on each surface (see Section~\ref{HUG:sec:shape}). The gradient of the function given in Equation :eq:`HUG-eqn-all_start` is determined numerically, calculating the potential at :math:`\xi` points separated by :math:`\delta \xi` to calculate the gradient of the function given in XXXXXXXX. This process is repeated for all the surface points. The structure of the body is kept constant throughout this process and only updated in the next step.

    #. **Update planetary structure:** The structure of the planet is changed so that the surface of the spheroids correspond to the equipotential surfaces calculated in the shape iteration. By definition, changing the shape of the spheroids changes the equipotential surfaces, but over several iterations the shape of the structure will converge. The structure-specific precomputed integrals are recalculated (Section~\ref{HUG:sec:precalc}) along with the mass, AM, gravitational moments and moments of inertia for each spheroid and the total potential at the equator of each spheroid. 
    #. **Mass and AM control iteration:** Routines for controlling the mass and AM are applied (see Sections~\ref{HUG:sec:Mconc} and \ref{HUG:sec:AMconc}). The AM control routine is performed after the mass control routine. After each, if properties of the structure have changed, the relevant properties and precomputed integrals are recalculated. The routines are looped over until a convergence criteria is met (see Section~\ref{HUG:sec:convergence}). Both control routines are performed in each iteration.
    #. **Access convergence:** The final step is to access whether the convergence criterion for the whole iteration has been met (see Section~\ref{HUG:sec:convergence}). The previous three steps are repeated until either the convergence criteria are met or a maximum number of iterations is reached.
       
#. **Output:** The final structure is output to a binary file. A file containing the initial structure is also output at the end of the initialization step, and additional files can be output at the end of each full iteration.

.. _HUG-fig-algorythm:
.. figure:: ../Figures/HERCULES_algorythm2.png
   :align: left
	    
   \- Outline of HERCULES algorithm. Red indicates the shape iteration and blue the mass and AM control iteration.
   
