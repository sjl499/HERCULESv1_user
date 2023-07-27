.. Overview of the numerical implementation of the code
   

Numerical implementation
=========================================================================================================
   
..
   label{HUG:sec:numerics}

HERCULES iteratively solves for the equilibrium structure of a planet, modeling the body as a series of constant density, nested spheroids.
The code implements an algorithm to solve Equation :eq:`HUG-eqn-all_start` for a series of :math:`N_{\mu}` points on the surface of each spheroid, and uses the newly calculated equipotential surfaces to update the structure of the body. To make the iterative equation numerically tractable we truncate the series at a maximum spherical harmonic degree of :math:`2k=2k_{\rm max}`.

The code can also iterate to conserve the mass of several material layers and the AM of the body.
The material layers (e.g. core, lower mantle, upper mantle etc.) are treated as real materials with equations of state (EOSs) that can be used to give self-consistent densities for each of the concentric layers.  Layers are defined as the material that exists in the volume bounded by the surfaces of two consecutive spheroids.
A layer is considered as being in a material layer if its outside surface is within or at the edge of that material layer.
Layers, spheroids, materials and material layers are numbered from the outside in, starting from :math:`0`.
A summary of the nomenclature used in describing spheroids, layers, materials and material layers is given in the box below.
In this section, we outline the implementation of the iterative scheme in HERCULES and the various other features of the code. HERCULES is written using the C++ programming language.


.. note::
   In this documentation we use a number of different terms to describe features of the planetary structure.
   Here we attempt to clarify the meaning of each of these.

   **structure**:
   We use the term structure to describe the whole body/planet that is being calculated.

   **spheroid** or **concentric spheroid**:
   This refers to one of the nested, concentric spheroids of density :math:`\delta\rho_i` that make up a planet in HERCULES. We use this term to refer to the whole spheroid.

   **layer** or **concentric layer:**
   This refers to the volume or mass between the surface of a spheroid and the surface of the spheroid beneath it. The density of each layer is given by the sum of the density of the spheroids that intersect the volume of that layer (Equation :eq:`HUG-eqn-rho_sum`). Layers are numbered corresponding to the spheroid that describes their outer surface.
   
   **surface** or **outer surface:**
   The surface of a given spheroid.

   **material:**
   The property of a layer that controls the relationship between pressure and density in that layer. For example, it could control the EOS used to calculate the density of that layer from the calculated pressure.

   **material layer:**
   A material layer is the volume of the planet that is composed of a given material. 
   The 'real' density of the layers in this region are calculated in the same way, typically using the EOS of the relevant material using the calculated pressure.
   A layer is considered to be part of a specific material layer if its outer surface lies within, or at the top of, the material layer.
   Spheroids are not attached to a given material 
   The actual mass of a given material has contributions from spheroids that are not considered part to be of that material layer as they have a volume that intersects the material layer.



