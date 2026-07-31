.. Description of the initialization routine from an existing output file
   

From output file
=========================================================================================================
   

The structure can also be initialized by reading in a HERCULES binary output file whose file location is given in the input file.
This is done in the ``initialisation`` function.
The shape, thermodynamic properties and rotational state of the structure are set to be the same as the given start file. :math:`k_{\rm max}`, material EOSs, target mass and AM, :math:`p_{\rm min}`, and run parameters are all maintained from the original input file. If the input and start file have a different :math:`k_{\rm max}`, HERCULES rebuilds the gravitational moments and precomputed integrals using the value from the input file.

Resampling a restart
---------------------------------------------------------------------------------------------------------

A restart may use a different number of :math:`\mu` points and a different number of spheroids in each material. If every material has the same number of spheroids in the input and start file and ``Initialization:flag_force_relayer`` is 0 (the default), HERCULES copies the complete radial grid and physical state directly from the start file. The equatorial radii are therefore not remapped. If :math:`N_{\mu}` differs in this case, only each :math:`\xi(\mu)` profile is linearly interpolated onto the requested :math:`\mu` grid.

Setting ``Initialization:flag_force_relayer = 1`` forces radial resampling onto equally spaced equatorial radii within each material, including when the requested layer counts match the start file.

If the number of spheroids differs for one or more materials, HERCULES constructs the requested initial structure as follows:

#. If :math:`N_{\mu}` differs, each source :math:`\xi(\mu)` profile is linearly interpolated onto the evenly spaced :math:`\mu` grid requested by the input file.
#. For each material separately, new spheroids are placed at equally spaced equatorial radii between the outermost and innermost source surfaces of that material. The material-boundary gap is therefore retained, and no interpolation is performed across a material boundary.
#. The cumulative density, pressure gradient, layer rotation, and each resampled :math:`\xi(\mu)` value are linearly interpolated as functions of equatorial radius within the material. HERCULES converts the cumulative density back into the density increments stored for the concentric spheroids.
#. The gravitational potential, mass, moments of inertia, gravitational moments, and precomputed integrals are then recalculated from this new structure. Potential values are therefore not copied directly from the start file.

.. note::
   A change to the layer count of any material activates radial resampling for every material. Consequently, a material whose requested layer count happens to match the start file is also placed onto the evenly spaced radial grid when another material has a different count.

Changing the radial discretization changes the discrete volume quadrature, so the resampled structure is an initial guess rather than a mass-conserving remap. With ``Iteration:flag_Mconc`` set to 1 or 2, the subsequent mass-control iteration restores the requested material masses before the final structure is written.

.. note::
   The input and start file must have the same positive number of materials in the same outer-to-inner order. The number of layers in each corresponding material may differ. A start-file material represented by one spheroid can only be restarted with one spheroid, because it does not define a radial profile to interpolate.
