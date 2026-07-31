.. Description of the spheroid-based initialization routines
   

Spheroid-based initialization
=========================================================================================================
   
The equal-density-spheroid (``Initialization:flag_start`` =0) and constant-material-density (``Initialization:flag_start`` =2) modes use ``planet.initialise_ellipsoids``, called from ``initialisation``, to initialize the structure as nested Maclaurin spheroids.
The surfaces are equally spaced in equatorial radius within each material layer. The number of layers in each material, :math:`N_{\rm lay}^{\rm mat}`, and the initial equatorial radii for each material layer, :math:`a_{\rm mat}`, are given in the input file. 
The shape of the spheroids is dictated by the initial aspect ratio, :math:`\mathcal{A}=b/a`, given in the input file.
The surface points on each ellipsoid are given by

.. math::
   :label: temp33857

	   \begin{align}
	   \xi_i(\mu_j)^2=\frac{b_i^2}{\left(a_i\mu_j\right)^2 + b_i^2 \left (1 - \mu_j \right)^2} \, .
	   \end{align}

Equal-density spheroids
---------------------------------------------------------------------------------------------------------

The density of the spheroids is set depending on the mass control flag.
For constant density layers (``Iteration:flag_Mconc`` =0) the density of the layers is set to the reference density, :math:`\rho_{\rm ref}`, given in the input file.
For all other routines, the density is calculated so that each material layer has the desired mass, with each spheroid in each material layer having the same density.
The mass in a layer is given by the sum of the mass of all the spheroids covering the region with that material:

.. math::
   :label: temp19038d
	   
	   \begin{align}
	   \begin{aligned}
	   M_{k} ^{\rm mat}=\sum_{i<k}^{\rm material} \delta\rho_i \sum_{j:i}^{\rm layers} (V_{\rm out}^k - V_{\rm in}^k) + \delta\rho_k \sum_{i:k}^{\rm layers}  (V_{i} - V_{in}^k) \, ,
	   \end{aligned}
	   \end{align}

where :math:`M_k^{\rm mat}` is the mass of material :math:`k`, :math:`V_{\rm out}^k` and :math:`V_{\rm in}^k` are the volume of the outside and inside layers of material :math:`k`, and :math:`\delta\rho_i` is the constant density for spheroids in material :math:`i`. :math:`i:k` indicates the layers that are of material :math:`k`.
This can be rearranged to give the density of spheroids in material layer :math:`k`

.. math::
   :label: temp349dfa078
	   
	   \begin{align}
	   \begin{aligned}
	   \delta\rho_k  = \frac{M_{k}^{\rm mat} -\sum_{i<k}^{\rm material} \delta\rho_i \sum_{j:i}^{\rm layers} (V_{\rm out}^k - V_{\rm in}^k)}{\sum_{i:k}^{\rm layers} (V_{i} - V_{\rm in}^k)} \, .
	   \end{aligned}
	   \end{align}

The density for spheroids in each material layer can then be found, working from the outermost material inwards. 

Constant material density
---------------------------------------------------------------------------------------------------------

With ``Initialization:flag_start`` =2, HERCULES instead assigns a constant absolute density to the volume occupied by each material. This mode requires ``Iteration:flag_Mconc`` to be 1 or 2. The initial density of material :math:`k` is

.. math::

   \rho_k^{\rm real}=\frac{M_k^{\rm mat}}{V_{\rm out}^k-V_{\rm in}^k}.

HERCULES stores density as the increments :math:`\delta\rho_i` of the superimposed spheroids. Therefore, only the outermost spheroid of each material receives a non-zero density increment:

.. math::

   \delta\rho_i=\begin{cases}
   \rho_k^{\rm real}-\rho_{k-1}^{\rm real}, & \text{if spheroid }i\text{ is the outermost spheroid of material }k, \\
   0, & \text{otherwise},
   \end{cases}

where :math:`\rho_{-1}^{\rm real}=0`. The physical density in a layer is the cumulative contribution of the enclosing spheroids, :math:`\rho_i^{\rm real}=\sum_{j=0}^{i}\delta\rho_j`. A zero increment for an interior spheroid therefore does not represent a zero-density physical layer.

This routine also initializes a constant rotation for each layer.
If ``Iteration:flag_Lconc`` =0 then the rotation rate is set to be that given in the input file; otherwise a constant rotation rate that satisfies AM conservation is set.
This can be later overruled depending on the AM control routine used.
Some

