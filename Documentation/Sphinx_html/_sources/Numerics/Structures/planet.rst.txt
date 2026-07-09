.. Overview of the planet class used in HERCULES


.. _HUG-sec-planet_class:

Planet
=========================================================================================================


.. doxygenclass:: planet
   :project: hercules
   :members:
   :undoc-members:

.. Fish
   
   .. _HUG-tab-planet_class:

   .. cpp:class:: planet2

   Class to store the properties of the structure and contains the functions to calculate the properties of that structure. The information about each of the layers/spheroids is also included as a vector containing :cpp:class:`concentric_layer` classes.	       

   .. cpp:var:: int Nmu

	Number of :math:`\mu` points used to describe surfaces.

	Symbol in theory: :math:`N_{\mu}`
        
   .. cpp:var:: int Nlayer

	Number of concentric layers/spheroids. 

	Symbol in theory: :math:`N_{\rm lay}`
        
   .. cpp:var:: int Nmaterial

	Number of material layers. 

	Symbol in theory: :math:`N_{\rm mat}`
        
   .. cpp:var:: int kmax

	Maximum value of :math:`k` considered. :math:`2k_{\rm max}` is the maximum spherical harmonic degree included in the calculation.

	Symbol in theory: :math:`k_{\rm max}`
        
   .. cpp:var:: double Mtot

	Total mass of the body. 

	Symbol in theory: :math:`M`
	
   .. cpp:var:: double Ltot

	Total AM of the body. 

	Symbol in theory: :math:`L`
	
   .. cpp:var:: double omega_rot

	 Rotation rate of corotating section of planet. 

	Symbol in theory: :math:`\omega_{\rm rot}`
	
   .. cpp:var:: double pmin

	Imposed pressure at the outside of the outermost surface of the structure. See Section :ref:`HUG-sec-press_calc`. 

	Symbol in theory: :math:`p_{\rm min}`
	
   .. cpp:var:: double amax

	The equatorial radius of the outermost spheroid. 

	Symbol in theory: :math:`a_0`
	
   .. cpp:var:: double aspect

	Aspect ratio of the outermost spheroid. 

	Symbol in theory: :math:`\mathcal{A}_0`
	
   .. cpp:var:: double ref_rho

	Reference density for some mass control routines. See Section :ref:`HUG-sec-Mconc`. 

	Symbol in theory: :math:`\rho_{\rm ref}`
        
   .. cpp:var:: double Mtot_tar

	Target mass of the whole body for mass conservation routines. 

	Symbol in theory: :math:`\sum M_{\rm tar}^i`
	
   .. cpp:var:: double Ltot_tar

	Target AM of the whole body for AM conservation routines. 

	Symbol in theory: :math:`\sum L_{\rm tar}^i`
	
   .. cpp:var:: double Ucore

	Total potential at the centre of the body. 

	Symbol in theory: :math:`U_{\rm core}`
	
   .. cpp:var:: double pcore

	Pressure at the centre of the body. 

	Symbol in theory: :math:`p_{\rm core}`                 

   .. cpp:var:: std::vector <double> real_rho

	The 'real' densities of each of the layers. 

	Symbol in theory: :math:`\rho_i`
	
   .. cpp:var:: std::vector <double> press

	Pressure at the top of each of the layers. 

	Symbol in theory: :math:`p_i`
	
   .. cpp:var:: std::vector <double> dpdr

	Equatorial pressure gradient.
	
	Symbol in theory: :math:`\mathrm{d}p/\mathrm{d}r`
	
   .. cpp:var:: std::vector <double> mu

	Array of :math:`\mu` points.

        Symbol in theory: :math:`\mu_i`
		
   .. cpp:var:: std::vector <double> Ulayers

	Total potential at the equator of each spheroid.

	Symbol in theory: :math:`U(a_i, 0)`
	
   .. cpp:var:: std::vector <int> flag_material

	Flag for each layer as to what material layer it belongs to. Starting from 0 for the outside material layer.
	
   .. cpp:var:: std::vector <double> M_materials

	The target mass for each of the material layers so they can be conserved separately. 

	Symbol in theory: :math:`M_{\rm tar}^i`
	
   .. cpp:var:: std::vector <int> material_lay

	Number of layers in each material. 

	Symbol in theory: :math:`N_{\rm lay}^{\rm mat}`
	
   .. cpp:var:: std::vector <concentric_layer> layers

	Vector of :cpp:class:`concentric_layer` classes containing the details of each of the layers/spheroids in the planet.
	
   .. cpp:var:: std::vector <EOS> materials

	Vector of :cpp:class:`EOS` classes containing the EOS for each of the materials.
	
   .. cpp:var:: std::vector <thermo_profile> thermo_profiles

	Vector of thermo_profile classes containing the thermal profile for each of the materials.
	
   .. cpp:var:: std::vector <double> Plegendre

	Array of precomputed Legendre Polynomials for each :math:`\mu` point. 

	Symbol in theory: :math:`P_{2k}(\mu_i)`
	
   .. cpp:var:: std::vector <double> Mout

	Mass of material at cylindrical radii greater than the equatorial radius of each spheroid.

	Symbol in theory: :math:`M_{\rm out}^i`
	
   .. cpp:var:: std::vector <double> Lout

	AM at cylindrical radii greater than the equatorial radius of each spheroid.

	Symbol in theory: :math:`L_{\rm out}^i`
	
   .. cpp:var:: std::vector <double> Mint_material

	Mass of the current  material (the material of a given spheroid, :math:`j`) that is in layers outside the current layer, :math:`i`.

	Symbol in theory: :math:`M_{{\rm int}, i}^j`
	
   .. cpp:var:: std::vector <double> Js

	The gravitational moments for the whole structure. 

	Symbol in theory: :math:`J_{2k}`                       


   .. cpp:function:: void precalc_Plegendre()

	Function to pre-calculate the Legendre polynomials for each :math:`\mu` point.
	
   .. cpp:function:: void initialise_ellipsoids(parameters& params)

	Initialization routine for constant density ellipsoids.
	
   .. cpp:function:: double calc_V(double calc_r, int ind_mu)

	Function to calculate the gravitational potential at a point. Requires calculation of :math:`\bar{M}_i`, :math:`\bar{N}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{K}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`, :math:`\bar{P}_{2k}` and :math:`\bar{J}_{i,2k}` for each spheroid (:cpp:func:`concentric_layer::calc_M`, :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar` and :cpp:func:`concentric_layer::calc_Js`) before being called.
	
   .. cpp:function:: double calc_Q(double calc_r, int ind_mu, int ind_layer)

	Function to calculate the rotational potential at a point.
	
   .. cpp:function:: double calc_X(double calc_r, int ind_mu, int ind_layer)

	Function to calculate :math:`U(r, \mu)-U(a_i, 0)` for the shape iteration. Requires calculation of :math:`U(a_i, 0)` before being called.
	
   .. cpp:function:: void calc_Mtot()

	Function to calculate the present mass of the body. Requires calculation of :math:`M_i` for each spheroid (:cpp:func:`concentric_layer::calc_M`) before being called.
	
   .. cpp:function:: void calc_Ltot()

	Function to calculate the total AM of the body. Requires calculation of :math:`I_i` for each spheroid (:cpp:func:`concentric_layer::calc_I`) before being called.
	
   .. cpp:function:: void calc_Mout()

	Function to calculate :math:`M_{\rm out}^i` for each layer. Requires calculation of :math:`M_i` for each spheroid (:cpp:func:`concentric_layer::calc_M`) before being called.
	
   .. cpp:function:: void calc_Lout()

	Function to calculate :math:`L_{\rm out}^i` for each layer. Requires calculation of :math:`I_i` for each spheroid (:cpp:func:`concentric_layer::calc_I`) before being called.
	
   .. cpp:function:: void calc_Js()

	Function to calculate the gravitational moments, :math:`J_{2k}`, for the whole body. Requires calculation of :math:`J_{i, 2k}` for each layer (:cpp:func:`concentric_layer::calc_Js`) before being called.
	
   .. cpp:function:: void calc_Mint_material()

	Function to calculate :math:`M_{{\rm int},i}^j`, the integrated mass of the current material layer, :math:`j`, outside the given spheroid, :math:`i` for each layer (Section :ref:`HUG-sec-Mout`).
	
   .. cpp:function:: void write_binary(std::ofstream& file, int flag_file_format, std::vector<std::string> thermo_var_output)

	Function to write out the structure to a binary file. See Section :ref:`HUG-sec-output`.
	
   .. cpp:function:: void read_binary(std::ifstream& file, int flag_file_format, std::vector<std::string> thermo_var_output)

	Function to read in a structure from a binary file. 

