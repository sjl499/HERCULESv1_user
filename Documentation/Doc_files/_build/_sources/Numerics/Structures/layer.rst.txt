.. Overview of the concentric layer class used in HERCULES
   

.. _HUG-sec-layer_class:
   
Concentric layer
=========================================================================================================


The :cpp:class:`concentric_layer` class is used to store the parameters for each of the layers/spheroids in a planet and includes functions to calculate properties for a single layer/spheroid. The properties of the layer and spheroid that share an exterior surface are stored in the same structure. 


.. _HUG-tab-concentric_layer_class:

.. cpp:class:: concentric_layer

   Class that contains the properties of a concentric layer/spheroid and functions for manipulating its properties.

   .. cpp:var:: int Nmu

	Number of :math:`mu` points used to describe the surface of the spheroid. Same as in planet class.

	Symbol in theory: :math:`N_{\mu}`

   .. cpp:var:: int kmax

	Maximum value of `k` considered. :math:`2k_{\rm max}` is the maximum spherical harmonic degree included in the calculation. Same as in :cpp:class:`planet` class. 

	Symbol in theory: :math:`k_{\rm max}`

   .. cpp:var:: double omega

	Rotation rate of layer.  

	Symbol in theory: :math:`\omega_i`

   .. cpp:var:: double rho

	Density of concentric spheroid. 

	Symbol in theory: :math:`\delta \rho_i`        

   .. cpp:var:: double M

	Mass of the concentric spheroid. 

	Symbol in theory: :math:`M_i`   

   .. cpp:var:: double V

	Volume of the concentric spheroid. 

	Symbol in theory: :math:`V_i`

   .. cpp:var:: double a

	Equatorial radius of the spheroid. 

	Symbol in theory: :math:`a_i`

   .. cpp:var:: double b

	Polar radius of the spheroid. 

	Symbol in theory: :math:`b_i`

   .. cpp:var:: double I

	Moment of inertia of the spheroid.   

	Symbol in theory: :math:`I_i`

   .. cpp:var:: double Mbar

	Precomputed integral for the spheroid. See Section :ref:`HUG-sec-precalc`. 

	Symbol in theory: :math:`\bar{M}_i`

   .. cpp:var:: std::vector<double> mu

	:math:`\mu` for each of the points on the surface of the spheroid. 

	Symbol in theory: :math:`\mu_j`

   .. cpp:var:: std::vector<double> xi

	Array of :math:`\xi_i` for each :math:`\mu_j` point. 

	Symbol in theory: :math:`\tilde{\xi}_i (\mu_j)`      

   .. cpp:var:: std::vector<double> Js

	The scaled gravitational moments for the spheroid. See Section :ref:`HUG-sec-Js`.

	Symbol in theory: :math:`J_{2k}`

   .. cpp:var:: std::vector< std::vector<double> > Nbar_mu

	Array of  :math:`\bar{N}_{i,2k}` for each of the surface points. 

	Symbol in theory: :math:`\bar{N}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`

   .. cpp:var:: std::vector< std::vector<double> > Kbar_mu

	Array of  :math:`\bar{K}_{i,2k}` for each of the surface points. 

	Symbol in theory: :math:`\bar{K}_{i,2k} (\tilde{\xi}_i (\mu_j), \mu_j)`

   .. cpp:var:: std::vector< std::vector<double> > Nbar_integrand

	Array of the integrand to calculate :math:`\bar{N}_{i,2k}` evaluated at each surface point.   

   .. cpp:var:: std::vector< std::vector<double> > Kbar_integrand

	Array of the integrand to calculate :math:`\bar{K}_{i,2k}` evaluated at each surface point.

   .. cpp:function:: void calc_I(std::vector< std::vector<double> >& Plegendre)

	Function to calculate the moments of inertia, :math:`I_i`, of the spheroid.

   .. cpp:function:: void calc_Mbar(std::vector< std::vector<double> >& Plegendre)

	Function to calculate :math:`\bar{M}_i` for the spheroid.
	
   .. cpp:function:: void calc_M()

	Function to calculate :math:`M_i` for the spheroid. Requires the calculation of :math:`\bar{M}_i` before being called.
	
   .. cpp:function:: void calc_Js(std::vector< std::vector<double> >& Plegendre)

	Function to calculate :math:`\bar{J}_{i,2k}` for the spheroid.
	
   .. cpp:function:: void precalc_Nbar(std::vector< std::vector<double> >& Plegendre)

	Function to precalculate cpp:var:`concentric_layer::Nbar_mu`  and cpp:var:`concentric_layer::Nbar_integrand`.
	
   .. cpp:function:: void precalc_Kbar(std::vector< std::vector<double> >& Plegendre);

	Function to precalculate cpp:var:`concentric_layer::Kbar_mu`  and cpp:var:`concentric_layer::Kbar_integrand`.
	
   .. cpp:function:: double calc_Pbar(int k, double mu_r)

	Function to calculate :math:`\bar{P}_{2k}(\mu_r)`.
	
   .. cpp:function:: double calc_VRegI(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu)

	Function to calculate the gravitational potential for a point in Regime I. Requires calling :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar`, :cpp:func:`concentric_layer::calc_Mbar` and :cpp:func:`concentric_layer::calc_Js` before being called.
	
   .. cpp:function:: double calc_VRegII(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu)

	Function to calculate the gravitational potential for a point in Regime II or III. Requires calling :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar`, :cpp:func:`concentric_layer::calc_Mbar` and :cpp:func:`concentric_layer::calc_Js` before being called.
	
   .. cpp:function:: double calc_VRegIV(std::vector< std::vector<double> >& Plegendre, double calc_r, int ind_mu)
      
	Function to calculate the gravitational potential for a point in Regime IV. Requires calling :cpp:func:`concentric_layer::precalc_Nbar`, :cpp:func:`concentric_layer::precalc_Kbar`, :cpp:func:`concentric_layer::calc_Mbar` and :cpp:func:`concentric_layer::calc_Js` before being called.
	
   .. cpp:function::  double calc_mu_r(double xi_calc, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind)

	Function to calculate :math:`mu_r` for a given point for this spheroid.
	
   .. cpp:function:: std::vector<double> calc_N(std::vector< std::vector<double> >& Plegendre, double mu_r, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind, double xi_cal)

	Function to calculate :math:`N_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling :cpp:func:`concentric_layer::precalc_Nbar` before being called.
	
   .. cpp:function:: std::vector<double> calc_K(std::vector< std::vector<double> >& Plegendre, double mu_r, std::vector<double>::iterator& mu_r_pos, int& mu_r_ind, double xi_cal)

	Function to calculate :math:`K_{i,2k} (\tilde{\xi}_i (\mu), \mu)`. Requires calling :cpp:func:`concentric_layer::precalc_Kbar` before being called.
	
   .. cpp:function:: void write_binary(std::ofstream& file, int flag_file_format)

	Function to write out a layer to a binary file. See Section :ref:`HUG-sec-output`.
	
   .. cpp:function:: void read_binary(std::ifstream& file, int flag_file_format)

	Function to read in a layer from a binary output file. 
  

