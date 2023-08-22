.. Overview of the thermal profile class used in HERCULES
   

Thermal profile
=========================================================================================================

.. _HUG-tab-thermo_profile_class:

.. cpp:class:: thermo_profile

   Class describing the thermal profile for a given material, and containing functions for the manipulation of the same
	       
   .. cpp:var:: int flag_type
		
		Flag for determining the type of thermal profile used

   .. cpp:var:: int Npoints

		Number of points describing the thermal profile

   .. cpp:var:: std::str file_name

		File name (and location) for thermal profile (if used).

   .. cpp:var:: std::vector<double> m

		Integrated mass that defines the thermal profile for some options.

		Symbol in theory: :math:`M_{\rm int}`

   .. cpp:var:: std::vector<double> S

		Entropy points for thermal profile.

		Symbol in theory: :math:`S`

   .. cpp:var:: std::vector<double> rho

		Density points for thermal profile.

		Symbol in theory: :math:`rho`   

   .. cpp:var:: std::vector<double> GPE

		Gravitational potential energy.

		Symbol in theory: :math:`E_{\rm g}`

   .. cpp:var:: std::vector<double> U

		Internal energy.

		Symbol in theory: :math:`E`

   .. cpp:var:: std::vector< double > KE

		Kinetic energy.

		Symbol in theory: :math:`E_{\rm K}`

   .. cpp:var:: std::vector<double> Etot

		Total energy.

		Symbol in theory: :math:`E_{\rm tot}`

   .. cpp:function:: void read_ascii()

		     Read in a thermal profile structure from a given ascii file

   .. cpp:function:: void write_binary(std::ofstream& file, int flag_file_format)

		     Function to write out a thermal profile to a binary file. See Section :ref:`HUG-sec-output`.

   .. cpp:function:: void read_binary(std::ifstream& file, int flag_file_format)

		     Function to read in a thermal profile from a binary output file.

   .. cpp:function:: double calc_S_flag1(double m)

		     Calculate the entropy for a given integrated mass in the routine described in Kleine & Lock XXXXX


