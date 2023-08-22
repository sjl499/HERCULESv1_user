.. Overview of the materials class used in HERCULES

.. _HUG-sec-EOS_class:

EOS/material class
=========================================================================================================

.. doxygenclass:: EOS
   :project: hercules
   :members:
   :undoc-members:

.. Fish

   .. _HUG-tab-EOS_class:

   .. cpp:class:: EOS2

   Contains the information needed for a material EOS in HERCULES.
   
   .. cpp:var:: std::string std_fname
		
	Name and location of EOS file used. If more than one SESAME file are provided this is the standard format file.
	
   .. cpp:var:: std::string ext_fname

	Name and location of an extended output SESAME EOS file if needed.
	
   .. cpp:var:: int flag_EOS

	Flag as to which EOS option to use (see Section :ref:`HUG-sec-EOS`).
	
   .. cpp:var:: int flag_ext

	Flag as to whether an extended EOS is provided
	
   .. cpp:var:: int EOS_type

	Flag for the type of EOS used. See Sections :ref:`HUG-sec-thermo` and :ref:`HUG-sec-EOS_files`.
	
   .. cpp:var:: int flag_interp

	Flag to determine which routine to use to interpolate between EOS points. Used in some EOS options.
	
   .. cpp:var:: double rho_interp_min

	Density cutoff between different interpolation routines, used in some EOS options

   .. cpp:var:: int Ndata

	Number of EOS points in primary direction of EOS.
	
   .. cpp:var:: int Ndata2

	If used in EOS, number of EOS points in secondary direction. 

   .. cpp:var:: std::vector<double> p

	Pressure for EOS points for 1D EOSs. 

	Symbol in theory: :math:`p`                                                
   .. cpp:var:: std::vector<double> rho

	Density for EOS points for 1D EOSs. 

	Symbol in theory: :math:`\rho`                                             
   .. cpp:var:: std::vector<double> T

	Temperature for EOS points for 1D EOSs. 

	Symbol in theory: :math:`T`
	
   .. cpp:var:: std::vector<double> S

	Entropy for EOS points for 1D EOSs.

	Symbol in theory: :math:`S`
        
   .. cpp:var:: std::vector< std::vector<double> > parr

	Pressure array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > rhoarr

	Density array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > Tarr

	Temperature array for 2D EOS. 

   .. cpp:var:: std::vector< std::vector<double> > Sarr

	Entropy array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > Earr

	Internal energy array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > carr

	Sound speed for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > Farr

	Helmholtz free energy array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > cvarr

	Heat capacity array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<int> > KPAflag_arr

	Array of KPA flags for some 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<int> > MDQflag_arr

	Array of MDQ flags for some 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > parrT

	Transpose of pressure array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > rhoarrT

	Transpose of density array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > TarrT

	Transpose of temperature array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > SarrT

	Transpose of entropy array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > EarrT

	Transpose of internal energy array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > carrT

	Transpose of sound speed for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > FarrT

	Transpose of Helmholtz free energy array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<double> > cvarrT

	Transpose of heat capacity array for 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<int> > KPAflag_arrT

	Transpose of array of KPA flags for some 2D EOS.
	
   .. cpp:var:: std::vector< std::vector<int> > MDQflag_arrT

	Transpose of array of MDQ flags for some 2D EOS.


   .. cpp:function:: read_EOSfile(std::string std_file_name, std::string ext_file_name)

	Read in a HERCULES EOS file into the :cpp:struct:`EOS` structure.
	
   .. cpp:function:: write_binary(std::ofstream& file, int flag_file_format)

	Function to write out a layer to a binary file. See Section :ref:`HUG-sec-output`.
	
   .. cpp:function:: read_binary(std::ifstream& file, int flag_file_format)

	Function to read in an EOS from a binary output file.
	
   .. cpp:function:: calc_var(std::vector<double> var, std::vector<std::string> var_in, std::vector<std::string> var_out)

	Calculate thermodynamics properties from other properties



