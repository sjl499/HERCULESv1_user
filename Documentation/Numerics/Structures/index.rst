.. Overview of the structures used in HERCULES to organize the code
   
.. _HUG-sec-structures:
   
Class objects
=========================================================================================================

The HERCULES code relies heavily on the object orientated features of C++.
The parameters of the calculation, the planet, individual layers, and EOSs each have their own class. The class for each layer also contains information for the spheroid whose surface defines the outside of the layer.
The variables relevant to each structure are stored within the structure and a series of functions are defined within each structure.
Here, we describe each of these structures.


.. toctree::
   :maxdepth: 2
   :caption: Classes
	     
   params
   planet
   layer
   material
   thermal
