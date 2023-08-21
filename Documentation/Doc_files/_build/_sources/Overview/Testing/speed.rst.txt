.. Test of code performance
   
   

Runtime scaling
=========================================================================================================

The figures below show the run time for bodies calculated using different: numbers of concentric spheroids, :math:`N_{\rm lay}`; numbers of points to describe each surface, :math:`N_{\mu}`; main iteration tolerances, :math:`\chi_{\rm toll}`; and maximum spherical harmonic degrees, :math:`2k_{\rm max}`. The run time of HERCULES scales relatively well in all cases.


.. _HUG-fig-run_time_Nlay:

.. figure:: ../../Figures/Run_time_Nlay.png

   Dependence of run time on :math:`N_{\rm lay}`. The data is given in black, with a linear fit in blue and a power law fit with an exponent of 2.2 in green.

.. _HUG-fig-run_time_Nmu:
.. figure:: ../../Figures/Run_time_Nmu.png
	    
   Dependence of run time on :math:`N_{\mu}`. The data is given in black, with a linear fit in blue and a power law fit with an exponent of 1.24 in green.

.. _HUG-fig-run_time_toll:
.. figure:: ../../Figures/Run_time_toll.png
	    
   Dependence of run time on :math:`\chi_{\rm toll}`. The data is given in black with a linear fit for the data below :math:`\log_{10}(\chi_{\rm toll})=-4` in blue.


.. _HUG-fig-run_time_kmax:
.. figure:: ../../Figures/Run_time_kmax.png
	    
   Dependence of run time on :math:`k_{\rm max}`. The data is given in black, with a linear fit in blue and a power law fit with an exponent of 1.67 in green.
