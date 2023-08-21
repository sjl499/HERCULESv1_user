.. Test of code performance and parameter sensitivity
   
.. _HUG-sec-testing:   

Code performance
=========================================================================================================
   
:cite:t:`Lock2017` compared the results of HERCULES to the analytical solution of a Maclaurin spheroid, and to previous techniques for calculating the structure of more complex bodies including: small-parameter expansions, the CMS method :cite:`Hubbard2013`, and smoothed-particle hydrodynamics simulations. The results calculated by HERCULES compared well to these other methods and the analytical results. :cite:t:`Lock2017` also explored the dependence of the structure calculated by HERCULES on parameters such as the number of concentric spheroids used, :math:`N_{\rm lay}`, the number of points used to describe each surface, :math:`N_{\mu}`, and the bounding pressure. 

Here, we provide additional sensitivity tests for parameters not considered in :cite:t:`Lock2017` and explore how the runtime of the code varies for different sets of parameters. For these tests we considered Earth-like bodies with isentropic cores and mantles and AM similar to that of the present-day Earth-Moon system, :math:`L_{\rm EM}`. The mantles and cores were modeled as pure forsterite and iron respectively using M-ANEOS EOS :cite:`Melosh2007,Canup2012`. The specific entropies of the mantle and core were chosen to be 6 kJ :math:`\mathrm{K}^{-1}` :math:`\mathrm{kg}^{-1}` and 1.5 kJ :math:`\mathrm{K}^{-1}` :math:`\mathrm{kg}^{-1}` respectively, which corresponds to a hot, substantially vaporized body (see Figure 4 in :cite:t:`Lock2017`). The parameters used for these tests, unless otherwise noted, are given in the table below.

We encourage any users of HERCULES to perform sensitivity tests for their specific problem. The sensitivity and performance tests here are intended only as a guide. 

.. _HUG-tab-ref_params:
.. table:: Default HERCULES parameters for parameter and performance testing.
   :widths: auto
   
   ===============================  =============================================================================================  ===============================
   Parameter                        Value                                                                                          Units                          
   ===============================  =============================================================================================  ===============================
   :math:`n_{\rm int}`              200                                        
   :math:`\chi_{\rm toll}`          :math:`10^{-5}`                        
   :math:`n_{\rm int}^{\xi}`        200                                             
   :math:`\chi_{\rm toll}^{\xi}`    :math:`10^{-10}`                             
   :math:`\delta \xi`               :math:`10^{-2}`                              
   :math:`\mathcal{F}_{\rm start}`  0                                               
   :math:`\mathcal{F}_{\rm Mconc}`  2                                                    
   :math:`\mathcal{F}_{\rm Lconc}`  1                                             
   :math:`\Omega_i`                 { 1, 0, 1.5 }                                    
   :math:`\mathcal{A}`              0.8                                                    
   :math:`N_{\rm lay}`              50                                                         
   :math:`N_{\rm lay}^{\rm mat}`    { 45, 5 }                                                                     
   :math:`a_{\rm mat}`              { :math:`2.3\times10^7`, :math:`4\times10^6` }                                                 m 
   :math:`M_{\rm tar}^i`            { :math:`4.1729748\times 10^{24}`, :math:`1.81499\times 10^{24}` }                             kg 
   :math:`\rho_{\rm ref}`           :math:`10^3`                                                                                   kg m :math:`^{-3}` 
   :math:`k_{\rm max}`              6                                                                                                         
   :math:`N_{\mu}`                  400                                                                                                  
   :math:`L_{\rm tot}`              :math:`3.53 \times 10^{34}`                                                                    kg m :math:`^2` s :math:`^{-1}` 
   :math:`p_{\rm min}`              :math:`10^6`                                                                                   Pa

	 
   ===============================  =============================================================================================  ===============================
   




.. toctree::
   :maxdepth: 2
   :caption: Code performance
	      
   convergence
   speed
   
