.. Test of code for parameter sensitivity
   
   

Parameter sensitivity
=========================================================================================================

:numref:`HUG-fig-test_toll` shows the fractional absolute error of bodies calculated with different convergence tolerances for the main iteration, :math:`\chi_{\rm toll}`. As expected, the difference in key properties between each run and a reference run with a high :math:`\chi_{\rm toll}` is of the same order as the chosen :math:`\chi_{\rm toll}`.


.. _HUG-fig-test_toll:
.. figure:: ../../Figures/Test_toll.png
   :align: left

   Testing of sensitivity to :math:`\chi_{\rm toll}`. Fractional difference relative to a reference run with :math:`\chi_{\rm toll}=10^{-9}`.
   

:numref:`HUG-fig-test_xi_toll` shows the fractional absolute error of bodies calculated with different convergence tolerances for the shape iteration, :math:`\chi_{\rm toll}^{\xi}`. The results are weakly dependent on :math:`\chi_{\rm toll}^{\xi}` for the range of parameters we considered.

.. _HUG-fig-test_xi_toll:
.. figure:: ../../Figures/Test_xi_toll.png
   :align: left

   Testing of sensitivity to :math:`\chi_{\rm toll}^{\xi}`. Fractional difference relative to a reference run with :math:`\chi_{\rm toll}^{\xi}=10^{-15}`.

Figures :numref:`HUG-fig-test_kmax` and :numref:`HUG-fig-test_kmax1` show the fractional absolute error of bodies calculated including different numbers of spherical harmonic degrees, :math:`2k_{\rm max}`, for two different numbers of surface points. The results for the body we consider are not strongly dependent on the maximum spherical harmonic degree above :math:`k_{\rm max}=6`.

.. _HUG-fig-test_kmax:
.. figure:: ../../Figures/Test_kmax.png
   :align: left

   Testing of sensitivity to :math:`k_{\rm max}`. Fractional difference relative to a reference run with :math:`k_{\rm max}=16`.

.. _HUG-fig-test_kmax1:
.. figure:: ../../Figures/Test_kmax_1.png
   :align: left
	   
   Testing of sensitivity to :math:`k_{\rm max}` for a body calculated using :math:`N_{\mu}=2000`. Fractional difference relative to a reference run with :math:`k_{\rm max}=16`.
   

:numref:`HUG-fig-test_dxi` shows the fractional absolute error of bodies calculated using different :math:`\delta\xi`. The results are very weakly dependent on :math:`\delta\xi` for the range of parameters we considered.

.. _HUG-fig-test_dxi:
.. figure:: ../../Figures/Test_dxi.pdf
   :align: left

   Testing of sensitivity to :math:`\delta \xi`. Fractional difference relative to a reference run with :math:`\delta \xi = 10^{-7}`.
   

:numref:`HUG-fig-test_ICr` and :numref:`HUG-fig-test_ICA` show the fractional absolute error of bodies calculated using different initial structures, determined by the initial radius of the starting body :math:`a_0` and the initial aspect ratio :math:`\mathcal{A}`. The results are somewhat dependent on the starting structure. This is likely due to the fact that for different starting structures the final radial distribution of the spheroids varies. 

.. _HUG-fig-test_ICr:
.. figure:: ../../Figures/Test_ICr.png
   :align: left

   Testing of sensitivity to the initial :math:`a_0`. Fractional difference relative to a reference run with an initial :math:`a_0 = 25 \times 10^{6}` m.

.. _HUG-fig-test_ICA:
.. figure:: ../../Figures/Test_ICa.png
   :align: left
	   
   Testing of sensitivity to the initial :math:`\mathcal{A}`. Fractional difference relative to a reference run with an initial :math:`\mathcal{A}=1`.
  
