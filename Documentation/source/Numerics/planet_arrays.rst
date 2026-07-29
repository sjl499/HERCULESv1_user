.. Desription of calculation of array of bodies

.. _HUG-sec-mode:

Calculating arrays of bodies
=========================================================================================================


HERCULES has options to either calculate the structure of a single body or to calculate an array of different mass or AM bodies. When calculating an array of bodies, the mass or AM (we will generically term the relevant parameter :math:`X`) is increased or decreased by an amount :math:`\Delta X`. If, at some point, HERCULES fails to find a structure, there is the option to half the step size and continue to attempt to reach the final :math:`X` value specified. The input parameters that control the calculation mode of HERCULES are:

``Main:flag_run_mode``
    This flag sets the run mode for HERCULES

        0: HERCULES calculates the structure of a single body with the properties specified elsewhere in the input file.

        1: HERCULES calculates the structure of an  array of different AM bodies

        2: HERCULES calculates the structure of an array of different mass bodies


``Planet:Ltot``
    Float. If an array of different AM structures is to be calculated (i.e., ``Main:flag_run_mode`` is 1) then the value of this parameter gives the initial angular momentum to start from. For other options, this parameter can be used to set the AM for all bodies if ``Iteration:flag_Lconc`` is 1.

    
``Planet:Mtot``
    Float. If an array of different mass structures is to be calculated (i.e., ``Main:flag_run_mode`` is 2) then the value of this parameter gives the initial mass of each layer for the initial body in the array. For other options, this parameter can be used to set the mass for all bodies if ``Iteration:flag_Mconc`` is 1 or 2.

    
``Planet_array_calc:Xfinal``
    Float. The final value (:math:`X`) of either mass or AM if an array of bodies is to be calculated (i.e., ``Main:flag_run_mode`` is 1 or 2).

    
``Planet_array_calc:Xstep``
    Float. The initial step size (:math:`\Delta X`) to be used in calculating an array of bodies if ``Main:flag_run_mode`` is set to 1 or 2.

   

``Planet_array_calc:Ndiv_Xstep``
    Integer. The number of times that the step size should be halved to attempt to reach the requested final value of :math:`X`. Each time the step size is reduced, the iteration routine restarts from the previous converged structure.


``Planet_array_calc:flag_array_toll``
    Integer. Flag as to whether to use different initial convergence tolerances when calculating an array of structures. If 1, the convergence tolerances for structures will be initially taken from inputs ``Planet_array_calc:toll_array`` and ``Planet_array_calc:xi_toll_array`` for the mass/AM iteration and shape iteration, respectively. During these initial steps, ``xi_toll_array`` is used for both the shape residual and the scaled-update diagnostic. If HERCULES fails to converge or crashes and the step size is reduced (which occurs in cases when ``Planet_array_calc:Ndiv_Xstep`` :math:`>0`), the tolerances revert to those specified by ``Iteration:toll``, ``Iteration:xi_toll``, and ``Iteration:xi_residual_toll``. In this case, the last stable structure that HERCULES successfully calculated is recalculated with the new tolerances before the array calculation continues, using the newly calculated structure as the initial guess. This option is useful when calculating the limits of a potential class of structures, such as identifying the corotation limit :cite:`Lock2017`.

    0: No change in tolerance during array calculation.

    1: Different tolerances are used before any reduction in step size.
    

``Planet_array_calc:toll_array``
    Float. If ``Planet_array_calc:flag_array_toll`` is 1, convergence tolerance for the mass/AM iteration used when calculating an array of structures before any reduction in step size.


``Planet_array_calc:xi_toll_array``
    Float. If ``Planet_array_calc:flag_array_toll`` is 1, scaled residual tolerance and update diagnostic tolerance for the shape iteration before any reduction in step size.
   
