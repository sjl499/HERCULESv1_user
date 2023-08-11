.. Option for keeping a constant rotation rate
   

Constant rotation rate
=========================================================================================================
   

When ``Iteration:flag_Mconc`` is 0, the rotation rate of the planet is not changed during the calculation. If ``Initialization:flag_start`` is 0, the angular velocity is set at the value given by ``Planet:omega_rot``. If ``Initialization:flag_start`` is 1, the angular velocity is kept at that of the original start file. 

