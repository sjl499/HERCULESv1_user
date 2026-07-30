.. Description of the initialization routine from an existing output file
   

From output file
=========================================================================================================
   

The structure can also be initialized by reading in a HERCULES binary output file whose file location is given in the input file.
This is done in the ``initialisation`` function.
The shape, thermodynamic properties and rotational state of the structure are set to be the same as the given start file. :math:`k_{\rm max}`, material EOSs, target mass and AM, :math:`p_{\rm min}`, and run parameters are all maintained from the original input file. If the input and start file have different :math:`k_{\rm max}` values, HERCULES rebuilds the gravitational moments and precomputed integrals using the value from the input file. If the input and start file have different :math:`N_{\mu}` values, HERCULES linearly interpolates each spheroid's :math:`\xi(\mu)` values onto the evenly spaced :math:`\mu` grid from the input file before rebuilding these quantities.
The properties of the planet are then recalculated within the code to ensure consistency. 

.. note::
   At present, the body in the start file is required to have the same :math:`N_{\rm lay}`, :math:`N_{\rm mat}` and :math:`N_{\rm lay}^{\rm mat}` as defined in the input file for the present run.
