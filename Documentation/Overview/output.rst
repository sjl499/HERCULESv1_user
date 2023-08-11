.. Overview of output format
   

.. _HUG-sec-output-inline:

Understanding the output
=========================================================================================================

HERCULES can print runtime updates to the command line and produces output files that describe the structure of the body, either at each itteration step or the final solution. The structure of the output files are described in full in Section :ref:`HUG-sec-output` and there is a python package to aid in processing the results of simulations. The command line output is relatively self explanatory. 
During the initialization sequence, the inputs passed to the code are confirmed and lines are printed describing the stages the code has reached. 
During the iteration procedure, after completing each iteration, the progress in convergence and basic properties of the planet are printed. 
Convergence information is printed for both the main iteration and the mass/AM iteration,
The properties that are printed out differ between the two iterations and are described in header lines  at the start of each iteration.
If an array of planets is being calculated, the progress of the array calculation is also output. 
