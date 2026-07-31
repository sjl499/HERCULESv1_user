.. Overivew of the input file for HERCULES v1

.. _HUG-sec-input-v1:

HERCULES v1 Input format
=========================================================================================================

.. Warning::
   In HERCULES v1, the input file was a custom file type that is now deprecated. The documentation on the original input file is given below.

The main input file for HERCULES, ``HERCULES_input.txt``, is read from the directory in which HERCULES is run. 
This file contains the various parameters that HERCULES needs to initialize a structure and run.
The file is divided into three segments demarcated by ``#`` signs.
The top section is a header containing notes for the user which can be as long as desired and only ends at the first set of ``#``.
The next section contains the run parameters.
The names of the variables are only given for reference and so the order of the parameters in the file is crucial. 
Spaces between the name, the :math:`=` sign, the value for the parameter and the comments are required.
For multiple value parameters the brackets and gaps between values are required.
The last section begins at the second set of ``#`` and contains information about the structure of the planet to be modeled by HERCULES.
The requirements are the same as in the parameters section.

The table below describes the parameters that must be provided in the input file.


.. Use this for html. May need to use the below for latex
.. _HUG-tab-input-v1:
.. table:: HERCULES v1 input file
   :widths: auto

   =============================  ===================================  =========================================================================================================
   Input parameter                Symbol (if applicable)               Description
   =============================  ===================================  =========================================================================================================
   Run parameters
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``run_name``                                                        Name of the run. All output files are labelled with this run name and a string describing the parameters of the run (see Section :ref:`HUG-sec-output`). 
   ``nint_max``                   :math:`n_{\rm int}`                  Maximum number of iterations for both the main iteration and the mass and AM iteration. 
   ``toll``                       :math:`\chi_{\rm toll}`              Desired value of the convergence criterion for both the main iteration and the mass and AM iteration. 
   ``xi_nint_max``                :math:`n_{\rm int}^{\xi}`            Maximum number of iterations allowed for each point in the shape iteration. 
   ``xi_toll``                    :math:`\chi_{\rm toll}^{\xi}`        Scaled update tolerance and scaled equipotential residual tolerance for the legacy shape iteration.
   ``dxi``                        :math:`\delta\xi`                    Step size for calculation of the potential gradient in the shape iteration. Code is generally insensitive to exact value. 
   ``flag_start``                 :math:`\mathcal{F}_{\rm start}`      Start flag (see Section :ref:`HUG-sec-init`). 
   ``start_file``                                                      HERCULES structure file to use to initialize the structure if :math:`\mathcal{F}_{\rm start}=1`. Unused otherwise. 
   ``flag_Mconc``                 :math:`\mathcal{F}_{\rm Mconc}`      Mass control flag (see Section :ref:`HUG-sec-Mconc`). 
   ``flag_Lconc``                 :math:`\mathcal{F}_{\rm Lconc}`      AM control flag (see Section :ref:`HUG-sec-AMconc`). 
   ``omega_param``                :math:`\Omega_i`                     Array of parameters used to set the angular velocity profile if :math:`\mathcal{F}_{\rm Lconc}=1`. 
   ``flag_iter_print``            :math:`\mathcal{F}_{\rm print}`      Flag for whether to print out the structure at every iteration, 1 for yes and 0 for no.
   
   Planet properties
   -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
   
   ``aspect``                     :math:`\mathcal{A}`                  The initial aspect ratio used for the structure if :math:`\mathcal{F}_{\rm start}=0` or 2.
   ``Nlayers``                    :math:`N_{\rm lay}`                  Total number of layers/spheroids. 
   ``Nmaterial``                  :math:`N_{\rm mat}`                  Number of material layers. 
   ``Nmaterial_lay``              :math:`N_{\rm lay}^{\rm mat}`        Array of the number of layers in each material layer. The values must be in a form { :math:`N_{\rm lay}^0`,  :math:`N_{\rm lay}^1`, ...}  with the upper most material layer first. 
   ``Nmaterial_amax``             :math:`a_{\rm mat}`                  The outer equatorial radii of each material layer used in initializing the planet if :math:`\mathcal{F}_{\rm start}=0` or 2. Must be given in the form { :math:`a_{\rm mat}^0`,  :math:`a_{\rm mat}^1`, ...} with the upper most material layer first. Units [m].
   ``material_files``                                                  An array of the EOS files to be read in for each material. Must be given rigidly in the format { file0 ,  file1 , ...} with the upper most material layer first. The space between the file and the comma is required. See Section :ref:`HUG-sec-EOS_files` for a description of EOS files. 
   ``Mass``                       :math:`M_{\rm tar}^i`                An array of the desired masses for each material layer. The masses are used in many initialization and mass control routines. Units [kg]. 
   ``ref_rho``                    :math:`\rho_{\rm ref}`               The reference density for the structure. This is used if :math:`\mathcal{F}_{\rm Mconc}=0` and :math:`\mathcal{F}_{\rm start}=0` to define a constant density for layers in the structure. 
   ``kmax``                       :math:`k_{\rm max}`                  The maximum :math:`k` to use in calculating the structure. This corresponds to a maximum spherical harmonic degree of :math:`2k_{\rm max}`. 
   ``Nmu``                        :math:`N_{\mu}`                      The number of :math:`\mu` points to describe each surface. 
   ``omega_rot``                  :math:`\omega_{\rm rot}`             The corotating angular velocity of the planet, used to set the rotation rate if :math:`\mathcal{F}_{\rm start}=0` and :math:`\mathcal{F}_{\rm Lconc}=0`. 
   ``Ltot``                       :math:`L_{\rm tot}`                  Total angular momentum of the planet. Units [kg m :math:`^2` s :math:`^{-1}`]. 
   ``pmin``                       :math:`p_{\rm min}`                  Pressure at the outside of the outermost surface of the structure. Units [Pa]. 
   
   =============================  ===================================  =========================================================================================================
