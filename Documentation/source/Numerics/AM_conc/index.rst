.. Options for setting the rotation rate or AM conservation rate

.. _HUG-sec-AMconc:

Rotation control options
=========================================================================================================


HERCULES has a number of routines to control the rotational state of a planet. 
These routines are applied after the mass control routines.
Since the rotational state feeds back into the structure of the planet, the AM control routines are iterated over, along with the mass control routines, to acquire a self consistent structure. The parameters that control the rotational control regimes are:

``Iteration:flag_Lconc``
    Integer that sets the rotation control routine used.
   
      0: Angular velocity of the body is held constant at that set by ``Planet:omega_rot``.

      1: The angular velocity of the body is updated on each iteration to conserve the angular momentum of the body as set by ``Planet:Ltot``.

``Planet:omega_rot``
    Float. Sets the angular velocity of the body if ``Iteration:flag_Lconc`` is set to 0.

``Planet:Ltot``
    Float. Sets the target angular momentum of the body if ``Iteration:flag_Lconc`` is set to 1.

.. Note::
   In the current version of HERCULES, each layer has a constant rotational velocity, :math:`\omega`, but this may be altered in future versions.



.. toctree::
   :maxdepth: 2
   :caption: Options
	     
   const_omg
   conserve
