.. Mass conservation by scaling the outer radius of each material layers
   

Radius/volume scaling
=========================================================================================================
   

If ``Iteration:flag_Mconc`` is 2, HERCULES conserves the mass of each material layer, as set by ``Planet:Mass``, by scaling the radius of all concentric layers within a material layer. 
For this routine the density of each layer is determined self consistently from the pressure, thermal profile, and EOS.
The equatorial radius of each spheroid in a material is then scaled by a constant factor to maintain the mass of that material layer.
As for the :ref:`density scaling routine <sec-mass_conc-rho>`, we calculate the required scaling factors by considering the mass of a material layer after scaling:

.. math::
   :label: temp353498234i
   
   \begin{align}
   \begin{aligned}
   M_{k}^{\rm mat} =\sum_{i<i_{\rm out}^k} \delta\rho_i(\lambda_k V_{\rm out}^k -\lambda_{k+1} V_{\rm in}^k) +\sum_{i_{\rm out}^k\le i<i_{\rm in}^k} \delta \rho_i(\lambda_k V_{i} -\lambda_{k+1} V_{\rm in}^k) \, ,
   \end{aligned}
   \end{align}

where :math:`M_k^{\rm mat}` is the mass of material layer :math:`k`, :math:`i_{\rm out}` is the index of the outermost layer in material layer :math:`k`, :math:`i_{\rm in}^k` is the index of the shell on the inside boundary of material layer :math:`k` (note that this layer is not of  material :math:`k`), :math:`V_{\rm out}^k` and :math:`V_{\rm in}^k` are the volume of the outside and inside spheroids, and :math:`\lambda_k` is the volume scaling factor for material :math:`k` which applies to the volume of the spheroids inside material layer :math:`k`. 
Rewriting this expression:

.. math::
   :label: temp45sdu1qdhn
	   
	   \begin{align}
	   \begin{aligned}
	   M_{k}^{\rm mat} = \lambda_k \left ( \sum_{i<i_{\rm out}^k} \delta\rho_i  V_{\rm out}^k +\sum_{i_{\rm out}^k\le i<i_{\rm in}^k} \rho_i V_{i}\right )  -\lambda_{k+1} \left ( \sum_{i<i_{\rm out}^k} \delta\rho_i V_{\rm in}^k +\sum_{i_{\rm out}^k\le i<i_{\rm in}^k} \rho_i V_{\rm in}^k \right ) \, ,
	   \end{aligned}
	   \end{align}

which can be rearranged to give

.. math::
   :label: tempdkjf3487sd
	   
	   \begin{align}
	   \begin{aligned}
	   \lambda_k = \frac{ M_{k}^{\rm mat}+ \lambda_{k+1} \left ( \sum_{i<i_{\rm in}} \rho_i V_{\rm in}^k  \right )}{ \left ( \sum_{i<i_{\rm out}} \rho_i  V_{\rm out}^k +\sum_{i_{\rm out}\le i<i_{in}} \rho_i V_{i}\right ) } \, .
	   \end{aligned}
	   \end{align}

We can then solve for each :math:`\lambda_{k}` sequentially from the inside out, as for the innermost material

.. math::
   :label: temp5329djf
	   
	   \begin{align}
	   \begin{aligned}
	   \lambda_{N_{\rm mat}-1}= \frac{ M_j^{\rm mat}}{ \left ( \sum_{i<i_{\rm out}^{j}} \rho_i  V_{\rm out}^{j} +\sum_{i_{\rm out}^j\le i<i_{\rm in}^j} \rho_i V_{i}\right ) } \,,
	   \end{aligned}
	   \end{align}

where :math:`j=N_{\rm mat}-1`, which requires no prior knowledge of the other :math:`\lambda`.

The volume scaling is applied by scaling the equatorial radius, :math:`a`.
The scaled :math:`a_i`, :math:`a_i'`, are given by 

.. math::
   :label: HUG-eqn-a_scaling
	   
	   \begin{align}
	   \begin{aligned}
	   a'=\lambda^{\frac{1}{3}} a \,.
	   \end{aligned}
	   \end{align}

Each of the spheroids in the body are then given the new scaled equatorial radii, and hence polar radii, but their shape remains unchanged. 
This routine conserves mass but must be iterated over to give density and pressure profiles that are consistent with the EOS.

In some cases, the difference in scaling factors between material layers causes the surface of spheroids to change radial order i.e., :math:`a_{i-1}` can be less than :math:`a_{i}`. 
Such an arrangement is not acceptable in HERCULES.
The radii of any crossing spheroids are altered sequentially from the outside inwards so that

.. math::
   :label: temp354udf897
	   
	   \begin{align}
	   a_i=a_i'+1.005 \times (a_i'-a_{i-1}') \,.
	   \end{align}

where :math:`a_i'` are the equatorial radii calculated from scaling the spheroids as described above.
A single crossing surface can cause several spheroids to have their radii altered which is done sequentially from the outside inwards.

Similarly, the routine ensures there are not large gaps between the surface of spheroids at the contact between material layers. 
If the gap between the outermost layer of one material and the innermost layer of the next is greater than 5% more than the  spacing in the upper material, the equatorial radii of spheroids whose surfaces are in the upper material layer are altered. 
The radii of all the relevant spheroids are decreased such that the gap between the bounding spheroids is the same as the spacing of spheroids in the upper layer.

When the radii of the spheroids must be changed from their calculated positions from Equation :eq:`HUG-eqn-a_scaling`, mass is not conserved on that iteration step. 
Over several iterations the structure will come to an arrangement where radii scaling corrections are not necessary and mass conservation is achieved.


