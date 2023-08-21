.. Mass conservation by scaling the density of each spheroid by a constant amount - ignoring the EOS
   

Density scaling
=========================================================================================================
.. _sec-mass_conc-rho:
   
This option allows the mass of the body to be conserved by scaling the density of each spheroid.
The density is determined from the EOS for the relevant material using the calculated pressure. The densities of all layers in a given material are then scaled by a constant factor that conserves the mass of that material.
The scaling factors, :math:`\lambda_i`, depend on each other as conserving the mass in one material layer requires knowledge of the density of all concentric spheroids that have a volume that intersects part of the volume of the material layer.
After scaling, the mass of a given material :math:`k` is given by

.. math::
   :label: tempdfgkh358i9

   M_{k}^{\rm mat} =\sum_{i<k}^{\rm material} \lambda_i \sum_{j:i}^{\rm layers}  \delta \rho_j (V_{\rm out}^k - V_{\rm in}^k) +\sum_{i:k}^{\rm layers} \rho_i \lambda_k (V_{i} - V_{\rm in}^k) \, ,

where :math:`M_k^{\rm mat}` is the mass of material layer :math:`k`, :math:`V_{\rm out}^k` and :math:`V_{\rm in}^k` are the volume of the outside and inside spheroids, and :math:`\lambda_k` is the density scaling factor for material :math:`k`. :math:`i:k` indicates the layers that are of material :math:`k`.
We can rewrite this to give

.. math::
   :label: tempsdf396aaf

	   \begin{align}
	   \begin{aligned}
	   \lambda_k = \frac{M_{k}^{\rm mat} -\sum_{i<k}^{\rm material} \lambda_i \sum_{j :i}^{\rm layers}  \delta\rho_j (V_{\rm out}^k - V_{\rm in}^k) }{\sum_{i:k}^{\rm layers} \delta\rho_i  (V_{i} - V_{\rm in}^k)} \, ,
	   \end{aligned}
	   \end{align}

which can be solved sequentially for each :math:`\lambda_k`, starting from the outermost material layer. 
In this way, we require no prior knowledge of the other :math:`\lambda_k` that are yet to be determined. 

The change in the density also feeds back to a change in the pressure structure and hence calculated densities. 
The routine is therefore iterated over as part of the mass and AM control iteration until the convergence criteria are met (see Section~\ref{HUG:sec:convergence}). 

This density scaling preserves the mass of the body, but results in a distortion of the EOS for each material.
This was the approach taken by :cite:t:`Hubbard2013`, as for Jupiter the radius of the planet is better determined than the EOS of helium-hydrogen mixtures. 
However, for other application the distortion of the EOS may not be acceptable. 

