.. Calculation of pressure from potential gradient

.. _HUG-sec-press_calc:
   
Calculation of pressure
=========================================================================================================

.. \label{HUG:sec:press_calc}

The pressure in the structure is calculated assuming hydrostatic equilibrium. 
Given that each of the layers is of constant density, the pressure at the top of a layer can be calculated as follows :cite:`Hubbard2013`:

.. math::
   :label: HUG-eqn-press
	   
      \begin{align}
      p_i=p_{i-1}+\rho_{i-1}\left[ U(a_i, 0) - U(a_{i-1}, 0) \right ] \,.
      \end{align}

In HERCULES, the pressure at the surface of the outermost spheroid is specified, :math:`p_0=p_{\rm min}`, and so the pressure at the top of all subsequent layers can be determined sequentially.
The pressure at the centre of the body is given by

.. math::
   :label: tempe58sdfhkjae
	   
      \begin{align}
   p_{\rm core}=p_{N_{\rm lay}-1}+\rho_{N_{\rm lay}-1}\left[ U(0, 0) - U(a_{N_{\rm lay}-1}, 0) \right ]\,.
      \end{align}

which is calculated for reference and used for some convergence criteria (see Section~\ref{HUG:sec:convergence}).

To calculate the density, we use an approximation for the pressure in the middle of the layer by taking the average of the pressure at the top and bottom of the layer. This approximation amounts to assuming that the variation in potential is linear within each layer. The assumption of linear potential is a reasonably good one in most cases. 
