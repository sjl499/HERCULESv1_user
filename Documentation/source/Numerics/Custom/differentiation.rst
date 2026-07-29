.. Differentiation with unequal separation of points
   

Custom differentiation routine
=========================================================================================================
   
The standard expressions for numerical differentiation break down when the space between points is uneven.
Fortunately, it is still possible to make an expression for the derivative that is accurate up to second order.
I have not found a reference for this expression so I give the derivation here for future reference.
Starting from the Taylor expansion of a function at a point:

.. math::
   :label: temp349qusfkma
      
	   \begin{align}
	   f(x+h)=f(x)+hf'(x)+\frac{h^2}{2}f''(x) + O(h^3) \,,
	   \end{align}

we use the expansion at two separate points to write

.. math::
   :label: temp398ruolskaf
      
	   \begin{align}
	   h_2^2 f(x+h_1)-h_1^2 f(x+h_2)=h_2^2 f(x)- h_1^2 f(x) + h_1 h_2^2 f'(x) - h_2 h_1^2 f'(x)  + O(h_i^3) \,.
	   \end{align}

This can be rearranged to give

.. math::
   :label: temp359uasjfm
      
	   \begin{align}
	   f'(x)=\frac{ h_2^2 [ f(x+h_1)-f(x) ] + h_1^2 [f(x) - f(x+h_2) ]}{h_1 h_2 (h_2-h_1)} \,.
	   \end{align}

This expression reduces to the normal centered difference, backward and forward difference formulae with the correct choice of :math:`h_1` and :math:`h_2`. 
We use this expression in HERCULES to find the pressure gradient, as the spacing of the surfaces of the spheroids can be unequal.
This calculation is implemented by the ``VecDoub::VecGrad2`` routine, declared in ``vector_operations.h`` and defined in ``vector_operators.cc``.
