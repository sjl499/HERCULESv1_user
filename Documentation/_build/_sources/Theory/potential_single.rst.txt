.. Potential for single spheroid
   Part of theory
   
=========================================================================================================
Potential due to single constant-density spheroid
=========================================================================================================

Here we extend the work of :cite:t:`Kong2013` to consider the potential both within and without an oblate spheroid. The gravitational potential at a point, :math:`\Phi(r, \mu, \phi)`, due to a body is given by

.. math::
   :label: temp245745
	    
   \Phi(r, \mu, \phi) = G \int_{\mathcal{V}} \frac{\rho(r', \mu', \phi') \mathrm{d}V' }{ | \vec{r} - \vec{r}' |} \, ,
  

where :math:`(r, \theta, \phi)` are the standard spherical coordinates: radius, angle from the rotation axis, and angle in the equatorial plane. :math:`\mu=\cos{(\theta)}` for :math:`\theta` between 0 and :math:`\pi/2`. :math:`\vec{r}` is the position vector at the point :math:`(r, \mu, \phi)`, :math:`\vec{r}'=(r', \mu', \phi')` is the position vector of the mass described by the density distribution :math:`\rho(r', \mu', \phi')`. :math:`G` is the gravitational constant, :math:`V` is volume, and :math:`\mathcal{V}` is the volume in which there is mass. Note that previous studies have typically used :math:`V` for gravitational potential, but here we use :math:`\Phi` to avoid confusion with volume.
We can expand the denominator in terms of spherical harmonics depending on the relative magnitude of :math:`r` and :math:`r'` (Equations 9 and 10 in :cite:t:`Kong2013`). Here we will only consider axisymmetric bodies for which 

.. math::
   :label: temp24574dkfjh
	   
   \frac{1}{ | \vec{r} - \vec{r'} |} = \begin{cases}
   \sum_{l=0}^{\infty}  \frac{ \left(r' \right )^l}{r^{l+1}} P_l(\mu) P_l(\mu')   & \mathrm{when}  \; \; r > r' \\
   \sum_{l=0}^{\infty}  \frac{ r^l}{\left ( r' \right )^{l+1}} P_l(\mu) P_l(\mu')   &  \mathrm{when} \; \; r < r' 	\; \; ,
   \end{cases}
   
   
where :math:`P_l(\mu)` is the Legendre polynomial of degree :math:`l`.
The expression for the potential therefore changes depending on the position at which we are trying to calculate the potential relative to the body. 

:cite:t:`Kong2013` derived expressions for the potential in the exterior of a Maclaurin spheroid of constant density. 
Here we will consider the potential both inside and outside of a constant density body with a more general shape, the only condition being that the radius of the surface of the body is increasing monotonically from the pole to the equator.  

We consider four regimes for calculating the potential: :math:`r\leq b`; :math:`b<r<a` with the evaluation point within the body; :math:`b<r<a` with the evaluation point outside the body; and :math:`r\geq a` (see :numref:`sup-fig-Regimes`).
Note that these regimes are not the same as the domains used by :cite:t:`Kong2013`. We consider each of the regimes for calculating the potential for a body of uniform density, :math:`\rho`, in turn.
This body is assumed to be rotationally symmetric and symmetric across the equatorial plane.
Additionally, the expressions given here assume that the radius of the surface of the body is monotonically increasing from pole to equator, but there is no requirement for the body to be a Maclaurin spheroid as in :cite:t:`Kong2013`.

.. _sup-fig-Regimes:
.. figure:: ../Figures/HERCULES_regime_diagram2.png
   :align: left

   \- Schematic of the four regimes for calculating the potential of a constant density spheroid, see text for details. Black solid line shows a cross section through the spheroid, with the rotation axis vertical. The equatorial radius, :math:`a`, and polar radius, :math:`b`, are labeled. The point at which the potential is being evaluated, :math:`(r,\mu)`, is marked by the point at the end of the dashed line. The dashed circle indicates the locus of all other points with a radius :math:`r` from the origin, O. The points on the spheroid where the radius of the surface is equal to :math:`r`, i.e. :math:`\tilde{r}(\mu)` where :math:`\mu=\pm \mu_r`, are labelled A and B.


_________________________________________________
Regime I: :math:`r\leq b`
_________________________________________________
..
   \label{HUG:sec:R1}

The first regime is that for calculating the potential at a point within the spheroid, where the volume interior to the radius :math:`r` is all within the spheroid. 
This case was considered by :cite:t:`Hubbard2013` but we rederive it here.
In this regime the potential is a sum of two terms: the first due to the mass within a sphere with radius :math:`r`; and the second an integral over the mass in the ellipsoidal shell exterior to :math:`r`.
Assuming that the body is axisymmetric and symmetrical relative to the equatorial plane, the potential function can be written as

.. math::
   :label: temp24574dfls
	   
   \begin{align}
   \begin{aligned}
   {} & \Phi^I(r,\mu)= \frac{4\pi}{3} \rho G r^2 
   + 2\pi \rho G \int_{-1}^{1} \int_{r}^{\tilde{r} (\mu')} \left [ \sum_{l=0}^{\infty} \frac{r^{l}}{(r')^{l+1}} P_{l}(\mu)P_{l}(\mu') (r')^2 \mathrm{d}r' \right ] \mathrm{d}\mu' \,,
     \end{aligned}
     \end{align}

    
     
where :math:`\rho` is the density of the spheroid and :math:`\tilde{r}(\mu)` is the radius of the surface of the body at :math:`\mu`.
Using the symmetry properties of the integrals, the expression simplifies to

.. math::
   :label: temp24sdfkj5745
	   
   \begin{align}
   \begin{aligned}
   {} & \Phi^I(r,\mu)=  4\pi \rho G \left \{ \frac{r^2}{3} \right. 
   \left. + \int_{0}^{1} \int_{r}^{\tilde{r}(\mu')} \left [ \sum_{k=0}^{\infty} \frac{r^{2k}}{(r')^{2k+1}} P_{2k}(\mu)P_{2k}(\mu') (r')^2 {\rm d}r' \right ] {\rm d}\mu' \right \} \,.
   \end{aligned}
   \end{align}
   

Now we integrate over the radial direction, considering the :math:`k=0,1` terms separately

.. math::
   :label: temp24574dfkjh5
	   
   \begin{align}
   \begin{aligned}
   \Phi^I(r,\mu) =    4\pi \rho G  {} & \left \{ \frac{r^2}{3} \right .  \left . + \frac{1}{2} \int_{0}^{1} \left [ (\tilde{r}(\mu'))^2 - r^2 \right ] {\rm d}\mu' \right . \\
   & \left. + r^2 P_{2}(\mu)  \int_{0}^{1} \left [ \ln \left ( \frac{\tilde{r}(\mu')}{r}\right ) P_{2}(\mu') \right ] {\rm d}\mu' \right . \\
   & \left. + \sum_{k=2}^{\infty} \frac{r^{2k} P_{2k}(\mu)}{2-2k}  \int_{0}^{1} \left [ (\tilde{r}(\mu'))^{\, 2-2k} - r^{\, 2-2k} ) P_{2k}(\mu')  \right ] {\rm d}\mu'  \right \} \,.
   \end{aligned}
   \end{align}
   

This is similar in form to the expression found in :cite:t:`Kong2013` for Regimes II and III. 
Therefore we use notation similar to that of :cite:t:`Kong2013` and rewrite

.. math::
   \begin{align}
   \begin{aligned}
   \Phi^I(r,\mu) = \frac{4\pi}{3} \rho G r^2  {} & + \frac{G M}{r} \left [ \left ( \frac{r}{a} \right ) N_0(\xi, 1) \right. \left. -  \left ( \frac{r}{a} \right )^3 N_2(\xi,1) P_2(\mu) \right . \\
   & \left . - \sum_{k=2}^{\infty}  \left ( \frac{r}{a} \right )^{2k+1} N_{2k}(\xi,1) P_{2k}(\mu) \right ] \,,
   \end{aligned}
   \end{align}
   :label: temp_10234
   

where

.. math::
   \begin{align}
   \begin{aligned}
   M= \frac{4 \pi \rho}{3}  \int_{0}^{1} \left [ \tilde{r}(\mu') \right ]^3 {\rm d}\mu'  = \frac{4 \pi \rho}{3} a^3  \int_{0}^{1} \left [ \tilde{\xi}(\mu') \right ]^3 {\rm d}\mu' \,
   \end{aligned}
   \end{align}
   :label: HUG-eqn-1lay_M 

is the mass of the spheroid,

.. math::
   :label: HUG-eqn-1lay_N0
	   
   \begin{align}
   & \begin{aligned}
   N_0(\xi,\mu_r)  {} &=  \left (  \frac{3}{2} \right ) \frac{ \int_{0}^{\mu_r} \left [ (\tilde{\xi}(\mu'))^2 - \xi^2 \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi}(\mu') \right ]^3 {\rm d}\mu' } \,, 
   \end{aligned}
   \end{align}
   

.. math::
   :label: HUG-eqn-1lay_N1
	   
   \begin{align}
   & \begin{aligned}
   N_2(\xi,\mu_r) {} &= - \frac{ 3 \int_{0}^{\mu_r} \left [ \ln \left ( \tilde{\xi}(\mu') / \xi \right ) P_2(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi}(\mu') \right ]^3 {\rm d}\mu' } \,,
   \end{aligned}
   \end{align}
   

and

.. math::
   \begin{align}
   & \begin{aligned}
   N_{2k}(\xi,\mu_r) {} & =  -\left ( \frac{3}{2k-2} \right )  \frac{ \int_{0}^{\mu_r} \left [ \left ( \xi^{\, 2-2k} - (\tilde{\xi}(\mu'))^{\, 2-2k} \right ) P_{2k}(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi}(\mu') \right ]^3 {\rm d}\mu' }  \;\;\;   \textrm{for} \; k \ge 2 \,.
   \end{aligned}
   \end{align}
   :label: HUG-eqn-1lay_N2k

:math:`\tilde{\xi}(\mu)=\tilde{r}(\mu)/a` is the normalized radius on the surface of the body, :math:`\xi=r/a` is the normalized radius at which we are calculating the potential, and :math:`a` is the equatorial radius of the spheroid. We define :math:`N_2` with the opposite sign from that used in \cite{Kong2013} to be consistent with the definition of :math:`N_{2k}`. This definition makes the expression for regimes II and III simpler.

The notation used here is similar to :cite:t:`Kong2013`, but not exactly the same. :cite:t:`Kong2013` use :math:`\xi_0=r/a` (which we denote :math:`\xi`) and use :math:`\xi(\mu)` to denote the normalized radius at a point on the surface for which we have used :math:`\tilde{\xi}(\mu')`.
We feel that the notation used in :cite:t:`Kong2013` is confusing when considering multiple spheroids and so have adopted this new notation for clarity.

__________________________________________________
Regime II: interior point with :math:`b<r<a`
__________________________________________________
..
   \label{HUG:sec:R2}

This case is the same as that considered by :cite:t:`Kong2013`, but with the point at which the potential is being calculated within the body.
However, the location of the evaluation point relative to the surface does not change the expression for the potential in this regime and

.. math::
   \begin{align}
   \begin{aligned}
   \Phi^{II}(r,\mu) = {}  & 2\pi \rho G \int_{-\mu_r}^{+\mu_r} \int_0^r \left [ \sum_{l=0}^{\infty} \frac{(r')^l}{r^{l+1}} P_l(\mu)P_l(\mu') (r')^2 {\rm d}r' \right ] {\rm d}\mu' \\
   & + 2\pi \rho G \int_{-\mu_r}^{+\mu_r} \int_{r}^{\tilde{r}(\mu')} \left [ \sum_{l=0}^{\infty} \frac{r^l}{(r')^{l+1}} P_l(\mu)P_l(\mu') (r')^2 {\rm d}r' \right ] {\rm d}\mu' \\
   & +2\pi \rho G \int_{\mu_r}^{1} \int_0^{\tilde{r}(\mu')} \left [ \sum_{l=0}^{\infty} \frac{(r')^l}{r^{l+1}} P_l(\mu)P_l(\mu') (r')^2 {\rm d}r' \right ] {\rm d}\mu' \\
   & +2\pi \rho G \int_{-1}^{-\mu_r} \int_0^{\tilde{r}(\mu')} \left [ \sum_{l=0}^{\infty} \frac{(r')^l}{r^{l+1}} P_l(\mu)P_l(\mu') (r')^2 {\rm d}r' \right ] {\rm d}\mu' \,. 
   \end{aligned}
   \end{align}
   :label: HUG-eqn-Kong15

:math:`\mu_r=\cos\, \theta_r` (:numref:`sup-fig-Regimes`) is the value of :math:`\mu` for which the observation radius and the surface intersect, i.e. :math:`\tilde{r}(\mu_r)=r`, in the upper hemisphere.
This can be integrated to give

.. math::
   :label: HUG-eqn-RegII
      
   \begin{align}
   \begin{aligned}
   \Phi^{II}(r,\mu) = \frac{G M}{r}  {} & \left \{ \left [ 1 - K_0(\xi, \mu_r) + \left ( \frac{r}{a} \right ) N_0 (\xi, \mu_r) \right ] \right . \\
   & \left . - \sum_{k=1}^{\infty} \left [   \left (\frac{r}{a} \right )^{ \, 2 k + 1} N_{2k}(\xi, \mu_r) \right . \right. \left.\left.  + \left (\frac{a}{r} \right )^{2 k} (J_{2k}- K_{2k}(\xi, \mu_r) )\right ] P_{2k}(\mu) \right \} \,,
   \end{aligned}
   \end{align}
   

where

.. math::
   \begin{align}
   & \begin{aligned}
   K_0(\xi,\mu_r)  {} &=   \frac{ \int_{0}^{\mu_r} \left [ (\tilde{\xi}(\mu'))^3 - \xi^3 \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi}(\mu') \right ]^3 {\rm d}\mu' } \,,
   \end{aligned} \\[4ex]
   \end{align}
   :label: HUG-eqn-1lay_K0 
   
.. math::
   \begin{align}
   & \begin{aligned}
   K_{2k}(\xi,\mu_r) {} &= - \left ( \frac{3}{2k+3} \right ) \frac{ \int_{0}^{\mu_r} \left [ \left ( (\tilde{\xi}(\mu'))^{\, 2k+3} - \xi^{\, 2k+3} \right ) P_{2k}(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi}(\mu') \right ]^3 {\rm d}\mu' }  \;\; \textrm{for}\; k \ge 1 \, ,
   \end{aligned} 
   \end{align}
   :label: HUG-eqn-1lay_K2k

and

.. math::
   \begin{align}
   J_{2k}  {} &=  - \left ( \frac{3}{2k+3} \right ) \frac{ \int_{0}^{1} \left [ (\tilde{\xi}(\mu'))^{\, 2k+3}  P_{2k}(\mu') \right ] {\rm d}\mu' }{\int_{0}^{1} \left [ \tilde{\xi}(\mu') \right ]^3 {\rm d}\mu' } \,.
   \end{align}
   :label: HUG-eqn-1lay_J2k 

:math:`J_{2k}` are the gravitational moments and are not dependent on :math:`r`. This is the same expression found by :cite:t:`Kong2013`.

In dealing with single Maclaurin spheroids, :cite:t:`Kong2013` could assume that
   
.. math::
   :label: temp245sdfasfjkh745
	   
   \begin{align}
   \mu_r=\frac{\sqrt{a^2-r^2}}{r \sqrt{\left (\frac{a}{b} \right )^2 -1}} \,.
   \end{align}

For a general surface this is not the case and we find :math:`\mu_r` for each potential surface numerically.

______________________________________________________________
Regime III: exterior point with :math:`b<r<a`
______________________________________________________________
..
   \label{HUG:sec:R3}

This is the exact case that was considered by :cite:t:`Kong2013`.
The expression in Equation :eq:`HUG-eqn-RegII` for the potential applies and :math:`\Phi^{III}(r,\mu)=\Phi^{II}(r,\mu)`.

______________________________________________________________
Regime IV: :math:`r\geq a`
______________________________________________________________
..
   \label{HUG:sec:R4}

This regime was considered previously by :cite:t:`Hubbard2012` and :cite:t:`Kong2013`.
Since all the mass of the spheroid is interior to the evaluation point we need only consider a single term

.. math::
   \begin{align}
   \Phi^{IV} {} & (r,\mu)= 2\pi \rho G \int_{-1}^{1} \int_0^{\tilde{r}} \left [ \sum_{l=0}^{\infty} \frac{(r')^l}{r^{l+1}} P_l(\mu)P_l(\mu') (r')^2 {\rm d}r' \right ] {\rm d}\mu' \,.
   \end{align}
   :label: sup-eqn-V4-1

Note that this expression in Equation 13 of :cite:t:`Kong2013` is missing the :math:`2\pi` prefactor.
Integrating Equation~\ref{sup:eqn:V4_1} radially we get the expression

.. math::
   :label: tempeyuesknfe
	   
   \begin{align}
   \Phi^{IV}(r,\mu) {} &= \frac{G M}{r} \left [ 1-\sum_{k=1}^{\infty} \left ( \frac{a}{r} \right )^{2k} J_{2k} P_{2k}(\mu) \right ] \,,
   \end{align}

which is the general expression for the potential outside of an axisymmetric body.


