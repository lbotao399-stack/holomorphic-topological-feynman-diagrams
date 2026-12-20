# A physical fixed-source continued jump is irregular at displacement h=0

For the same mixed four-terminal spectral-displacement setup, choose one active real positive source beta=1 on a z arm and d=(a,b,c)=(1,2,3). The once-counterclockwise-infinity-loop continuation of the divided lowest jump grows exponentially also as h approaches zero along the negative axis. This is an actual continued difference of physical branches, not a formal candidate action. The principal physical germ remains regular at zero, and no physical minimal-order increment follows by simply adding this result to the infinity Newton count.

## Physical contour from large negative h to near zero

Use the v=1/U coordinate and exact exterior differential formulas in the [conjugate-loop note](MIXED_FOUR_TERMINAL_CONJUGATE_INFINITY_MONODROMY.md), now on the entire once-looped contour from v=-infinity to terminal v=V. For h=-R^2 with R large, this contour was the negative real part with a detour at the P root epsilon T, then the upper returning semicircle in v, then terminal v=V; here epsilon=h-a^2. In the upper semicircle disk the only branch is v=V. Flatten the upper semicircle and its terminal segment to the real segment approaching V from above, so on v<V the argument of v-V is +pi. At v near a the square roots of v-epsilon T and Q=(v-a)^2-h are positive, with Q^(5/2), Q^(3/2) given by their positive lifts; this agrees with the radial sign at v<-A before flattening. In particular the C phase on the flattened interval around a is -i.

Now decrease R to an arbitrary positive r along h=-r^2. The two Q roots are a±ir and remain respectively strictly above/below the real path. The P-root remains at epsilon T<0 and is followed by its old choice of detour; v=V stays the same. This gives the genuine analytic continuation along the entire negative h ray. No extrapolation of a fixed radius exterior arc through the Q roots is made: the real contour between them was established first at large R, and the roots never cross it. For each positive r the v endpoint at minus infinity has O(|v|^-3) density, and the terminal sqrt singularity is integrable.

## New saddle and exact growth coefficient

Put v=a+r u, w=V-a=c-(c-b)theta. Then exactly
`kap=-(a w/r) u/(1+u^2)+(a u^2+w)/(1+u^2)-r u/(1+u^2)`.
The dominant real saddle is u=-1 and the maximizing theta endpoint is theta=0. Set u=-1+sqrt(r) t, theta=r tau. The source exponent is
`kap=ac/(2r) - ac*t^2/4 - a(c-b)*tau/2 + (a+c)/2 + o(1)`.
The theta weight W=sqrt(theta/(1-theta)) and dtheta scale as r^(3/2) sqrt(tau) dtau. The v measure and inner Gaussian coordinate give r^(3/2) dt, Q^(-5/2) contributes r^-5 2^(-5/2), and G(kap)=(exp(kap)-1)/kap contributes r*2/(ac) times the exponential. All other factors are positive asymptotic constants apart from the already checked -i phase. Consequently
`C(-r^2) ~ -i A r^(-1) exp(ac/(2r))`,
where
`A = c_* a^2 sqrt(a+a^2/(c-a)) c^(3/2) 2^(-5/2) [2/(ac)] exp((a+c)/2) sqrt(4 pi/(ac)) Gamma(3/2) [2/(a(c-b))]^(3/2) > 0`,
and c_*=[(b-a)^(3/2)(c-a)^(1/2)]^-1.

For rigor the exact phase expression has bounded O(1) offset uniformly for all real u and theta; away from u=-1 and theta=0 its leading 1/r coefficient has a uniform negative gap from ac/2. Near the saddle the leading phase has strictly negative quadratic u curvature and strictly negative linear theta derivative, supplying Gaussian/Laplace domination in the displayed scales. The P detour can be kept at fixed small radius locally as r→0: its center is uniformly in a negative finite interval away from v=a and V, and its phase stays bounded. The v-tail is uniformly integrable with polynomial-in-r bounds; the integrable theta=1 and v=V endpoint factors cannot affect the gapped estimate. These observations justify the local limit and exponentially negligible complements. To differentiate in h, choose locally fixed contours at the P detour and near the real saddle; the latter has positive distance from Q poles for each r. For a fixed finite number of h derivatives the gapped estimates remain polynomially bounded after scaling, and the necessary contour moves are confined away from the saddle.

At the saddle `kap_h=(v-V+kap)/Q ~ ac/(4r^3)`, `kap_hh=2 kap_h/Q`. Algebraic logarithmic derivatives are O(r^-2) and O(r^-4), so `C''/C ~ (ac)^2/(16r^6)`; C' is relatively O(r^-3), and Kprime/C=O(r) locally from the exact ratio Q[1+2kap G'/G]/[2 epsilon (v-V)^2]. Thus the ordinary divided physical jump is dominated by its (4/3)h^2 C'' term:
`rho(-r^2) ~ -i (ac)^2 A/12 * r^(-3) exp(ac/(2r))`.
At the fixed triple (a,b,c)=(1,2,3), the coefficient (ac)^2 A/12 simplifies to 3 sqrt(3) pi exp(2)/8. It is a genuine exponentially growing determination of the physical difference on the negative ray into zero, so no scalar annihilator of the physical germ can be regular-singular at zero, even after finite ramification. This leading rate is the c endpoint of the first-threshold sector, not a proof of its other endpoint, the b-c pair, or the full monodromy at zero.

Independent quadrature of the exact local saddle integrand and its derivative factors (omitted gapped pieces are controlled by the preceding proof):

```python
from math import *
from scipy.integrate import quad_vec
import numpy as np
a,b,c=1.,2.,3.
c0=1/(b-a)**1.5/(c-a)**.5
A=c0*a*a*sqrt(a+a*a/(c-a))*c**1.5*2**(-2.5)*2/(a*c)*exp((a+c)/2)*sqrt(4*pi/(a*c))*gamma(1.5)*(2/(a*(c-b)))**1.5
print('targets',A,A*(a*c)**2/12)
def run(r):
 h=-r*r; eps=h-a*a
 def thfun(t):
  th=1-t*t
  V=(a+b)*th+(a+c)*(1-th);T=th/(b-a)+(1-th)/(c-a);W=2*sqrt(th)
  def ufun(u):
   v=a+r*u;P=v-eps*T;Z=V-v;Q=r*r*(1+u*u)
   kap=(a*v+eps)*(v-V)/Q
   xp=exp(-kap); l1=1+xp/(1-xp)-1/kap;l2=-xp/(1-xp)**2+1/kap**2
   C=(-eps)*c0*W*sqrt(P)*Z**1.5/Q**2.5*exp(kap-a*c/(2*r))*(-expm1(-kap))/kap
   C*=r*r # dv=r du, output r*C
   aa=1/eps-T/(2*P)+2.5/Q
   aa2=-1/eps**2-T*T/(2*P*P)+2.5/Q**2
   z1=(v-V+kap)/Q;z2=2*z1/Q
   D1=aa+l1*z1;D2=aa2+l2*z1*z1+l1*z2+D1*D1
   Ratio=(1+2*kap*l1)*Q/(2*eps*Z*Z)
   return C*np.array([1.,r*r*(1+4*h*D1+4*h*h*D2/3-2*h*Ratio/3)])
  return quad_vec(ufun,-2.,-.4,epsabs=1e-11)[0]
 return quad_vec(thfun,0.,1.,epsabs=1e-9,points=[sqrt(max(0,1-8*r)),sqrt(max(0,1-32*r))])[0]
for r in [.08,.04,.02,.01,.005,.002,.001]: print(r,run(r))

```
Checked targets A=20.103397881797076 and (ac)^2 A/12=15.077548411347806. For r=0.02,0.005,0.001 the differentiated quadrature outputs (20.88520110,15.43874163), (20.29021489,15.16599327), (20.14035323,15.09515773) respectively. The same results were independently reproduced using fixed Gauss–Legendre quadrature after theta=sin^2(t) with 110 theta nodes and 160 inner-saddle nodes.
