# Two independent physical infinity saddles at the same action

For the fixed single positive z source and pins (1,2,3), there are at least two independent actual continued physical jump branches with the same growing action exp(R/2) at h=-R², R→∞. They can be recombined to have respective leading powers R and R^0. Consequently every rational/algebraic scalar annihilator of the physical germ has a **double** characteristic root at each ±1/4 on the infinity exponential Newton edge. This is a genuine differential asymptotic multiplicity, not inferred from ordinary monodromy or a list of formal critical phases. It gives local infinity order at least eight; the independently established stronger global lower at zero remains ten. No sharper scalar upper is claimed here.

## Actual second contour at infinity

The first branch is the already established once-CCW infinity loop of the direct a=1 lowest jump, with negative-U radial saddle and P-root detour. The second is D9, the monodromy defect of S_top around h=9 in the a=3 re-centered chart. The earlier h9 continuation to negative h via the upper path encloses P and Q_-=a-iR on a lower connecting arc, excluding V,Q_+. Continue along the negative axis to R large. Then P=(R²+a²)T_+≫R and V finite, uniformly in theta. Replace the local diameter by v from a+3R to a−3R (right to left), detouring a fixed small distance below V to exclude its real branch point and keeping the negative saddle real. Close via the lower radius-3R return arc, with an attached right-hand leg to the P cap on the positive side. This is the same enclosing circle: Q_- is inside, Q_+ outside, and no P or V crossing occurs during deformation. C phase on negative real v is positive apart from the right-to-left orientation, so D9's growing contribution has its corresponding negative sign.

On the return arc put w=(v−a)/R. The phase is -R w/(1+w²)+O(1); for |w|=3 its maximum real part is at most 3R/10+O(1), since the maximum of 3(1+9)x/[(9−1)²+36x²], 0≤x≤1, occurs at x=1. On right-hand legs v≥a+3R either the phase is negative or it is at most a+O(1), from the exact numerator (a v+epsilon)(v−V) and denominator Q. Near the bounded V detour the phase is bounded. P cap has only an integrable square-root pole and no phase pole. Thus the real negative v saddle is the unique growing contribution; all omitted pieces have a uniform exponential gap, including theta endpoints. This construction gives an actual continuation, not a choice of a formal steepest thimble.

## The two transport coefficients are different

Set t=1/R. For a=1 use U=-u/R, for a=3 use v=-R u. In both cases
`kap=phi(u)/t+psi(u)+t chi(u)+O(t²)`, `phi=u/(1+u²)`,
with a Gaussian saddle u=1 and psi(1)=V/2, chi(1)=a²/4. The two psi functions are respectively (a+u²V)/(1+u²)−2au²/(1+u²)² and (a u²+V)/(1+u²)−2au²/(1+u²)². Their first derivatives at one are ±(V−a)/2, and in both cases psi'(1)+psi''(1)=a. The common leading non-angle prefactor is g(u)=u^(1/2)(1+u²)^(-3/2). In each case its explicit order-t correction at u=1 before multiplying exp(t chi) is -1/(2T)+V/2−5a/2, with T>0 the relevant positive branch factor. For example a=1 uses the factor sqrt(abs(P)) with correction -1/(2uT), Z^(3/2) with +3uV/2, and D'^(-5/2) with -5au/(1+u²); a=3 uses instead (V-v)^(3/2) with +3V/(2u), (P-v)^(-1/2) with -u/(2T), and the same denominator correction. Both reciprocals of kap contribute -psi/phi.

With gamma=-phi''(1)=1/2, phi'''(1)=3/2, phi''''(1)=-3, the standard order-t Gaussian correction, applied to g0=g exp(psi), is
`g0''/(2gamma*g0) + phi'''g0'/(2gamma²*g0) + phi''''/(8gamma²) + 5phi'''²/(24gamma³)`.
Adding chi and the explicit prefactor correction gives the pointwise coefficient
`b(theta)=a²/4−1/(2T)+V/2−3a/2−1/4+(a−V)²/4`.
The integrated C expansion is a fixed nonzero phase times A R^-1 exp(R/2)(1+b_avg/R+O(R^-2)), where b_avg is the mean of b with positive weights W sqrt(T) exp(V/2) for a=1 and W/sqrt(T) exp(V/2) for a=3. The common amplitude A is c_* sqrt(pi/2) times the corresponding weight integral. For a=1, V=4−theta and T=(1+theta)/2 give b between 1/2 and 7/4, strictly in the interior on (0,1). For a=3, V=5−theta and T=1−theta/2 give b between -5/4 and 1/2. Thus b_avg's differ rigorously (approximately 0.835698 and -0.340854).

The same expansions hold in a small sector of complex R by rotating the local diameter/radial saddle and keeping their exterior gap, as in the earlier contour constructions; the exact local algebraic factors there are holomorphic in t and the Gaussian estimates bound the normalized remainder uniformly. Alternatively any fixed finite number of h derivatives can be taken on locally fixed contours and checked by the same Gaussian expansion. In both cases Kprime/C ∼ -1/R in the saddle, and plugging C into the jump formula gives
`rho = phase * (A/12) R exp(R/2) [1+(b_avg−2)/R+O(R^-2)]`.
In particular a constant combination canceling the leading R exp(R/2) coefficients leaves a nonzero leading exp(R/2) coefficient, with differentiable remainder.

## Double root follows from the next transport equation

For the minimal monic algebraic scalar operator, infinity coefficients are unramified by the additive physical F logarithm and uniqueness (as in the earlier lower-bound note). The two actual branches solve that same operator by the established physical monodromy construction. If f=e^(lambda R) R^p times nonzero constant and (1+O(1/R)) with differentiated asymptotics, then
`D_h^j f/f = x^j R^(-j)[1+(j p−j(j−1)/2)/(lambda R)+O(R^-2)]`, `x=-lambda/2`.
This follows recursively from D_h=-(1/(2R))D_R; the subleading coefficient of f itself cancels in the ratio at relative order 1/R. Form the leading exponential polynomial P(x) from maximal 2d_j−j, where d_j are Laurent degrees at infinity. The next coefficient equation after P(x)=0 has the form (p/lambda) x P'(x)+B(x)=0, where B is independent of p and accounts also for the indices one scale lower. The two established powers p=1 and p=0 at lambda=1/2 imply P'(-1/4)=0. Active indices share parity, hence the reflected root +1/4 is also double. The four distinct Euler powers of F,S_top and the two independent fractional powers from Delta and J force a zero root of multiplicity at least four by the usual leading-index bound. Hence the infinity edge alone gives order >=8. It does not, by itself, replace the stronger zero-displacement result.

Independent C normalization/first-correction quadrature: at R=10240 the estimates b=0.8358850052 and -0.3402042301 approach the targets 0.8356982435 and -0.3408536781.

```python
import numpy as np
from math import *
from scipy.special import roots_jacobi
from scipy.integrate import quad
# old a=1 loop vs a=3 top-threshold defect, absolute C saddle.
def bench(a,R):
 if a==1:q,w=roots_jacobi(42,-.5,.5);w=w/2
 else:q,w=roots_jacobi(42,.5,.5);w=w/4
 theta=(q+1)/2
 T=1-(1-theta)/2 if a==1 else 1-theta/2
 V=4-theta if a==1 else 5-theta
 c0=1/sqrt(2) if a==1 else 2**-1.5
 W=w*np.sqrt(T) if a==1 else w/np.sqrt(T)
 A=c0*sqrt(pi/2)*np.sum(W*np.exp(V/2))
 b=np.sum(W*np.exp(V/2)*(a*a/4-1/(2*T)+V/2-1.5*a-.25+(a-V)**2/4))/np.sum(W*np.exp(V/2))
 rs=0
 for tt,vv,wt in zip(T,V,w):
  def f(u):
   h=-R*R;eps=h-a*a
   if a==1:
    U=-u/R;PP=-1+(-eps)*u/R*tt;Z=1+u/R*vv;Q=1-2*a*U-eps*U*U
    kap=(a+eps*U)*Z/Q
    pref=(-eps)*c0*(u/R**2)*sqrt(PP)*Z**1.5/Q**2.5
   else:
    v=-R*u;PP=(-eps)*tt-v;Z=vv-v;Q=(v-a)**2+R**2
    kap=(a*v+eps)*(v-vv)/Q
    pref=eps**2*c0*R*Z**1.5/(sqrt(PP)*Q**2.5)
   return R*pref*exp(kap-R/2)*(-expm1(-kap))/kap
  rs+=wt*quad(f,.35,2.4,epsabs=1e-9)[0]
 return A,b,rs,R*(rs/A-1)
for R in [40,160,640,2560,10240]:
 print(R,bench(1,R),bench(3,R))

```

A root replay of the symbolic Gaussian correction yields the same coefficient before averaging at each theta. The exact-integrand saddle checks likewise reproduce both distinct limits. This is not a statement that ordinary monodromy detects eight independent branches, or that the scalar order is exactly ten.
