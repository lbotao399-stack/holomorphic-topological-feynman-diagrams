# Third physical zero action from the top finite threshold h=9

Fix the same mixed four-terminal physical amplitude, one active z-arm source beta=1, pins 1,2,3. Let S_top be the divided full-simplex jump, proportional to the physical infinity-log monodromy, and D9=(T9-1)S_top the counterclockwise h=9 defect. This determination, continued toward h=-s^2 on the upper route below, has
`D9(-s²) ~ -(3 sqrt(3) pi exp(5/2)/4) s^(-3) exp(3/s)`.
Combining with the actual h→0 actions exp(1/s) from h4 and exp(3/(2s)) from the once-infinity-loop branch raises the physical minimal scalar-order lower bound to **nine** (including algebraic coefficients by the same coefficient-invariance and finite-power arguments). This makes no claim of equality or of a full Stokes classification.

## Re-center the full top density at the h=9 vertex

Use distinguished vertex a=3, other pins b=1,c=2. The Dirichlet exponents at (a,b,c) are (1/2,3/2,3/2). For h>9 put epsilon=h-a², T=theta/(b-a)+(1-theta)/(c-a)=-1+theta/2, V=(a+b)theta+(a+c)(1-theta)=5-theta, and P=epsilon T<0. In the re-centered barycentric onset coordinate U one has P_b=epsilon U theta/(b-a), P_c=epsilon U(1-theta)/(c-a), P_a=1-epsilon U T. The entire positive barycentric simplex corresponds to 0>=U>=1/P. With v=1/U, the v path is real increasing from -infinity to P. Put Q=(v-a)^2-h, kap=(av+epsilon)(v-V)/Q. The exact densities with W=sqrt(theta(1-theta)) and c_*=2^(-3/2) are
C: `epsilon² c_* W (V-v)^(3/2) G(kap) dv / [sqrt(P-v) Q^(5/2)]`,
Kprime: `(epsilon c_*/2) W J(kap) dv / [sqrt(P-v) sqrt(V-v) Q^(3/2)]`.
The printed roots are positive on the real initial path. The measure follows directly from the barycentric Jacobian epsilon²|U|/[(a-b)(a-c)] and the two powers P_b^(1/2)P_c^(1/2); upon converting to v all remaining powers of v cancel. This represents the prior full-simplex density itself, not a new source convention.

The four finite v branch points are P,V,Q_±=a±sqrt(h). At h=9+small, P≈epsilon*T<Q_-≈-epsilon/6<0, while V≥4 and Q_+≈6 stay far. This is a uniform pair collision at P,Q_- in these re-centered coordinates; no theta-endpoint contour deformation is needed.

## Exact initial monodromy and continuation across lower thresholds

For a small counterclockwise loop in epsilon about zero, rotate a small attached radial segment from a fixed exterior negative anchor to the moving endpoint P. The segment can be transported by v=epsilon z near the root pair, with P/epsilon=T and Q_-/epsilon=-1/(a+sqrt(h)) distinct in a uniform compact region. P and Q_- wind once, and the two square-root signs from sqrt(P-v) and the Q half-power cancel. The endpoint segment returns on the same sheet. The attached circle traverses once counterclockwise around just P and Q_- and gives exactly the monodromy difference. The other two branch points stay uniformly outside. This argument applies to C and Kprime before h differentiation. Their new circle integrals are analytic near h=9 (choose a fixed small circle outside the moving pair), so the defect is invariant under another local turn.

To continue this circle from h>9 to h=-s², take h in the upper half-plane with sqrt(h) chosen positive on the initial high real ray, and then approach the negative axis from above. For any strictly upper h, Im P=T Im h<0 and Im Q_-=-Im sqrt(h)<0, whereas Im Q_+>0 and V is real. The pair P,Q_- can therefore be joined below the real v-axis, uniformly in theta, while the other pair stays outside. If P and Q_- could collide at some complex h on this route one would have (h-a²)T=a-sqrt(h); after removing the h=a² factor this is sqrt(h)=-1/T-a, a real number, impossible in the open upper half-plane. The relative braid as h crosses the interval (1,4) thus does not force a contour through either excluded branch. This lower connecting slit, thickened to a closed circle on the inherited sheet, is the actual transported h=9 defect. It is not inferred from a formal phase action.

At h=-s², Q_-=a-is is below real, Q_+=a+is above, and P=(a²+s²)|T|∈[4.5+O(s²),9+O(s²)], uniformly to the right of a. V≥4 can be passed below at fixed clearance by the connecting slit; even if P and V exchange order as theta varies, their real separation is positive at s sufficiently small for this geometry (P-V≈4-3.5theta≥.5). The part of the enclosing contour near a is the real diameter v∈[a-L,a+L] traversed from **right to left** (interior contains the lower root) and a lower fixed-radius return arc. The connecting legs and P cap can stay uniformly away from both Q roots and the V branch point. At the final diameter all roots in the above formulas are positive, by continuation from the far negative real anchor; at this anchor choose |v| large relative to the compact h route so none of the factors can wind around zero. The positive real continuation to the diameter crosses no algebraic branch point. The sign of the circle contribution from the growing diameter is therefore negative.

## Nonzero prefactor and derivative ratios

On the diameter set v=a+s u and w=V-a=2-theta. The exact phase is
`kap=-a w*u/[s(1+u²)]+(a u²+w)/(1+u²)-s u/(1+u²)`.
The unique maximizing saddle is u=-1, theta=0. Set u=-1+sqrt(s)t, theta=s tau; then
`kap=3/s - (3/2)t² - (3/2)tau + 5/2 + o(1)`.
Here W dtheta∼s^(3/2) sqrt(tau) d tau, dv=s^(3/2)dt, Q^(-5/2)∼2^(-5/2)s^-5, G∼(s/3)exp(kap). At the saddle epsilon² c_*=81/(2sqrt2), (V-v)^(3/2)→2^(3/2), sqrt(P-v)→sqrt6. Gaussian and boundary Laplace integrals give sqrt(2pi/3) and Gamma(3/2)(2/3)^(3/2). Multiplying, with the right-to-left sign, gives
`(T9-1)C ~ -(sqrt(3) pi exp(5/2)/4) s^-1 exp(3/s)`.
This saddle is isolated: along the diameter the exact leading phase has a uniform gap away from u=-1,theta=0 and the remaining pieces have bounded phase because Q is kept uniformly away from zero. The P cap is integrable by its square-root pole and lies away from Q,V; it can also be kept at fixed local clearance when h derivatives are taken. The theta=1 endpoint weight vanishes and its competing endpoint has strictly smaller exponential rate. Gaussian/Laplace dominated convergence follows from the exact phase expression in the remainder. This both precludes cancellation and permits differentiated asymptotics for each fixed order.

At the saddle kap_h=(v-V+kap)/Q∼3/(2s³), and the algebraic derivatives are lower order. The Kprime-to-C integrand ratio Q J/[2epsilon(V-v)^2 G] is O(s), so the physical divided jump is led by (4/3)h² Cdoubleprime, whose multiplier is asymptotically 3 s^-2. Thus the stated D9 coefficient and the arbitrary-fixed-order derivative ratios `D_h^nD9/D9 ~ (3/(2s³))^n` follow.

## Lower bound and branch consistency

S_top solves the same minimal monic algebraic operator as the physical amplitude by the infinity additive monodromy argument in the [h4 order-seven note](MIXED_FOUR_TERMINAL_H4_NEW_ACTION_ORDER_SEVEN.md). Its continuation from the reference negative axis to high h via the upper half-plane is indeed the real top-support density: the full-simplex L0,L powers are analytic there, and rotating both factors from large positive to large negative h gives the common C minus/Kprime plus signs independent of which side jointly rotates. Use the reverse of the specified return path to arrive at h>9, transport the operator consistently, use a finite coefficient-preserving power of the local h9 loop (the newly obtained analytic defect is invariant on each turn), then retrace the connection. Thus D9 satisfies the same algebraic coefficient germ as the reference near h=0. The three established independent analytic germs F,S_top,Delta give three distinct indicial vanishing orders by Taylor-jet elimination. The minimal monic operator is unramified at h0 because the principal physical F is invariant there. The characteristic polynomial at the exponential scale has multiplicity at least three at zero by the degree-versus-smallest-active-index argument in the h4 order note. The actual rates 1,3/2,3 in exp(rate/s) force the three nonzero characteristic roots 1/2,3/4,3/2; integer h valuations imply same parity of their active derivative indices and force the reflected negatives. Hence order at least 3+6=9, without a degree cap. This is an order lower bound of the physical amplitude, not a row-rank argument.

## Quadrature checksum

The following independent real-diameter quadrature checks scaled magnitudes of the leading C and divided jump terms (the actual sign is negative by contour orientation), using the exact C derivatives, not the saddle estimate. Targets: 16.5724498505334 and 49.7173495516001.

```python
from math import *
from scipy.special import roots_legendre
import numpy as np
x,w=roots_legendre(160); x=.8*x-1.2; w=.8*w
tt,ww=roots_legendre(130); tt=(1+tt)*pi/8; ww=ww*pi/8
a,b,c=3.,1.,2.
A=sqrt(3)*pi*exp(2.5)/4
print('target absolute',A,3*A)
def run(s):
 h=-s*s; eps=h-a*a
 ans=np.zeros(2)
 for t,wt in zip(tt,ww):
  th=sin(t)**2; W=2*th*(1-th); T=th/(b-a)+(1-th)/(c-a); V=(a+b)*th+(a+c)*(1-th)
  for u,wu in zip(x,w):
   v=a+s*u;Q=s*s*(1+u*u);P=eps*T-v;Z=V-v
   kap=(a*v+eps)*(v-V)/Q
   rm=exp(-kap); dg=1+rm/(1-rm)-1/kap; ddg=-rm/(1-rm)**2+1/kap**2
   cp=eps**2/2**1.5*W*Z**1.5/sqrt(P)/Q**2.5
   C=cp*exp(kap-3/s)*(-expm1(-kap))/kap
   l1=2/eps-T/(2*P)+5/(2*Q)
   l2=-2/eps**2+T*T/(2*P*P)+5/(2*Q**2)
   k1=(v-V+kap)/Q;k2=2*k1/Q
   c1=l1+dg*k1
   c2=c1*c1+l2+ddg*k1*k1+dg*k2
   KoverC=Q*(1+2*kap*dg)/(2*eps*Z*Z)
   jump=1+4*h*c1+4*h*h*c2/3-2*h*KoverC/3
   ans+=wt*wu*C*np.array([s**2,s**4*jump]) # dy=s du
 return ans
for s in [.08,.04,.02,.01,.005,.002,.001]:print(s,run(s))

```

An independent full-simplex coordinate check starts from the symmetric densities with M equal to the first moment of the barycentric pins and B the second moment: C uses (h−B)^(3/2)(h−M^2)^(-5/2) G(M(h−B)/(h−M^2)), and Kprime has the corresponding factors above. Re-centering the simplex at a=3 agrees with direct barycentric quadrature at h=9.5, 10, 17, and 30 to within 4e-15 for both densities. This checks the recentering, separately from the saddle quadrature.
