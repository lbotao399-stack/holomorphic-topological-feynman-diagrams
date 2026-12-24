# New physical action from the h=4 endpoint defect: exact scalar-order lower bound seven

Fix a single active positive normalized source beta=1 on a z arm and d=(1,2,3). Let Delta be the divided physical lowest jump, and D4=(T4-1)Delta its counterclockwise monodromy defect around h=4. This is the actual nonzero analytic germ proved in the [local logarithm calculation](MIXED_FOUR_TERMINAL_H4_NONZERO_LOG_MONODROMY.md), where the direct physical v orientation is decreasing. Continuing D4 to h=-s^2 near zero via upper detours at h=1,0 gives
`D4(-s^2) ~ (pi exp(3/2)/3) s^(-4) exp(1/s)`.
This differs from the earlier actual continued difference with rate exp(3/(2s)). Together with three analytic germs at zero it forces minimal scalar order at least seven (including algebraic coefficients, by the invariant-operator arguments below). No exact minimum is claimed.

## Exact local circle for the physical h=4 defect

Use y=v-3 and xi=(1-theta)/y in the endpoint neighborhood. Let e=h-4, epsilon=h-1, Q=(y+2)^2-h, B=(1+epsilon xi/2)y-e, and kap=(6+y+e)(1-xi)y/Q. In these coordinates the exterior differential densities with dy increasing are
C: `-epsilon c_* (1-xi)^(3/2) xi^(-1/2) y^2 sqrt(1-xi*y) sqrt(B) Q^(-5/2) G(kap) dy`,
Kprime: `-(c_*/2)(1-xi)^(-1/2) xi^(-1/2) sqrt(1-xi*y) sqrt(B) Q^(-3/2) J(kap) dy`,
where c_*=1/sqrt(2), G=(exp-1)/kap, J=G+2kap G'. These follow by replacing E=e/y in the previous log calculation and canceling powers of y. The physical direct branch runs from +infinity to V, so it is **minus** the increasing dy integral. In the local increasing integral a log defect is minus the positive y-circle (compare the coefficient -[y^-1] from integrating y^-1 between -Me and a positive cutoff). Therefore the monodromy defect on the physical C and Kprime is the **positive** CCW y-circle integral of each displayed density, integrated in xi∈[0,1]. This is an exact identity near h=4: the convergent Taylor diagonal of the previous note equals the Laurent residue on a fixed circle with |e|<<|y|, term by term. It arises from the physical log branch, not an arbitrary homology choice.

The finite algebraic branch points in y are
`Y_P=(h-4)/(1+(h-1)xi/2)`, `Y_+=sqrt(h)-2`, `Y_-=-sqrt(h)-2`, `Y_theta=1/xi` (absent at xi=0).
The initial small CCW circle encloses Y_P and Y_+, excludes Y_- and Y_theta, with square roots positive at a small positive real anchor y. The q points may be essential but are not crossed.

## Actual analytic contour continuation to negative zero

Start with h=4-epsilon0, epsilon0 positive small. Follow h decreasing on the real interval, with a small upper detour at h=1, then another upper detour at h=0 into h=-s^2. Uniformly for xi∈[0,1], on 1<h<4 one has Y_-<Y_P<Y_+<0<Y_theta. On 0<h<1 one has Y_P<Y_-<Y_+<0<Y_theta. The only collision on the first real connecting interval is Y_P=Y_- at h=1. Their relative derivative at h=1 is 3(1+xi)/2>0, so along the upper detour Y_P passes above Y_-. A connecting slit from Y_P to Y_+ moves above the now-intervening Y_- (choose a uniform local disk around y=-3 for this braid). As h passes around zero through the upper half-plane, Y_- moves below and Y_+ above the real axis. The slit initially above Y_- can then flatten to the real contour passing between Y_- and Y_+, connecting to Y_+ from the right of that corridor. More explicitly, in a disk about y=-2 the two q roots rotate by half the h argument; a connecting slit entering from the left avoids the rotating lower root and can be deformed, with endpoints fixed, to an arc running near the real diameter before curling above to the upper root. Its relative winding around the excluded lower root is zero. This deformation is uniform in xi because Y_P remains uniformly to the left outside that disk and Y_theta is positive and uniformly outside. Throughout, the contour is the boundary of a narrow neighborhood of the connecting slit; it encloses precisely Y_P and Y_+. Other collisions are absent on this specified path: the formula for Y_P−Y_± only vanishes at the described h values or at parameters xi outside [0,1], and no negative branch point meets Y_theta.

For final h=-s^2, Y_P∈[-8+O(s²),-4+O(s²)], Y_theta≥1, Y_±=-2±is. Choose a fixed small L>0 and write the transported CCW circle as the real diameter y∈[-2-L,-2+L], traversed **left to right**, its fixed-radius upper return arc, and outer legs around Y_P. These pieces connect to the same branch as at the positive real anchor: at final h the real path from the right anchor to the diameter crosses none of the algebraic roots, and all B,Q,1-xi*y are positive there; the final real square roots on the diameter are thus positive. The CCW lower edge points left to right because the enclosed upper root lies on its left. The remaining pieces, including the P-root legs/cap, can be taken uniformly away from Q=0 and from Y_theta across xi∈[0,1]; Y_P only gives an integrable square-root zero and no pole in kap. One may keep the P cap at positive distance for each sufficiently small neighborhood in h when differentiating. Outside the diameter near y=-2, all phases are uniformly bounded and all endpoint weights remain integrable. In particular xi=1 introduces no further saddle: its only weight is at worst (1-xi)^(-1/2), and the phase has the factor 1-xi everywhere.

## Saddle coefficient and differentiated lower bound

Put y=-2+s u. The phase on the real diameter is exactly
`kap= -2(1-xi)u/[s(1+u^2)] + (1-xi)(u^2+2)/(1+u^2) - s(1-xi)u/(1+u^2)`.
The unique positive maximizing saddle is u=-1 at xi=0; there are no competing saddles on the remaining contour pieces. Put u=-1+sqrt(s)t and xi=s tau. Then
`kap=1/s - t^2/2 - tau + 3/2 + o(1)`.
The multipliers have positive leading sign on the diameter. The C factors outside the source and measures tend to 4*(2s²)^(-5/2) after extracting the integrable xi^-1/2 weight; G behaves as s exp(kap), dy=s^(3/2)dt, xi^-1/2 dxi=s^(1/2)tau^-1/2 d tau. Thus
`(T4-1)C(-s²) ~ pi exp(3/2) s^(-2) exp(1/s)`.
Indeed the Gaussian and endpoint integrals give sqrt(2pi) Gamma(1/2), times 1/sqrt(2) from the algebraic factors. The exact phase offset is uniformly bounded for real u throughout the diameter. Outside any fixed saddle box in u,xi there is a uniform exponential gap; near the saddle the leading quadratic and linear terms provide Gaussian/one-sided Laplace bounds. The P legs and upper return arc have bounded phase, and xi→1 has both a strict gap and an integrable endpoint power. These estimates justify the limit and also hold for any fixed finite number of h derivatives by taking locally fixed contours. In the saddle kap_h=((1-xi)y+kap)/Q ~ 1/(2s³), and each higher differential hitting the phase derivative rather than its exponential is of lower s order (kap^(j)=O(s^(-1-2j))). Algebraic h derivatives likewise cost O(s^-2) each. The Kprime-to-C integrand ratio is Q J/[2epsilon(1-xi)^2 y² G]=O(s) near the saddle. Hence in the jump only (4/3)h² Cdoubleprime is leading, giving D4 asymptotic above. For each fixed n, D_h^n D4/D4 ~ (1/(2s³))^n. The previously checked h=0 growing branch similarly has ratio (3/(4s³))^n.

## Why this gives seven even for algebraic coefficients

Let L=Σ a_j(h)D_h^j be the minimal monic algebraic annihilator of the principal physical F on a chosen branch. All functions used below are solutions of this **same** L:
- Delta is annihilated using a finite coefficient-preserving power of the h=1 loop. The local physical monodromy is additive by the divided analytic onset Delta, which itself is invariant around that threshold.
- D4 is annihilated using a finite coefficient-preserving power of the h=4 loop on Delta. Its actual local form from the preceding log calculation is analytic/meromorphic plus one logarithm with analytic coefficient, so the defect is invariant and the n-fold difference is n times D4.
- At infinity the physical F transforms by addition of its invariant log jump S_top (up to nonzero normalization). A coefficient-preserving power gives S_top as a solution; then the inverse-infinity continuation F−const*S_top also solves L. Uniqueness of the minimal monic annihilator gives gamma L=L, so gamma Delta and its previously found exponential branch solve L.
- At h=0 the principal F is analytic and invariant, hence minimal-monic uniqueness also gives T0 L=L. Thus near zero the algebraic a_j are unramified, with ordinary integer Laurent valuations. The analytic F,S_top,Delta there are independent over constants: at infinity their respective leading types include nonzero constant, first inverse power, and fractional decay, so a relation near zero would analytically continue to an impossible one.

From the three-dimensional space of analytic germs at zero, Gaussian elimination on their Taylor coefficient sequences gives three nonzero combinations with pairwise distinct integer vanishing orders (the increasing Taylor jet map eventually has rank three by analyticity). If d_j=val a_j and E=min(d_j−j), the leading indicial polynomial Q(p)=sum over d_j−j=E of the leading coefficients times p falling factorial j must vanish at each of those orders. It is nonzero by the falling-factorial basis, hence degree≥3. Set M=min(2d_j−3j), let j0 be the smallest index attaining it. For j>j0, 2(d_j−j)≥M+j>M+j0≥2E, so all indices in Q are ≤j0. Hence the leading exponential characteristic polynomial P(z) has its zero root of multiplicity j0≥3. Its active indices have the same parity by their common value of 2d_j−3j. The two actual exponentials force roots at 1/2 and 3/4 by the differentiated asymptotics, hence also at -1/2 and -3/4 by parity. Therefore ord(L)≥3+4=7. This is independent of any degree bound and uses genuine physical differences, not merely critical values of a phase.

## Quadrature check of the diameter constants

Target scaled magnitudes are 14.079641459047734 and 4.693213819682578. Example at s=.001 direct differentiated local quadrature gives 14.10076404 and 4.70493616. The small omitted neighborhoods away from the saddle are exponentially suppressed by the analytic estimates above; quadrature is a prefactor/sign normalization check, not the proof.

```python
from math import *
from scipy.special import roots_legendre
import numpy as np
x,w=roots_legendre(160); x=.8*x-1.2; w=.8*w
tt,ww=roots_legendre(130); tt=(1+tt)*pi/8; ww=ww*pi/8
print('target absolute',pi*exp(1.5),pi*exp(1.5)/3)
def run(s):
 h=-s*s;e=h-4;eps=h-1
 ans=np.zeros(2)
 for t,wt in zip(tt,ww):
  r=sin(t)**2; W=2*cos(t)**4
  for u,wu in zip(x,w):
   y=-2+s*u;Q=s*s*(1+u*u); B=(1+eps*r/2)*y-e
   kap=(6+y+e)*(1-r)*y/Q
   rm=exp(-kap); dg=1+rm/(1-rm)-1/kap; ddg=-rm/(1-rm)**2+1/kap**2
   cp=(-eps)/sqrt(2)*W*y*y*sqrt((1-r*y)*B)/Q**2.5
   C=cp*exp(kap-1/s)*(-expm1(-kap))/kap
   B_h=r*y/2-1
   l1=1/eps+B_h/(2*B)+5/(2*Q)
   l2=-1/eps**2-B_h**2/(2*B**2)+5/(2*Q**2)
   k1=((1-r)*y+kap)/Q;k2=2*k1/Q
   c1=l1+dg*k1
   c2=c1*c1+l2+ddg*k1*k1+dg*k2
   KoverC=Q*(1+2*kap*dg)/(2*eps*(1-r)**2*y*y)
   jump=1+4*h*c1+4*h*h*c2/3-2*h*KoverC/3
   ans+=wt*wu*C*np.array([s**3,s**5*jump]) # dy=s du; positive diameter magnitude
 return ans
for s in [.08,.04,.02,.01,.005,.002,.001]:print(s,run(s))

```

For the algebraic-coefficient argument the branch paths are fixed consistently: choose the path from the reference negative h germ to the h=4 neighborhood to be the reverse of the upper-detour path specified for the return. The direct lowest Delta is analytic at h=1 and at h=0, so it arrives there as exactly the direct branch used to compute the h=4 logarithm. Transport L on that outgoing path, apply the coefficient-preserving power of the local h=4 loop there, and return along the inverse path. Thus the new h→0 determination solves the same coefficient germ of L as the reference physical branch. The same reasoning at h=1 can choose its connecting path freely within the corresponding local physical onset branch, and infinity invariance fixes the coefficients for the separately used old action.

An independent adaptive quadrature in the rescaled saddle variables gives scaled positive pairs (14.12189301, 4.71663714) at s=0.002 and (14.08175333, 4.69438698) at s=0.0001. The proof uses the transported contour and saddle, not numerical inference.
