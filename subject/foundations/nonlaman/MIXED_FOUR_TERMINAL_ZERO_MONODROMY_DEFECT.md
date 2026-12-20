# Zero-displacement monodromy defect and exact comparison with known tame germs

Take beta=1 on one z arm and d=(1,2,3). Let Delta be the direct divided lowest jump on the negative h ray, S_top the full-simplex divided jump there, I=gamma Delta the once-counterclockwise infinity-loop determination, and T0 a counterclockwise small loop in h around zero on this determination. Then
`(T0-1) I = 2(Delta-S_top)`.
The right-hand side is analytic at h=0 and nonzero. This is an exact comparison, not a new independent tame germ. The new physical lower bound sought via this loop does not follow.

## Compute the monodromy by rotating the v diameter

Use the physical flattened v contour of the [zero-displacement saddle proof](MIXED_FOUR_TERMINAL_ZERO_DISPLACEMENT_IRREGULAR_BRANCH.md). Inside a disk |v-a|<L (L fixed small, 0<r<L, h=-r^2), the contour is the real diameter, with endpoints outside both Q roots Q=(v-a)^2-h. Other branch points are p=epsilon T<0 and V>a, both outside the disk. For h=-r^2 exp(2i phi), 0≤phi≤pi, replace the diameter by v=a+exp(i phi)x, -L≤x≤L. Link the original left endpoint to the rotating left endpoint by the lower arc and the rotating right endpoint to the original right endpoint by the upper arc. On the diameter Q=exp(2i phi)(x^2+r^2), so its relevant half-integral power changes sign after the loop. The reversed diameter changes orientation, canceling that sign. Far-away parts of the contour retain their original lifts. What remains in T0 I-I is the CCW exterior circle surrounding the two Q roots on the sheet sqrt(Q)~-(v-a): the lower left-to-right arc starts on the positive Q-root sheet at the left; the upper left-to-right arc starts on its negative. They therefore add as lower left-to-right plus upper right-to-left traced in the single exterior sheet. The same statement holds for C and Kprime before forming the h derivatives. All circle integrands are analytic in h near zero.

This proves in particular that the zero loop does not create a second leading saddle rate: the original growing diameter returns exactly, not just to leading exponential order.

## Exterior slit calculation

At fixed theta use the slit joining p and V through infinity, namely (-infinity,p] union [V,+infinity) on the real sphere. The only other branch points are the two Q roots; exclude their small enclosing circle. On the cut-complement choose sqrt(Q)~-(v-a), sqrt(v-p)>0 and arg(v-V)=+pi at a real point between p and V. This is the same lift as the exterior circle above. In the v representation both C and Kprime have O(v^-3) coefficients at infinity, with bounded kap; there is no missing boundary contribution there. Deform the CCW circle around Q to the two banks of the exterior slit.

On the upper bank v≥V, sqrt(v-p) and both printed powers of v-V are positive, but sqrt(Q) is negative, so the density is minus the physical direct-right density. On the upper bank v≤p, sqrt(v-p)=+i sqrt(p-v), and both relevant powers of v-V have phase -i. The resulting product agrees with the exterior lift; relative to the physical inner-left segment the density again has a minus sign (the latter has both L0,L negative after the U-to-v substitution). The lower banks give the opposite signs. In a cut-complement boundary the upper banks point in increasing v. Thus the total integral is 2R-2L, with R the direct v-integration +infinity→V and L the inner v-integration -infinity→p. R is the direct lowest-cut density and L is exactly the full-simplex density by the prior s=epsilon T U map. After the common h derivative jump combination this gives (T0-1)I=2(Delta-S_top), with the sign fixed by the explicit lifted arcs.

## Nonzero defect and closed two-loop representation

One independent sign proof at h=0 uses x=v-a, g=a+a^2T and w=V-a. Here w≥g for the fixture (indeed w=3-theta, g=1.5+theta/2), and only C contributes to the analytic jump at h=0. Its circle density is i times a fixed positive factor times x^-5 f(x) G(a-aw/x) dx with f(x)=(g+x)^(1/2)(w-x)^(3/2). Put F(y)=f(-y), and use G(kap)=∫_0^1 exp(u kap) du. The residue sum, apart from that i and the positive factors, is
sum over n>=0 of F_(4+n) ∫_0^1 e^(ua)(uaw)^n/n! du,
where F_j denotes the Taylor coefficients. This sum converges absolutely for any fixed small circle by the exponential entire factor. Direct differentiation gives
F'''(y)=-3(g+w)^3/[8(g-y)^(5/2)(w+y)^(3/2)].
The reciprocal factor normalized to value one at y=0 has log-series coefficients [5/g^n+(-1)^n 3/w^n]/(2n)>0, so all of its Taylor coefficients are positive. Thus every F_j with j>=3 is negative; multiplying the residue by 2*pi*i gives strictly positive real circle integral. This verifies the monodromy defect is not zero even though it is an old direction.

Let B=Delta-S_top and A=I-S_top. Both S_top and Delta are analytic at zero: the full-simplex denominators L0,L are bounded away from zero there, and in the direct lowest U chart D'=(1-aU)^2 at h=0 with U≤1/V<1/a. Hence T0 B=B and T0 A=A+2B. The previously checked conjugate infinity identity gives gamma B=A and gamma A=-B. In (B,A) coordinates these two loops therefore give the 2×2 matrices [[1,2],[0,1]] and [[0,-1],[1,0]], respectively. B and A are independent by their tame and growing sectors. This is a two-loop monodromy subrepresentation, not a claim that the other finite thresholds preserve it, nor a rank-two rational differential equation. Irregular Stokes data remain relevant.

At h=0 independent direct quadrature yields Delta=-0.04076694699945819, S_top=-0.5649331450467906, circle=1.0483323960818802 (imaginary residual -6.1e-14); twice the direct difference is 1.0483323960946649. Here is the replay:

```python
from math import *
import scipy.integrate as si
import numpy as np
from scipy.special import roots_jacobi
t,ws=roots_jacobi(48,-.5,.5); ts=(1+t)/2; ws=ws/2
c0=1/sqrt(2)
def g(k):return expm1(k)/k if k else 1.
def one(th):
 T=(1+th)/2; V=4-th
 W=1
 I=si.quad(lambda U: U*sqrt(1+U*T)*(1-U*V)**1.5/(1-U)**5*g((1-U*V)/(1-U)),0,1/V)[0]
 L=si.quad(lambda U: U*sqrt(1+U*T)*(1-U*V)**1.5/(1-U)**5*g((1-U*V)/(1-U)),0,-1/T)[0]
 return W*np.array([I,L])*(-c0)
D,S=sum(w*one(t) for w,t in zip(ws,ts))
def circle(th):
 T=(1+th)/2;V=4-th;w=V-1; gg=1+T
 W=c0;rad=.8
 def ff(q):
  x=rad*np.exp(1j*q)
  f=np.sqrt(gg+x)*(w-x)**1.5
  kap=1-w/x
  return 1j*W*x**(-5)*f*np.expm1(kap)/kap*1j*x
 return si.quad_vec(ff,0,2*pi)[0]
J=sum(w*circle(t) for w,t in zip(ws,ts))
print(D,S,J,2*(D-S))

```

In particular, the exact group generated by these two loops cannot create a fifth analytic germ from the four known germs F, S_top, B, A. The pair (B,A) closes by the displayed matrices, and the pair (F,S_top) closes because F is analytic at zero and its infinity logarithm has S_top as its divided jump, while S_top is invariant under both loops. These four germs themselves are linearly independent, by their distinct large-negative-axis asymptotic types: F has a nonzero constant limit, S_top begins with h^-1, B begins with a nonzero h^-1/4 fractional term, and A has genuine exponential growth. Thus every loop word on these four initial conditions lies in the same four-dimensional span. This is a concrete route-exclusion statement for this subgroup only; another finite threshold can still generate additional directions.

A second replay uses a periodic trapezoid on four distinct enclosing circles and Gauss–Legendre in the two real chart coordinates. It agrees within 1e-12 in each case, and symbolic differentiation verifies the displayed third derivative.
