# All-order even shifted asymptotic for the full fixed K5 higher tail

Canonical real positive phase-paired mixed K5 label 2244343341 only,
ordinary xy/xu and half yu. For the complete physical remainder R_K
over all modes k ≥ K, put κ=K+1/2. For each fixed integer M≥0,
there exist coefficients c_0,c_2,...,c_(2M) such that

    κ^5 R_K = Σ_(j=0)^M c_(2j) κ^(-2j) + O_M(κ^(-2M-2)).

Thus no odd or logarithmic powers occur in the shifted expansion.
This is an asymptotic to all finite orders; no claim of analyticity
of the whole integral in κ^(-1), convergence of the infinite series,
or finite complexity is intended.

The already evaluated first two shifted coefficients are

    c_0 = (7/75) sqrt(π),     c_2 = −(257/2100) sqrt(π).

In particular, combining the proved K^(-7) coefficient with this
evenness also determines the ordinary fourth term:

    R_K = sqrt(π)[7/(75 K^5) − 7/(30 K^6)
                  + 239/(1050 K^7) + 1/(50 K^8)] + O(K^(-9)).

No finite-K endpoint is recomposed using this asymptotic.

## Exact shifted centering and parity

Let ε=1/κ and use normal coordinates at the endpoint u of the
half-edge: x=exp_u(εX), y=exp_u(εY), and w=exp(−εa).
Write A=|X|, B=|Y|, D=|X−Y|, D_ε=h_xy/ε for real ε>0,
L_ε=A+B+D_ε, L=A+B+D and T=2a+L.
The same exact physical sign-paired formulas as in the stronger
finite proof combine the following exponent sources:

  n^K·w^(2K):                   −εK(2a+L_ε);
  dw angular measure:           −εa;
  z_xy·distance part of Fn:     −ε(D_ε+A+B/2);
  exact elliptic ratio:          ε(L_ε−B)/2.

Their sum is exactly −ε(K+1/2)(2a+L_ε)=−(2a+L_ε).
After extracting ε^5, the two normal Jacobians are S(εA)S(εB),
where S(z)=sinh(z)/z. The remaining angular terms are
 sqrt[a(a+B)]/(a+L_ε/2) times
 sqrt[S(εa)S(ε(a+B))]/S(ε(a+L_ε/2)).
These geometric factors are even in ε when extended locally
at zero as below. The transferred site ratios at fixed root u
are analytic along geodesics. Averaging by the *exact* simultaneous
rotation (X,Y)→(−X,−Y) leaves all other factors unchanged and
replaces the site product by its even part in ε. This is a
reflection of the full physical integrand, not a cancellation
assumption on arbitrary signed bare diagrams.

## Uniform normal geometry near coincidence

Let χ be the cosine of the angle between X,Y if AB>0. For D>0,

    D² = (A−B)² + 2AB(1−χ).
    cosh(h_xy)−1 = (ε²D²/2) G_ε,

where the exact even function G_ε is the convex combination
of S(ε(A−B)/2)^2 and S(εA)S(εB), with coefficients
(A−B)^2/D² and 2AB(1−χ)/D² respectively. This follows directly
from cosh(h_xy)=cosh(ε(A−B))+(1−χ)sinh(εA)sinh(εB).
If A or B vanishes, the second weight is simply zero. Although each
ratio defining the weights may not have a direction-independent
limit at D=0, both weights always lie in [0,1], which is all the
uniform estimates use.

Since cosh h−1=2 sinh²(h/2), the analytic even extension is

    D_ε/D = sqrt(G_ε) · asinh(z)/z,
    z = ε D sqrt(G_ε)/2,

with the standard near-zero branches, and D_ε=0 at D=0.
This removes all apparent singular inverse D in the local Taylor
estimates. For a sufficiently small absolute c>0 and complex
|ε|(1+T)≤c, the exact series for S and asinh give |G_ε−1|≤C c² and
|D_ε−D|≤C c² D. Choose c so the second bound is ≤D/4. Consequently
the denominator (a+L_ε/2) is bounded below in modulus by
three quarters of its unperturbed positive value, and the complex
exponential is dominated by exp(−3T/4). The sinhc arguments
remain in a small fixed complex disk about zero, with their
positive-at-zero roots/reciprocals analytic and uniformly bounded.

For a Poisson anchor P and a unit geodesic direction at u, the exact
ratio P(exp_u(εX))/P(u) equals the reciprocal of
cosh(εA)+b sinh(εA), b∈[−1,1], using the linear null-anchor function
on the hyperboloid. Thus on the same small complex ε disk the
ratio and each needed real-positive-at-zero fractional power are
holomorphic and uniformly bounded, independently of the location
of u and the directions. Use the analogous representation for Y.
At T=0 the measure-zero kernel may be filled in arbitrarily.
Factoring the actual collision-density product, the even symmetrized
rescaled integrand is therefore holomorphic in ε pointwise on

    |ε| < c/(1+T),

and on that disk has modulus ≤C exp(−3T/4) Q_0, where
Q_0=sqrt[a(a+B)]/(a+L/2)≤1. One can always use a slightly smaller c
for closed disk Cauchy estimates. This is a coefficient bound in
deformation and does not assert a uniform analytic radius of the
unbounded whole site integral.

## Integration and all-order remainder

Cauchy gives the degree-n coefficient bound
C ((1+T)/c)^n exp(−3T/4) Q_0. Hence every coefficient is globally
integrable after multiplying the true integrable collision-site
density W_x(u)W_y(u)W_u(u). On the region ε(1+T)≤c/2 the first
omitted even term in the Cauchy geometric remainder after degree
2M has a bound of order ε^(2M+2)(1+T)^(2M+2)exp(−3T/4) Q_0.
On its complementary region the exact real physical rescaled
kernel is uniformly ≤C exp(−T/2) times the same collision measure:
use the exact phase exponent, D_ε≥D, the angular sinhc quotient
≤1, the earlier Poisson log-Lipschitz ratio bound and the two
normal Jacobian bounds. For small ε their losses are at most
exp[(9/2)ε(A+B)], absorbed by exp(−T). The complementary
coefficient tails have the same exponential decay times a fixed
polynomial and are smaller than any power of ε. This proves
the integrated all-even asymptotic with no deletion of contact
points or ideal site sectors.

Finally c_0 is the exactly evaluated compact coefficient.
Re-express the previously verified ordinary K^(-7) term:
239/1050 − (15/4)(7/75) = −257/2100 after factoring sqrt(π),
giving c_2. Taylor of (K+1/2)^(-5) and (K+1/2)^(-7) then gives
ordinary K^(-8) coefficient
 −(35/8)(7/75) − (7/2)(−257/2100) = 1/50, times sqrt(π).
All these are coefficients of the complete physical modal tail,
not of an unpaired angular artifact, a changed cutoff, or a local
finite-shape evaluation.

The exact even coefficient conversion reproduces the ordinary fourth coefficient 1/50. No convergence of the infinite asymptotic expansion or finite numerical error follows from the evenness argument.
