# Sharp global error of the positive squared-Fejer physical mode-zero trace

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


Canonical fixed real mixed K5 at Schwinger label 2244343341. I is the
same exact actual physical moving mode zero with projected prefactor
8 pi sqrt(pi) as in the Neumann coefficient theorem
ht_mixed_K5_mode0_positive_truncation_sharp_global_coefficient_20261221.md.
Let I_Fej,n use the positive squared-Fejer polynomial of degree 2n-3
in both ordinary resolvents, and the corresponding Stieltjes
averaged polynomial in the half edge, exactly as in the tested
aligned-bank certificate. Then
\[
 0\le I-I_{\mathrm{Fej},n}
   =\frac{2\log(2)\,C_*}{n^2}
     +O\!\left(n^{-3}(1+\log n)^2\right), \qquad n\to\infty .
\]
Here C_* is the exact previously proved Neumann K^-1 coefficient,
\[
 C_*=(2\sqrt\pi/3)(1+S),\quad
 S=-3/8+(\sqrt2/8)\ell+5\pi^2/64+(5/16)\ell^2,\quad
 \ell=\log(1+\sqrt2).
\]
Thus at polynomial degree D=2n-3 the sharp leading error is
8 log(2) C_*/D², replacing the true O(1/D) convergence of the
simultaneous geometric truncation. This is the physical whole
mode-zero rate, not merely compact or an arbitrary HT theorem.
The O-bound is not packaged as a finite numerical constant and
does not itself update any fixed-period enclosure.

## Normalized defects and exact critical constant

For S=(1+xi dot eta)/2 on the independent S^5 pair lift,
write d=|xi-eta|, X=1-S=d²/4 and theta=arcsin(d/2).
The relative squared-Fejer residual is
  D_n(S)=[sin(n theta)/(n sin theta)]^4.
Its bound is min(1,(n² X)^-2). The exact ordinary unprojected
defect is 2 d^-2 D_n(S). For the half Stieltjes mixture with
lambda arcsine in [0,1], 1-lambda S>=X. Therefore its absolute
unprojected defect is no greater than
  (1/2) X^-1/2 min(1,(n² X)^-2),
using the exact arcsine average of (1-lambda S)^-1. These bounds
are taken under each pair's own angular expectation; no shared
orientation lift across three pairs is introduced.

Telescope the three positive pair factors as in the Neumann proof.
Only ordinary xy at ideal -x and ordinary yu at +x contribute
at order n^-2. The paired anchor densities have the same exponents
and constants as before: (a,b)=(3/2,3/2) or (1,2), site constants
(1/4,1/8) or (1/16,1/4). The third factor has the same finite
limiting anchor integrals M from that proof. On tangent scaling
(z,w) -> (z,w)/n the ordinary relative defect tends to
sinc^4(|z-w|/2), where sinc t=sin(t)/t. Tangent comparison of the
sphere chord gives domination by
  C|z-w|^-2 min(1,|z-w|^-4)
times the two tangent ideal weights. The same positive Euclidean
Riesz convolution of those weights gives a multiple of |z-w|^-1.
In five dimensions the final radial integration has measure
r^4 dr, hence requires int_0^infty r sinc^4(r/2) dr. This is
absolutely convergent and equals 4 log 2. Indeed set r=2x,
integrate sin^4(x)/x³ by parts twice, and use
(sin^4 x)''=2(cos(2x)-cos(4x)); the resulting integral
int_0^infty (cos(2x)-cos(4x))/x dx=log 2 follows via
a positive exponential cutoff and differentiation in the
frequency (or Frullani with standard Abel limit). The Neumann
Gaussian model analog int_0^infty r exp(-r²/4)dr=2.
All other constants of the Riesz/star calculation agree exactly.
Thus the two limiting coefficients together are 2 log(2) C_*.

## Algebraic-tail shell bounds and remainder

Write a cap shell radius r for the greater tangent radius of the
two defective sites. For comparable shell radii, the lifted chord
integral of d^-2 min(1,(nd)^-4) is
O(r³ min(1,(nr)^-3)) in dimension five. For a true half defect
its d^-1 counterpart is
O(r^4 min(1,(nr)^-4 (1+log(2+nr)))).
For separated dyadic paired radii the chord is comparable to r,
so one instead uses min(1,(nr)^-4) times the full pair scale.
The third-site integration and separation estimates of the
Neumann proof apply unchanged; they bound only the two intact
positive pair factors and fixed site weights. For clarity:
for comparable paired radii, when the third weight has ideal
exponent c its mass exponent is g=5-2c, and the accompanying
factor is O((1+|log r|)(1+r^(g-alpha-beta))) with alpha+beta the
two intact distance exponents. A separated smaller pair radius
s contributes in addition at worst r^-beta s^(g-alpha);
multiplying the smaller site's own s^(5-2a) gives exponent
5-2a+g-alpha>0 in every noncritical or half case, so the dyadic
s sum (also with a log(r/s)) is geometric. At a critical ordinary
pair the bounded third-anchor factor M is used instead.

Thus the effective comparable-shell exponent before dimensionless
cutoff is 8-2(a+b)+min(0,g-3) for ordinary, and
9-2(a+b)+min(0,g-4) for half. At the two critical ordinary
pairs it is 2. The noncritical ordinary exponents at the
three anchors are 3,3,4,4, in total. The three half exponents
are 3,3,4. The possible logarithms do not change these exponents.
Summing below and above r=n^-1 therefore bounds all noncritical
and half terms by O(n^-3(1+log n)^2). At compact nonsingular
sites use the same unweighted radial chord estimates. If the
two defective sites' projected caps are separated, the relative
defect is O(n^-4) times the original full integrable product.
This also covers separated ideal directions.

At a critical ordinary pair, on a small fixed tangent cap let
d0=|z-w| and r=max(|z|,|w|). The lifted d equals d0(1+O(r²))
and theta=(d0/2)(1+O(r²)). Consequently the difference between
D_n(S) and sinc^4(nd0/2) is bounded by
  C r²(1+nd0) min(1,(nd0)^-4).
For nd0<=1 this follows by the smooth sinc expression including
(theta/sin theta)^4; for nd0>1 take the bounded derivative
of sin^4 and compare the exact denominators (nd/2)^4.
Prefactor d^-2 and Haar measure differ relatively by O(r²).
For comparable shells integrate the modified chord envelope
against d0² dd0; when nr>=1 it contributes
O(r² n^-3(1+log(2+nr))). Including the first point's r^5
and paired weights r^-6 yields O(r n^-3(1+log(2+nr)))
per shell, summable. At r<n^-1 this same relative geometry
error is O(r²) and harmless. For unequal endpoint shells d0≈r
and direct multiplication by the two pair masses proves the
same summed order.

Finally the fixed density prefactors differ relatively by O(r),
and the intact third-site factor differs from its limiting M
by O(r(1+log(1/r))) by the prior critical modulus proof.
Where the first ordinary factor is already Fejer-truncated,
the additional difference in that third integration is O(n^-1):
for third-site scales s>=Cr use min(1,(ns)^-4) against its
ideal shell mass O(s), and for s<=Cr charge O(r).
Multiplying these errors by the raw critical shell O(r²
min(1,(nr)^-3)) and summing gives O(n^-3(1+log n)^2).
Replacing the two finite tangent caps by all of R^5 costs
O(n^-3) by the same shell bound with pure tangent powers
on the fixed outer part. This controls the full remainder.

The exact coefficient applies to the sign-preserving lower
trace, irrespective of the failure of low finite degrees to
beat a particular frozen B52 parent on one compact bank.
It is a proved convergence rate for a new positive approximation,
not a numerical extrapolation or a claim to an efficient complete
physical interval at modest n.
