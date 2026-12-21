# Endpoint-Christoffel positive lower: sharp global mode-zero improvement

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


Canonical real fixed mixed K5 2244343341, actual physical moving
mode zero I in the same normalization as the Neumann and squared
Fejer sharp global theorems. This is an exact convergence-order
and leading-constant result, not a new finite-degree period bracket.

For n>=2 define the normalized shifted Legendre endpoint kernel
\[
 P_n(S)=\frac1{n^2}\sum_{j=0}^{n-1}(2j+1)L_j(2S-1).
\]
Here L_j is the normalized classical Legendre polynomial, L_j(1)=1.
Use the lower polynomial (1-P_n(S)^2)/(1-S) for both ordinary
normalized resolvents, and its exact positive arcsine-Stieltjes
average for the half edge. Denote the physical resulting trace by
I_L,n. Then
\[
 0\le I-I_{\rm L,n}=\frac{C_*}{n^2}+o(n^{-2}),
\]
where C_* is the exact prior physical Neumann leading coefficient.
At polynomial degree D=2n-3, the sharp leading term is 4C_*/D²,
smaller than 8 log(2) C_*/D² for squared Fejer at the same degree
by the factor 1/(2 log(2))=.72134... . A nonnegative hybrid
residual S^K times the squared Fejer profile retains its old
leading constant when K=o(n²); this comparison includes such
subquadratic-degree hybrids as a leading-n family, and equal
total degree does not improve their leading constant. No
minimax claim is made against all nonnegative polynomials or all
possible rational approximants.

## Exact positive polynomial and endpoint localization

The normalized weights in P_n sum to one, and |L_j(x)|<=1 for
real |x|<=1, so |P_n|<=1 on [0,1] and P_n(1)=1.
The divided polynomial has degree 2n-3 and pointwise lies
between zero and (1-S)^-1. Averaging against the positive
arcsine law for the half edge retains the lower direction.
All coefficients are rational (including the arcsine moments),
so they can be put into the same exact signed-monomial trace.

Shifted Legendre orthogonality gives the exact Christoffel mass
\[
 \int_0^1 P_n(S)^2 dS=1/n^2,\qquad
 \int_0^1(1-S)P_n(S)^2dS=1/(2n^3).
\]
For the latter formula the ordinary three-term recurrence gives
int (2S-1) P_n²=(n-1)/n³: off-diagonal j,j+1 contributes
(j+1)/n^4 twice, summed from 0 to n-2. The Christoffel minimizer
for the first integral among real polynomial squares with
degree(P)<=n-1 and P(1)=1 is unique. This follows by applying
Cauchy to endpoint evaluation in the Legendre orthonormal
basis; equality exactly gives the indicated kernel.
In particular it minimizes the flat tangent endpoint mass
surrogate with its sign bound inactive because |P_n|<=1.

Away from S=1 the Christoffel-Darboux identity
  P_n(S)=[L_{n-1}(2S-1)-L_n(2S-1)]/[2n(1-S)]
gives n² P_n²<=1/(1-S)², and n²P_n²→0 at each fixed
0<S<1. For the latter, the elementary Laplace representation
L_j(x)=pi^-1 int_0^pi (x+i sqrt(1-x²)cos t)^j dt
shows L_j(x)→0 when |x|<1 by dominated convergence.
The possible X=1 endpoint (X=1-S) has zero measure in all
physical chord and Stieltjes pushforwards here.

For the tangent Bessel description, Christoffel-Darboux also
identifies P_n with normalized Jacobi P_(n-1)^(1,0)(2S-1).
Its hypergeometric power series at S=1 has kth term at
S=1-z/n² equal to (-z)^k times product_(l=1)^k(1-l²/n²)
divided by k!(k+1)!. Thus for bounded z it tends to
J_1(2sqrt(z))/sqrt(z), with uniform convergence by that
absolutely convergent majorant. At scaled chord d this is
2J_1(d)/d. Its squared radial moment is 2:
d/dr (J_0(r)²+J_1(r)²)=-2 J_1(r)²/r, with sum at the origin
one and vanishing at infinity. This agrees with the flat
Christoffel mass and with the Gaussian normalization of C_*.
The physical proof below does not require a uniform
Bessel approximation or asymptotic Jacobi tail estimate.

## Full physical transfer: chord coarea controls the endpoint

For an ordinary edge let X=|xi-eta|²/4 in its own S^5 pair lift,
and push forward the exact positive unprojected ordinary
kernel times the other exact projected factors to X. This is
a finite measure by the known physical convergence. At chord
length delta=|xi-eta|, write
  eta=(1-delta²/2)xi+delta sqrt(1-delta²/4) omega,
where omega is uniformly angular on S^4 in the tangent space
of xi. The exact ring element is a fixed sphere constant
times delta^4(1-delta²/4)^(3/2) ddelta dOmega.
Multiplication by the ordinary defect kernel 2/delta² and
change X=delta²/4 leave density proportional to delta times
the remaining weighted fixed ring integral. All lifts remain
pair-local; the third projected factor is subsequently integrated
and is not given a spurious common transverse angle.

At the critical old pair xy near -x, or yu near +x,
the density of this pushforward tends to the respective C_e
from the Neumann theorem as X approaches zero. Here is a
fixed-ring proof, as opposed to a weak approximation assumption.
Use a smooth orthonormal tangent frame near the ideal anchor;
first site tangent coordinate delta z yields limiting tangent
coordinates z and z+omega for the two sites, with omega on
the unit S^4. The ideal density product scales as delta^-6 and
the first site volume as delta^5. Excise radius eps*delta about
the ideal anchor for either site: by ring symmetry one integrates
the closer site's density, while the other is at distance
at least (1-eps)delta, giving relative omitted order
eps^(5-2a) or eps^(5-2b). At radius larger than M*delta,
both sites are comparable since their mutual chord is delta,
and the first-volume shell times the two density powers
is O(r^-1); its relative tail is O(1/M).
On the remaining compact, punctured rescaled ring the
convergence is uniform, and the critical conditional third
factor converges to its known M_A. Thus the ring after multiplication
by delta converges to its full Euclidean Riesz value,
with the same anchor constants and Haar factors as before.
The Euclidean fixed-radius ring integral equals the old Riesz
coefficient at unit displacement, integrated over S^4; this
follows by integrating first over z for each omega.
Identifying the normalization is also immediate by integrating
this limiting density against the old residual (1-X)^K:
int_0^1 (1-X)^K dX=1/(K+1) and the density limit then gives
precisely C_e/K. Hence the two ordinary density limits add
to the already independently normalized physical C_*.

The other ordinary pieces have density tending to zero at X=0.
For details use the established fixed-third-site shell estimates
from the sharp Neumann proof. On a comparable pair shell of
greater ideal radius r>=c*delta, the first-site volume and two
ideal weights multiply the intact third-site bound to
O(r^(sigma-3)(1+|log r|)), with ordinary effective exponent
sigma=8-2(a+b)+min(0,g-alpha-beta), using the cardinals of the
two intact distance kernels (alpha+beta=3). The extra delta
in the X-density is as above. Summing r>=c*delta gives
O(delta (1+|log delta|)^2) when sigma>=3, as holds at each
noncritical ordinary anchor. If one pair radius is much smaller
than delta, the other is ~delta and integrate the smaller-site
shell as first site using ring symmetry. The extra third-site
term delta^-beta s^(g-alpha) is integrable geometrically at
s<delta because 5-2a+g-alpha>0 in those cases; hence the same
density estimate. Away from ideal caps bounded site weights and
third factor give O(delta); small chords cannot meet two disjoint
anchor caps. No formula at the antipodal chord endpoint is
required beyond finiteness and no atom.

For the half edge first use its true exact unprojected mass
proportional to X^-1/2, keeping the two attached ordinary
factors. Its X-density now gets delta² times the fixed ring,
rather than delta. The effective exponent is
sigma=9-2(a+b)+min(0,g-alpha-beta), alpha+beta=4.
The comparable shell ring sum uses r^(sigma-4); all half
cases have sigma>=3, so the X-density is
O(sqrt(X)(1+|log X|)^2), including the separated-smaller-shell
correction by the same positive exponent check. Compact
non-anchor regions are easier with bounded third factor.
To pass to the exact Stieltjes residual argument, let
Y=1-lambda S=X+(1-X)(1-lambda), lambda arcsine. Conditional
on the true half mass and X, the probability density in Y is
\[
 \frac{\sqrt X}{\pi Y\sqrt{(Y-X)(1-Y)}}\,dY,\qquad X<Y<1 .
\]
Its weight integrates to one by the exact arcsine resolvent.
Combining the preceding X-density and integrating X between
0 and Y therefore gives a Y-density
O(sqrt(Y)(1+|log Y|)^2), again vanishing at zero. There is no
atom at Y=1 (the singular endpoints of the arcsine law are
integrable and the X=1 chord has zero mass).

## Apply the endpoint residual to the physical telescope

For any of the ordinary or half positive pushforward measures
just described, away from X=0 apply dominated convergence to
n² P_n(1-X)² using the CD bound; at the endpoint use its proven
local density limit and exact flat Christoffel mass. This gives
n² times each isolated defective-edge integral tending to its
density limit. The half contribution is therefore o(n^-2).

In the actual product telescope some attached ordinary factor
is already approximated. This does not change the contributing
critical density limit jointly as n→∞ and X→0. For third point
outside any fixed small copy of the critical anchor cap the
attached ordinary X is bounded away from zero if both paired
sites approach the ideal anchor, and CD makes its relative
defect uniformly O(n^-2). For third point inside that cap,
the verified critical third-factor Lorentz estimate bounds its
total uniformly by O(cap radius) under the full positive
integrand, hence also under the lower surrogate. The
same small/large first-site ring cuts and uniform positivity
then prove the joint density limit C_e. Noncritical and half
terms can simply be bounded by their isolated full defects.
This completes the full physical sign-preserving global rate.

The proof supplies strict leading-constant comparison at fixed
degree against the staged squared-Fejer family, independently
of finite-degree comparison against an existing archive
surrogate. No numerical finite-n remainder is implied here.

## Independent normalization check

For probability Haar on S5, the ordinary fixed-chord prefactor is \((32/(3\pi^4))\delta\) after inserting \(2/\delta^2\) and converting the chord to its squared relative variable. The two Riesz and site factors give \(4/(3\pi^2)\) and \(1/12\) before the common physical prefactor and the intact third-site factors. These match the two terms of the previous Neumann constant independently. On noncritical and half-edge smaller separated shells the minimum positivity exponent used in the radial comparison is two, including the two opposite-collision anchor caps.
