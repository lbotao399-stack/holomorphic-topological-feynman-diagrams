# Three analytic native bands at large source; what remains between them

Scope: positive fixed-source linked density only. This is not a
uniform all-X curvature or all-source theorem, and gives no numerical
effective threshold. There is already a separate non-effective
eventual *physical* theorem. The intent here is to identify sharper
native asymptotic regions that might make its threshold effective.

## 1. Exact discrete covariance target

In the positive Catalan form each term of ρ has weight proportional
to u_j c_jk X^k (1-X)^(2j+3-k), with c_jk≥0. Normalize these weights
to a joint (j,k) law at the given (λ,X). For m=Xρ and D_X=X∂_X,
direct differentiation gives
 (1-X) D_X log m = E[k+1−(2j+4)X],
 (1-X)^2 D_X² log m =
    −X E[2j+3−k] + Var(k−2jX).
These expressions are exact: the curvature of the individual
monomial supplies the first term and the mixture log-derivative
variance the second. The activating branch (V≤0) means the first
displayed expectation is nonpositive. A useful direct target is
Var(k−2jX)<X E[2j+3−k] only under that posterior constraint;
an all-support posterior curvature inequality is unnecessary.

## 2. Fixed interior: strict eventual sign for the linked mixture

On each fixed compact I⊂(0,1), use
  ρ_j=(1-X)^(j+2) g_j(1) A_j(X),
  A_j → (2-X)/X³ in C²(I),   g_j(1)~const*j^-3/2,
from the native compact-interior saddle. The A_j are positive
and log derivatives through second order uniformly bounded there
(absorb the finitely many small j). Let t=λ√(1-X).
The posterior law of j at fixed X is the even Poisson(t) law on
2j, tilted by g_j(1) A_j(X). Uniformly in X∈I,
 E[j]∼t/2 and Var(j)∼t/4.
Reason: under the even Poisson law the centered and scaled
(2j−t)/√t tends to the unit Gaussian, and its fourth moments
remain bounded; this follows directly by differentiating the
conditional mgf cosh(t e^z)/cosh t, or by Poisson moment expansion
with exponentially small alternating moments. On typical windows
j/t→1/2 the tilt divided by g_floor(t/2)(1) A_∞(X) tends to 1,
uniformly, and is bounded on j∈[t/4,t]. Outside this window
Poisson exponential tails absorb the polynomial ratio, including
all first and second centered moments. Hence the same normalized
centering and variance limit hold after the tilt; no analytic
continuation of the complex Poisson saddle is being assumed.

For each mode the weighted D_X log-slope equals −j X plus a
uniformly bounded correction on I; mode weighted curvature equals
−j X plus bounded correction. In the variance term the bounded
correction adds O(√t) by Cauchy–Schwarz. Thus
 (1-X)^2 D_X² log(Xρ)
   = −X E[j] + X² Var(j)+o(t)
   = −t X(2−X)/4+o(t)
uniformly on I. This yields a new strict eventual compact-interior
native curvature statement for the linked mixture, stronger than
assuming each mode's sign transfers automatically. The coefficient
−X(2−X)/4 is strictly negative on I.

## 3. Right edge: exact λ² scaling with strict curvature

Set y=λ²(1-X), 0≤y≤R fixed. In the same q factorization,
  ρ=(1-X)^2 F_λ(y),
  F_λ(y)=Σ_{j≥0} y^j g_j(1−y/λ²)/(2j)!.
For every fixed real or complex disk in y, this converges with
at least two derivatives (locally normal convergence) to
  F_∞(y)=(48/5) Σ_{j≥0} y^j/[4^j j!(j+2)!].
Justification: the degree j+1 positive Bernstein coefficients of
g_j are at most (2j+4)*2^(2j+3), because the native ambient
density coefficients are bounded by 2j+4 and quotient conversion
is multiplication by binom(2j+3,k)/binom(j+1,k).
For bounded y the resulting absolute geometric-in-j bound on
g_j at X=1−y/λ² is absorbed by (2j)!, uniformly for λ≥1.
The exact edge value supplies the displayed limit termwise, and
Cauchy gives derivative convergence. F_∞ is strictly positive
on every bounded nonnegative y interval.

To see log-concavity of F_∞ in y≥0, normalize its positive
power series weights to a law on j. The conditional ratio
 (j+1)w_(j+1)/w_j = y/[4(j+3)]
decreases with j. For y>0, putting R_j=(j+1)w_(j+1)/w_j,
 E[J]=E[R_J], and E[J(J−1)]=E[J R_J].
Hence Var(J)−E[J]=Cov(J,R_J)≤0. As
 y²(∂_y² log F_∞)=Var(J)−E[J], log curvature is nonpositive,
including y=0 by continuity.

The exact weighted identity for the physical radial factor is
 (1-X)^2 D_X² log(Xρ)
   = −2X + y²[X²(∂_y² log F_λ)−X λ^-2 (∂_y log F_λ)].
On bounded y this is eventually strictly negative uniformly
(indeed ≤−1 for sufficiently large λ depending on R). This
proves strict native curvature in the right-edge window
1−X≤R/λ², including uniform approach to the endpoint. It is
independent of the finite Bernstein-strip result.

## 4. Left scaling and missing overlap

For z=(λ/2)X in fixed compact sets, the established scaled native
density and derivative convergence give limiting profile
m(z) proportional to z e^-z(1+2z). Its log-z curvature is
 z(1−4z−4z²)/(1+2z)²; its log-z slope is
 1+z(1−2z)/(1+2z), crossing zero at z=(3+√17)/4.
The activating y direction requires nonpositive log-z slope;
compact convergence therefore gives the strict curvature gate
where needed on every fixed bounded positive z range, including
a sign-safe overlap on either side of its one limiting crossing.
For z very small the limiting slope is bounded positively; its
sign transfers via the established derivative convergence up to z=0.

These three analytic bands still leave growing moving transitions:
λX→∞ with X→0, and λ²(1−X)→∞ with X→1. The trouble cannot be
dismissed by pointwise modes or raw Poisson concentration: the
posterior in j is shifted near X=1 and logarithmic slope variance
is positive. A viable structural completion would bound the exact
posterior variance from Section 1 uniformly in those transitions,
or obtain uniform saddles with enough derivatives to overlap the
compact left/right bands. The original physical large-source proof
instead needs quantitative compact C² convergence and two scalar
tail constants to set a numerical threshold. Neither route has
been completed here, so citing a numerical λ threshold would be
unjustified. No execution or publication.
