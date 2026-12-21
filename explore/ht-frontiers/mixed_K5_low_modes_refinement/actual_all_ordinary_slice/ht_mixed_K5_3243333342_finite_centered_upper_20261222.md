# Finite centered upper for the actual all-ordinary 3243333342 tail

Retain the complete original physical shape carrier and collision
coefficient of ht_mixed_K5_3243333342_positive_tail_20261222.md.
For J/4 write C=3π^(5/2)/224. If R_K means modes k≥K and K≥4, put
a=K+1/2, x=4/(K+1), and
 B(x)=[(1+6x²+x⁴)/(1-x²)^4−1]/x².
Then the finite one-sided bound is

             R_K ≤ C/a^4 + (32/3) C B(x)/a^6.

For the original Schwinger normalization replace C by π⁴/56.
In particular this proves an explicit O(a^-6) upper overshoot of
the centered leading term; no corresponding lower error is asserted.

Fix j=k+1 and the root p and use normal vectors Y/j,U/j with lengths
P/j,Q/j and chord D/j=|Y−U|/j. The polar pullback metric
dr²+sinh²r dθ² dominates the flat polar metric, so the hyperbolic
distance between the two chart images is ≥D/j. In particular the
shape decay is at most exp[-(P+Q+D)] after multiplying distances by j.
This pointwise bound is invariant under simultaneous negation.

Each log-Poisson function is concave along a geodesic: it is minus
a Busemann function plus a constant, whose second derivative along
unit speed is minus 1 plus the square of its first derivative.
Its gradient norm is 1; hence the sites of total power 3 have log
weight concave and first derivative bounded by 3. Tangents at p
give an antipodally averaged upper on the two moving weights, relative
to the root product, of cosh[3(P+Q)/j]. Indeed the two tangent-linear
exponents are negatives of one another and their absolute size
is at most 3(P+Q)/j. The two hyperbolic volume corrections satisfy
sinhc(P/j)sinhc(Q/j)≤cosh(P/j)cosh(Q/j)≤cosh[(P+Q)/j].
Consequently the full averaged Jacobian/weight correction is at most
cosh[4(P+Q)/j]≤cosh[4(P+Q+D)/j].
All upper estimates multiply positive carriers; no infinite ideal
region is discarded.

By the degree-four homogeneity of the tangent integral, for j>4
the reference tangent bound therefore multiplies the exact leading
j^-5 coefficient 4C by
 S(4/j)=[(1−4/j)^(-4)+(1+4/j)^(-4)]/2
       =(1+6(4/j)^2+(4/j)^4)/(1−(4/j)^2)^4.
The Taylor series of S has only even coefficients, all positive.
Hence (S(t)−1)/t² is nondecreasing for 0≤t<1. Since j≥K+1,
the mode is ≤4 C (j^-5 +16 B(x) j^-7).
Convexity of v↦v^-m implies the midpoint rectangle estimate
 Σ_(j≥K+1)j^-m ≤ ∫_(K+1/2)^∞ v^-m dv, m=5,7.
This gives the asserted bound with exact rational B(x).
