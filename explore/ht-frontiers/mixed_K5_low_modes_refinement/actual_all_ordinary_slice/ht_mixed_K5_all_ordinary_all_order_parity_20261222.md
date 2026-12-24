# All finite orders of centered parity for the two actual ordinary K5 tails

For either pinned all-ordinary physical chart (3333333333 or
3243333342), each mode k has an asymptotic expansion in
(k+1)^(-5-2r), r≥0, to every finite order. Consequently the tail for
modes k≥K has an expansion only in (K+1/2)^(-4-2r).
This is a Poincaré expansion, not a convergent series assertion or
a computation of subsequent coefficients.

Let ε=1/(k+1), and P=|Y|, Q=|U|, D=|Y−U|, T=P+Q+D
in tangent coordinates at the root. For nonzero P,Q put
c=Y·U/(PQ). The hyperbolic law of cosines can be written as
 cosh h-1 = ε²D² F(ε)/2,
 F(ε)= [ (P−Q)²/D² ] sinhc²(ε(P−Q)/2)
      + [ 2PQ(1−c)/D² ] sinhc(εP)sinhc(εQ).
The bracket weights are nonnegative and sum to one. For D=0
the third distance is identically zero and no quotient is needed.
When either vector is zero, omit the second term, which has zero
weight. For real positive ε near zero the exact scaled third
distance is therefore
 h/ε = D sqrt(F(ε)) asinhc(εD sqrt(F(ε))/2).
This extends as an even analytic function across ε=0, uniformly
through arbitrarily small positive D. Here sinhc and asinhc denote
the usual analytic quotients with value one at zero.

For a Poisson factor at a displaced site the ratio to its value
at the root is exactly [cosh(εP)−b sinh(εP)]^(-1) with real
|b|≤1, from the null-vector hyperboloid formula. For a fixed
universal sufficiently small c0>0, all functions just listed are
analytic when |ε|≤c0/(1+T); the denominators and F lie uniformly
near one. Fractional powers use the analytic logarithm zero at
the origin. These assertions are uniform in the root, since only
|b|≤1 is used. By making c0 smaller the scaled distance differs
from D by at most D/4 on the disc, through the convex formula
for F and the analytic quotients. The normal Jacobians are even
sinhc functions. Simultaneously negate Y,U: this preserves all
distances and Jacobians and is equivalent to ε→−ε for the
site factors. Hence their exactly averaged shape integrand,
including exp[-P−Q−h/ε], is even analytic on the common disc
and there is bounded by a universal multiple of exp[-3T/4]
times the true root product. That product is integrable by
the already checked collision star.

For any fixed truncation order, the Cauchy remainder on
ε(1+T)≤c0/2 gives its expected order in ε with a fixed power
of 1+T, integrated against exp[-3T/4] and the same root.
Outside this region, the real positive full integrand is
bounded by the root product times exp[-T+4εT], by the earlier
global upper; take ε≤1/8. Its integrated tail is exponentially
small in 1/ε, as are the tails of any fixed Taylor coefficients
on account of the same Cauchy bound. This proves all finite
even orders for the integrated normal mode factor. The
external ε^5 comes from two 2D normal Jacobians and the exact
harmonic trace coefficient 1/(k+1).

For a=K+1/2 and p>1 the exact sum of (k+1)^(-p), k≥K, is
  1/Γ(p) ∫_0^∞ t^(p−2) exp(−a t) [t/(2sinh(t/2))] dt.
The last bracket has an even analytic series at zero. At each
finite order Taylor expansion on a fixed small interval and
exponential control past it give only a^(-(p−1+2r)).
Finally summing any bounded remainder O(j^-q) costs one power,
so every finite-order mode statement transfers to the asserted
tail expansion. No external spatial cutoff is introduced.
