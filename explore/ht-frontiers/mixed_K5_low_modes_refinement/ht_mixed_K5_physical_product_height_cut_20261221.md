# Actual mixed K5 product-height cut matched to half-edge quadrature

Canonical fixed real mixed K5 label 2244343341. Let T(k) be the
physical moving integral on R_x R_u < k, with x,u the projected half
pair, 0<k<1. The proof applies both to pure mode0 and to the full
positive J moving kernel, in the accepted physical normalization.
This directly controls the low-product region where the angular
shifted-resolvent collision rank bound deteriorates. It does not
change an existing whole-period bracket unless the complementary
compact region is separately integrated.

## Finite direct error bound

Use verified Busemann balanced radial bounds from
ht_mixed_K5_finite_spare_ideal_split_two_sided_proof_20261221.md.
The retained site height densities are bounded by 2^(-1/4) each.
The spare density per dr is bounded by A+C sqrt(r)+E r, with
A=1/(2sqrt2), C=sqrt(2/sqrt3)/(2sqrt2),
E=(1+sqrt3+pi/2)/(2pi sqrt2). The exact positive transfers to
the spare and J or J0 are <=1, while the retained edge is bounded
by min(x,y)/max(x,y), writing x=R_x,y=R_y. Integrating y first gives
x(1/2+log(1/x))=k0(x). For fixed x integrate spare height to
h=min(1,k/x), and use D0=128 sqrt(pi)/sqrt2. The result is
\[
 T(k)\le D_0\left[
   \tfrac32 A k+\tfrac{10}{3}C k^{3/2}
   +\tfrac12 E k^2(\tfrac12+\log(1/k)+\tfrac12\log^2(1/k))\right].
\]
Indeed the three integrals of k0(x)h^p for p=1,3/2,2 are bounded
respectively by (3/2)k, 5 k^(3/2), and exactly the displayed k²
factor. The first two follow by using h<=k/x on the full interval,
and the last by splitting x at k. No asymptotic fitted remainder
enters this finite comparison.

Rational outward ceilings at k=10^-4,10^-5,10^-6 respectively:
 .00878, .000862, .000086.
For replay use D0<161,A<.354,C<.380,E<.485,
log(10)<7/3 (finite positive exponential terms suffice), and
sqrt(k)<=1/100,1/316,1/1000, respectively. The actual best uniform
spare cut can still have a better error for a different geometric
partition; the product cut makes that region match angular work.
On its complement both R_x,R_u>=k, and the collision-only shifted
quadrature rank guarantee is ceil sqrt(3pi²/(8k epsilon_ang)).
The projected pair-gap branch of the selective rule may reduce it.
To use the compact mesh theorem also impose a retained y floor,
charging its already-certified physical retained-rim bound, without
assuming the cut pieces are disjoint (the union bound is safe).

## Sharp coefficient and quantitative small-cut comparison

Use nu=(2/pi)P0^(3/2) P3^(3/2) P5 dA and the fixed-site spare
normal expansion from
ht_mixed_K5_physical_spare_linear_quantitative_remainder_20261221.md.
Define
  B_star = int R_x^-1 exp(-h_xy) dnu(x_site) dnu(y_site).
For fixed retained sites the rescaled spare leading weight is
the known coefficient density, but its r integration has length
min(1,k/R_x); hence its leading normalized limit is B_star.
Justification is by the preceding balanced bound, divided by k:
after conditional spare integration it is dominated by a constant
times min(x,y)/(x max(x,y)) against the bounded retained height
marginals. This is integrable by int k0(x)/x=3/2, and likewise
dominates the limiting coefficient. Therefore T(k)/k tends to
8 pi sqrt(pi) B_star for either physical moving kernel.

There is also a quantitative remainder with finite but unoptimized
constants. Remove either retained height below eta. The physical
majorant, and the same radial estimate for the limiting two-site
density dnu dnu, cost O(k eta (1+log(1/eta))):
int_0^eta k0(x)/x dx=eta(3/2+log(1/eta)), and
int_0^1 min(x,y)/(x max(x,y)) dx=2-y for each fixed y.
On the complement use the same exact spare profile partition as in
the one-height proof, with epsilon=k/eta and anchor transverse cap
|z|<=Z. For the high-|z| balanced charge use the actual interval
length k/x under that integrable retained majorant, obtaining
O(k Z^-3/2). The limiting transverse tail is even smaller.
The off-arc and secondary-arc terms are bounded by their prior
absolute estimates with epsilon=k/eta, namely
O(k³ eta^-6) and O(k⁴ eta^-7 (1+Z)^(3/2)).
The main arc shape relative error is
O((k/eta)(1+Z)/eta), and multiplies a limiting total O(k), because
B_star is finite. Set eta=k^(3/11), Z=k^(-2/11). Then
T(k)=8 pi sqrt(pi) B_star k + O(k^(14/11)(1+log(1/k))).
This asymptotic is not used as a finite bound.

## Reduced physical coefficient comparison

In the prior Fermi coordinate q=log|z|, t=tanh(v) with upper-half-plane
ideal anchors infinity,0,-1, the polar center is i. Its height
satisfies R^-1=cosh(q)/sqrt(1-t²), by the exact formula for hyperbolic
distance to i. Since dnu=sqrt(1-t²)dt dq/[8pi(cosh q+t)], the R^-1
weighted q marginal is cosh(q) log coth(|q|/2)/(4pi).
The other exact q marginal is exp(-|q|)dq/8. The hyperbolic metric
gives h_xy>=|q-q'|, and its one-dimensional exponential convolution
against that other marginal equals (1+|q|)exp(-|q|)/8. Hence
  B_star <= [pi²/16+5/4+7 zeta(3)/8]/(16pi).
To evaluate this upper, expand
log coth(q/2)=2 sum_{j odd>=1}exp(-j q)/j, q>0, and use
cosh q exp(-q)=(1+exp(-2q))/2. Integral of the remaining
(1+q) factors gives the sums of 1/j², 1/j³, 1/[j(j+2)] and
1/[j(j+2)²], with elementary odd zeta or telescoping evaluations.
Everything is positive before summing.

As R_x<1 almost everywhere the coefficient B_star strictly
exceeds the prior positive B. Accordingly the outward physical
coefficient interval includes [.5999440603674705,2.588]:
the lower endpoint is the verified ordinary-spare leading
coefficient lower, while the upper follows by the explicit sum
and the elementary zeta(3) tail integral after 20 terms.
No numerical recognition or asymptotic substitution into the
finite-tail bound is used.
