# Directed reduced Fermi bound for the physical product-rim coefficient

Canonical 2244343341, physical moving product-height coefficient
8 pi sqrt(pi) B_star only. Use the positive rational series for
the certified lower 1.231517366069361. An independent directed upper
here gives the new coefficient interval
[1.231517366069361, 1.746763].
No finite original-cut error is obtained by substituting these
numbers into the asymptotic; the fixed entire period is unchanged.

## Exact 4D reduction and conditional moments

Use the two Fermi measures from the prior B_star proof. Set
p=exp(-|q|) so p in (0,1), t in (-1,1), and
D=1+p²+2pt=(1-p)²+2p(1+t). On either q sign their densities
against dt dp are
  rho= sqrt(1-t²)/(4 pi D),
  rho_star= (p+p^-1)/(8 pi D).
For independent cells on the star and unstar sites, compute
the three marginal conditional means of
  cosh(q)/sqrt(1-t²), |sinh(q)|/sqrt(1-t²), t/sqrt(1-t²).
All masses and moments are enclosed by subdividing into exact
dyadic microrectangles and multiplying interval density times
interval observable by the exact area. Cancellation of sqrt in
ordinary moments is explicit; starred moments divide by that
sqrt, which stays positive on the truncated compact intervals.

The conditional mean H=cosh h is the product of cosh-site means
minus product of t-means and either minus or plus the product
of absolute sinh-site means according to equal/opposite signs.
For its independent support range use
  H=cosh(v-v') + cosh(v)cosh(v') [cosh(q-q')-1],
where tanh v=t; cosh(v-v') is bounded via the positive exp(v)/exp(v')
ratio and cosh(q-q') via p/p' or p p'. Hence no t-sign assumption.
The function exp(-arcosh H) is decreasing and convex on H>=1:
its second derivative is (H²-1)^(-3/2) for H>1. Use the decreasing
function at the upper mean for a Jensen lower, and the chord
secant over the support range at the lower mean for the upper,
intersecting the direct support-range bound. No averaged-distance
approximation is substituted. The two equal sign choices and
two opposite choices yield a multiplicity two for each pair class;
off-diagonal rectangle pairs include both placements of the
starred versus unstarred site, not symmetry of the two measures.

## Four direct omitted-tail ceilings

Write delta=2^-K and Q=log(1/delta). Omit |q|>Q and
|t|>1-delta separately for either of the two sites; sum their
positive bounds even though some omitted subsets overlap.

1. The starred q marginal is
   M(q)=cosh(q) log coth(|q|/2)/(4 pi).
   Use exp(-h)<=exp(-|q-q'|) and the ordinary q marginal
   exp(-|q'|)/8, whose convolution is (1+|q|)exp(-|q|)/8.
   For q>Q, the positive logarithm series gives
   cosh q log coth(q/2)<=(1+delta²)/(1-delta²).
   The starred q-tail upper is
   (1+delta²)/(1-delta²)*(Q+2)*delta/(16 pi).

2. For a starred t-tail, put s=1+t for t near -1. Its marginal
   before q integration satisfies
   cosh q/(cosh q+t) <= 1 + 1/(q²/2+s) there;
   for t positive it is <=1. Integrate against the preceding
   (1+|q|)exp(-|q|)/8, bounding it by 1/8 on the extra singular term.
   The base gives 8 delta and the extra integral
   int_0^delta ds int_R dq/(q²/2+s) = 2 pi sqrt(2 delta).
   Thus a valid starred t-tail is
   [8 delta+2 pi sqrt(2 delta)]/(64 pi).

3. The unstarred t-tail mass is <=delta/2 by its exact unstarred
   t marginal arccos(t)/(4pi). The unstarred q-tail mass is
   delta/4 by its exact exponential marginal. For either tail
   the convolution of M with exp(-|q-q'|) is <=1/pi uniformly in q'.
   Indeed M>=1/(4pi); the remaining positive excess has full
   L1 mass 1/(2pi). This follows by expanding, for q>0,
   cosh(q) log coth(q/2) in the two exponential sequences
   with exponents j-1,j+1 and coefficient 1/j (odd j>=1).
   Remove the constant j=1 term. Its half-line excess integral
   is 1/2+sum_{n>=1}2/[(2n+1)^2-1] = 1 by telescoping.
   The constant convolution is 1/(2pi) and the excess term
   is at most its L1 mass. Together the two unstarred tails
   charge at most 3 delta/(4pi).

The code uses Q<7 K/10, proved log2<.7 by its elementary exponential
series, and outward-rounded versions of these tail formulas.

## Directed coefficient replay

g++ -O3 -std=c++17 -fno-fast-math ht_mixed_K5_product_cut_Bstar_directed_fermi_moments_20261221.cpp -o bstar
./bstar 32 16 1 16

Compiler arithmetic is ordinary IEEE binary64, no fast math.
Every arithmetic result is expanded by relative 2^-49 plus minimum
normal positive; this exceeds binary64 round-to-nearest error, also
on the finite compensated min/max endpoints and conservative
square-root intervals. Dyadic mesh endpoints/split steps are exact.
No exp/log is evaluated numerically: q dependence is p-rational or
square roots, and log2 in the tail is bounded by 7/10. Prior shared
interval framework pin applies; output decimal is conservatively
rounded above from the reported high endpoint.

60 by 61 site rectangles and 256 micros per rectangle; pair
loop hard cap 20 million ordered contacts. EXIT0, about 3.54 seconds.
compact B_star [.022904919832280112,.039031126470933486],
all four omitted charges <=.00018089043129912861.
The directed physical upper is 1.7467629722315363, rounded to
1.746763. Independent rational lower credited once only.
