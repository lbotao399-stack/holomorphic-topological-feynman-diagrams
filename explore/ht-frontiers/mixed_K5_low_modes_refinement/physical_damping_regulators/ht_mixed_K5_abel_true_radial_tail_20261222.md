# Sharper true-radial Abel tail and one signed finite-prefix carrier

For E=1344344331 and A=2244343341 in physical J/4, take the
same Abel regular difference and prefix of k=0,...,N−1.
The omitted weighted tail is at most

 (7√π/80) (1+(23/4)/(N−19/4))⁵ / (N−21/4)²,   N≥6.

At N=32 this is <.000580. It improves the older .004475
cap without any mode-grid reconstruction. No sign of the
completed E−A comparison is claimed.

## Use true perimeter in the homogeneous radial bound

In joint normal tangent coordinates choose rays (rY,rU)
normalized to tangent perimeter one. Along each fixed ray the
true perimeter ℓ(r) is convex: the root-edge distances are
linear in r and the distance between the two unit-scaled
geodesics is convex in the hyperbolic plane. Also ℓ(0)=0
and ℓ(r)≥r by the normal polar metric comparison. The positive
root-edge term makes ℓ strictly increasing. Almost everywhere
ℓ'≥ℓ/r, so the exact change of radial variable satisfies
 r³ dr ≤ ℓ³ dℓ.
Normal Jacobian factors are handled separately as before. This
retains the same direction volume and improves the constants by
avoiding replacement of powers of geometric perimeter by twice
the tangent perimeter.

Use the [prior actual signed tilt bound](ht_mixed_K5_abel_fifth_certified_prefix_tail_20261222.md)
|E−A|≤(9/16)L² e^(3L/4), for true L=ℓ. The Poisson ratios and
volume correction cost ≤exp[(9/2)(P+Q)]≤exp(9L/2). Exterior
pair factors cost at most exp(−L/2), and the mode yields
exp(−kL). Thus the net exponent is exp(−bL), b=k−19/4.
The beta bound is J_k≤1/(2b²)+L/(2b) for b>0. Using the
true radial estimate and exact normalized tangent moments, the
two integrals contribute respectively 20/2 and 120/2, times
the common factors (9/16)(8√π/15)b^-8. This proves
 |a_E,k−a_A,k| ≤21√π/(k−19/4)^8.
Now k+1≤b(1+(23/4)/(N−19/4)) and the convex midpoint bound
on the remaining b^-3 series proves the stated regular tail.

## One finite-prefix integration, with positive part bookkeeping

On the common centered physical carrier write C_y=cosh(Y/2)≥1,
D_x=cosh X≥1, using X,Y from the preceding comparisons. The
exact signed tilt difference has a stable difference-of-positive
factorization
 E−A = (C_y−1)(4C_y²+2C_y−1)
       − (D_x−1)(2C_y²−1).
Both displayed terms are separately nonnegative. In particular
C_y−1 and D_x−1 can be evaluated as 2 sinh²(Y/4) and
2 sinh²(X/2) so that near equal sites there is no cancellation
in either positive score.

For t=nw² in [0,1], define the single positive polynomial
 Q_N(t)=Σ_(k=0..N−1) (k+1)^5 t^k.
Replace ONLY the geometric mode denominator in the positive
paired β integral by Q_N, evaluated with directed positive
Horner arithmetic. This performs the finite weighted prefix
before spatial integration, and does not invoke the all-mode
rational pole. Multiply that SAME prefix carrier by each of the
two scores, sum their directed lower/upper enclosures separately,
and subtract the two intervals once. In particular, on compact
profile cells where distances and s coordinates have interval
ranges, straightforward positive interval evaluation applies,
including collision cells. Sharper positive mean/geometry
bounds can replace those ranges without changing ownership.
The compact complement is needed for a complete numerical result:
the two scores together are bounded by a constant times the two
actual E and A densities (from their explicit positive
multipliers), and Q_N weights each mode by at most N⁵. Thus
existing whole-positive rim bounds for those true labels can
be multiplied by N⁵ on a matched omitted region. This last
generic fallback may be loose, so for a useful computation
the same true-radial estimate can control large-perimeter leaves
and the exact site-star tail bound should be kept for ideal rim.
No compact interval alone can be mistaken for a full prefix.
Only a directed signed prefix gap exceeding the certified tail
decides the sign of the complete Abel regular comparison.


Independent arithmetic replay passed; it does not evaluate the prefix.
