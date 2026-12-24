# Entry 10: disjoint remaining high-radius macroregion

This certificate concerns only 1<a<8, 8<=R<8a with the small angular
mask b>=1/8, in both ordinary radial orientations. Here a and R are small
and large ordinary distances from the zero focus. The high focal angular
sphere is full. The region excludes by construction the exterior above
64, the band with both radii >=8, and the earlier R>=8a strict-hierarchy
certificate. The cap removed at the small displaced focus agrees with the
separated-strip partition since the other vertex is at distance at least
7 from that focus. No new volume is omitted at the partition seams, which
are null.

Use angular L=12, high radial reciprocal Taylor degree 15 and exact
low rational Bernstein at resolution 64. The normalizations and angular
addition identity are pinned in the earlier entry-10 established
certificates. Large angular tails are bounded by 6.481766210e−7 (physical-u
large) and 3.889612893e−7 (physical-v large). High Taylor errors are
2.928748190e−7 and 9.907717827e−8, respectively. They are independent
majorants and must be added.

At t=R^−1, delta=b_high−R, the normalized height and radius-squared are
polynomials in t,delta. After retaining the Taylor polynomial of degree
15, the high exact monomial integrals over delta and t produce rational
polynomials in a^−1 and a possible log(a) term. In u-large the leading
log at angular degree zero cancels exactly; in v-large no such term occurs.
After combining all coefficients, the remaining two signed rational
prefix integrands have 1480 and 1699 numerator terms, over respectively
a^34 b² (1+a+b)^3 and a^34 b³ (1+a+b)^4. All high and low polynomial
coefficient arithmetic is exact rational. A six-term independent direct
large-factor quadrature samples orientation/exponents and agrees, but is
not used for error certification.

For each small radius interval with endpoints in [1,9/8,5/4,3/2,2,5/2,3,4,6,8],
use affine radial interpolation and b between max(a−1,1/8) and a+1.
Include the two-dimensional chart Jacobian in the signed numerator.
Split its exact Bernstein coefficients into positive and negative sums.
These Bernstein polynomials are nonnegative on the unit square, so
bounding each denominator factor by its extrema at all four corners of
each of the 64x64 boxes gives a rigorous interval after integrating the
two numerator polynomials exactly. The arithmetic uses exact integer
grid primitives and only converts signed cell bounds to outward doubles
before summing. No QMC evaluation is used.

Pinned replay files:
- [signed Bernstein replay](remaining_nonplanar_entry10_high_angle_bernstein.py), `12 15 u 64` and `12 15 v 64`;
- [angular tail](remaining_nonplanar_entry10_high_angle_angular_tail.py), `12 0 u/v`;
- [radial tail](remaining_nonplanar_entry10_high_angle_radial_tail.py), `12 15 u/v`;
- [exact log cancellation](remaining_nonplanar_entry10_high_angle_log_cancellation.py), `12 0 u/v`;
Both orientations, all 18 bin groups, the exact log cancellation, and the two omission bounds were independently cold-replayed.

**Large physical v, whole orientation.** Prefix
[0.0000980795945535580,0.000125379173764899], radial and angular omitted
mass <=0.000000488038467570, entire oriented integral
[0.0000975915560859880,0.000125867212232469]. The guarded replay completed
all nine radial panels.

**Large physical u, whole orientation.** Prefix
[0.0000459339806316297,0.0000569699571764060], radial and angular omitted
mass <=0.000000941051440000, entire oriented integral
[0.0000449929291916297,0.0000579110086164060]. The guarded replay completed
all nine radial panels.

**Both orientations of the entire disjoint macroregion (b):**
[0.0001425844852776177,0.0001837782208488750].
The previous disjoint covered subtotal together with macroregion (b) is
[0.00033376292,0.00102793634]. In particular there is no unintegrated
regular high-radius region left outside the earlier exterior, strict
hierarchy, annulus, and focal certificates. The only remaining global
sign gap lies in the explicit regular compact remainder with the larger
ordinary radius <8. This does not claim the sign of the full entry.

Independent direct elliptic chart QMC, used only as a normalization and
orientation diagnostic, gives u approximately 5.10e−5 and v approximately
1.106e−4, inside the two rigorous enclosures. No QMC result enters the
bounds.