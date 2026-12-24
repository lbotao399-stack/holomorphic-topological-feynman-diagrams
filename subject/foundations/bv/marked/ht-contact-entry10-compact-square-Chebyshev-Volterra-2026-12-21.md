# Compact regular square above radius two: finite signed prefix strategy

The full square 2<=r,s<=8 is a disjoint remaining A region (boundaries
ignored). Both focal angular spheres are full. Retain Coulomb modes
through angular degree 24 and use the independent absolute angular
tail bounds previously staged for this square. Do not also count the
true collision tube as a separate signed contribution: the approach
keeps the full square and handles equal ordinary radii directly.

For each exact separated angular factor, put t=1/r and delta=b−r.
The measure d r d b = t^−2 dt d(delta), with the radial endpoint
order reversed. Normalized height X=−delta+t(1−delta²)/2,
and normalized transverse squared radius
Y=(1−delta²)(1+t*delta−t²(1−delta²)/4). Remaining denominators are
1+t*delta and 2+t(1+delta). Thus each local factor is a known
integer t power times a polynomial in X,Y (and Legendre derivative)
times integer powers of those two positive denominators. Angular
Gauss is performed in delta, on eight fixed panels, with analytic
remainder bounded on each doubled complex disc. Exact rational
Legendre polynomial coefficient sums provide complex-disc bounds.

For the radial part, subdivide reciprocal t from 1/8 to 1/2 with
rational cuts j/240, j=30,34,40,48,60,72,80,96,108,120. On each
panel interpolate the local signed angular factor on near-Chebyshev
rational nodes. Each node is bracketed as a root of the exact
Chebyshev polynomial with rational sign checks. If G is radial
interpolation degree plus one, the node polynomial on [-1,1] has
absolute bound
2^(1−G)+G*epsilon*(2+epsilon)^(G−1),
where epsilon is the enclosing displacement from the true Chebyshev
root. The Lagrange remainder follows from Cauchy on radius 2h around
any real point (h is the radial panel halfwidth). Containment in
radius 3h around the panel centre is enforced analytically in the
factor norms. All points avoid the t=0 pole and fixed complex discs
miss the two normalized denominator zero sets by explicit positive
lower bounds. This error is separate from the angular Gauss node
integration error, which enters the intervals for exact nodal values.

On distinct radial panels the ordered domain is rectangular and the
interpolants integrate independently. On the same radial panel the
ordered domain is a triangle. For canonical node basis L_i on [-1,1],
use the exact rational matrix

   T_ij = integral_{-1}^1 dx L_i(x) integral_{-1}^x dy L_j(y).

The outer x refers to the larger reciprocal coordinate (smaller
ordinary physical radius); the inner y to the opposite vertex.
This orientation is used separately for the physical u/v labels.
Compute T by polynomial coefficients and exact elementary moments.
The efficient integer construction uses common dyadic node scale
and a common factorial-free moment denominator. The matrix is not
a symmetric half of the tensor-product weights. On every rectangular
or triangular radial chart add the two signed interpolation-product
errors by interval norm bounds times the exact chart area.

The guarded checker uses long-double outward intervals and rational
bracketing at moment-theory boundaries. Pure algebra of triangle
weights and signed basis coefficients is opposite to deleting a
diagonal band. The diagonal and every ordered radial chart remain
included. No full signed numerical claim is made until the two
guarded runs finish and agree with independent orientation checks.

Replay ht-contact-entry10-compact-square-Chebyshev-Volterra-2026-12-21.py
with angular degree, radial node count, larger physical vertex label,
angular Gauss node count, currently `24 24 u 24` and `24 24 v 24`.

### Audit of the normalized Gauss weight and certified cross block

The inherited Legendre quadrature helper returns weights with total one,
so the angular delta rule requires twice each raw weight. The triangular
and unit radial rational weights already have total two and do not need
this correction; the durable angular implementation now asserts the
angular interval weight sum encloses two. This factor was diagnosed by
the independent direct elliptic chart, which agreed with a factor-four
correction on the complete two-vertex intermediate result in both
orientations.

The earlier running prefix interval remains a mathematically valid
fallback after multiplying by four: its local angular node point
rule was Q(f)/2 where Q is the intended complete rule, and its assigned
Cauchy error E was already an upper bound for the full rule, hence
contained the exact angular nodal value f/2. Each radial product then
contained one quarter of the intended finite-prefix interpolant.
Likewise the old radial interpolation error allowance already bounded
the full integrand's interpolation error, so multiplying the whole
interval by four is conservative, not an unaccounted shrinkage.
The corrected guarded primary runs evaluate each full angular nodal
moment directly and need not take this extra factor in the error.

For the ordered cross block min(r,s) in [2,4] and max(r,s) in [4,8],
both labels, angular degree 14, the resulting fully certified net is
[0.0001463333266443603,0.0001539378834939272].
Large physical u: [5.85355827207128e−5,6.49810445147575e−5].
Large physical v: [8.77977439236474e−5,8.89568389791698e−5].
The independently bounded angular omissions are below
3.089085925251e−6 and 4.209629083705e−7 respectively.
The two physical labelings are evaluated independently. This block is disjoint from the two same-side squares and
from earlier compact certificates, but is part of the whole square
and must not be added again if the square is enclosed below.

Corrected cross replay:
ht-contact-entry10-compact-square-Chebyshev-Volterra-blocks-2026-12-21.py
`14 18 u 16 cross` and `14 18 v 16 cross`.
Angular checker:
ht-contact-entry10-compact-square-Chebyshev-Volterra-block-angular-tail-2026-12-21.py
`14 cross u/v`.
Exact triangle orientation and moments through bidegree 7 were
independently replayed by
ht-contact-entry10-compact-square-Chebyshev-Volterra-unit-2026-12-21.py
arguments `0 9 u 0`; its 64 exact rational identities do not use
any numerical sampled angular values.

### Completed outer same-side block [4,8]^2

All three same-panel triangles and three inter-panel rectangles per
physical labeling were enclosed. At angular cut L=12 the conservatively
rescaled complete-weight prefixes are
[2.02293673489455e−5,2.11956802806517e−5] for large u and
[2.40008864438044e−5,2.51403501669117e−5] for large v.
Add separately the true angular remainders <=4.044339686281e−5 and
<=7.419104271633e−6. Thus combined signed block interval is
[−0.0000036322473416930,0.0000941985315820064].
It is not individually signed at the chosen angular cutoff; its
negative budget is small relative to the independently positive cross
block. These are the other disjoint charts of the whole square,
not additions to any future whole-square enclosure.
Replays `12 18 u/v 16 far` in the corrected block prefix checker and
`12 far u/v` in the block angular checker.

### Tightened guarded near-square error

The near same-side square has both radii between 2 and 4. Use
normalized angular quadrature weights multiplied by two, angular mode
cut 24, radial interpolation G24, and angular Gauss H20. On each
angular delta panel of halfwidth h_delta=1/8 use Cauchy radius
4 h_delta instead of 2 h_delta; at all t<=1/2 the two complex
denominator lower bounds remain positive, explicitly enforced.
Thus the remainder ratio improves from 1/2 to 1/4 without adding
angular Gauss nodes.

For the radial interpolation complex discs, delta is real and
in [-1,1]. Factoring
X+1=(1−delta)[1+t(1+delta)/2] and
X−1=−(1+delta)[1−t(1−delta)/2] shows
|X−1|+|X+1| <= 2+(Im t)^2/(4(1−t_max)).
The real linear contributions cancel in this bound. With t on the
disc of radius 3h around the real radial centre, this is at most
rho+rho^(−1) for rho=1+3h; the checker tests
4(1−t_max)>=1+3h. Therefore Bernstein–Walsh for the Legendre
derivative polynomial uses its real supremum at one times
rho^(l−m), instead of a much larger absolute monomial sum.
The first corrected near diagonal panel passed with large-v
interval [3.81345362268933e−6,3.94464296739898e−6] and radial
interpolation error 6.56e−8. This is a normalization/stability check,
not yet the aggregate near prefix or a separate additional term.

Primary tight-angular block replay
ht-contact-entry10-compact-square-Chebyshev-Volterra-blocks-tight-angular-2026-12-21.py
`24 24 u/v 20 near`. Additional vectorized implementations are
algorithmic accelerators only; they preserve the same guarded proof.

**Completed corrected cross reruns** (no fallback scaling needed):
large-u prefix [6.17248551637224e−5,6.17917719674374e−5];
large-v prefix [8.83375829062805e−5,8.84169999051559e−5].
With their earlier separate angular tail bounds the sharpened cross-block
net is **[0.0001465523892363813,0.0001537188207062150]**.
This subsumes the slightly broader preceding cross interval.

A reusable exact-nodal alternative to the angular Gauss arrays is available
for the future partially masked radial charts. For rational reciprocal
node t, let b0=1+t delta and P=b0+1+t. Set
I_k(B,Pexp)=integral delta^k b0^B P^Pexp d(delta) on the retained focal
interval. Compute all base I_0 by partial fractions with poles b0=0 and
b0=−(1+t), and then use the exact recurrence
I_{k+1}(B,Pexp)=[I_k(B+1,Pexp)−I_k(B,Pexp)]/t.
Each moment is rational plus two logs of rational endpoint ratios.
At any fixed t this table is shared by the entire angular separated
matrix. Evaluate these log-linear moments at sufficiently high guarded
precision: recurrence cancellation can be severe at small t and high k,
so using only floating recursion without a computed enclosure is
not justified. The final angular Gauss proof above does not depend on
this possible acceleration.

### Completed partial near square and memory-safe final rows

Both direct corrected tight near processes completed all same-side and
cross-panel entries through reciprocal radius 2/5 before reaching memory
pressure. These entries form precisely the entire ordinary radial square
[5/2,4]^2. Signed finite prefix:
large u [3.03553170759049e−5,3.20099879947588e−5],
large v [3.37533892113957e−5,3.55346719455298e−5].
Charging the entire [2,4]^2 angular tail to this smaller square is
conservative; it yields positive net
[0.0000543789041080075,0.0000772744621195817].
This partial near square must not be added again after a whole-near
enclosure. The corrected tight checker (L24,G24,H20) prints the two
prefix values immediately after the reciprocal outer panel [1/3,2/5].

The remaining near rows are outer reciprocal [2/5,9/20] and [9/20,1/2],
including all their off-diagonal and same-panel triangle contributions.
Memory-safe replay explicitly accepts start row index 3:
ht-contact-entry10-compact-square-Chebyshev-Volterra-blocks-memorysafe-2026-12-21.py
`24 24 u 20 near 3` then `24 24 v 20 near 3`.
It preserves scalar past-panel moments and error vectors while clearing
quadrature geometry, avoiding accumulation of dense outward arrays.
Started sequentially after earlier exit-137 memory pressure. Sum only
these later rows with the previously guarded first three rows to get a
whole-near prefix. If combining all near rows, add the angular omission
only once, not per row or on top of the above partial net interval.

For audit of the real Legendre-derivative norm used in these guards:
P_l^(m) is a positive constant times Gegenbauer
C_(l−m)^(m+1/2). The normalized latter is the zonal reproducing kernel
for spherical harmonics on the sphere in ambient dimension 2m+3.
Cauchy–Schwarz bounds its absolute value by its coincident value, so
sup_{x in [-1,1]} |P_l^(m)(x)| = (l+m)!/[2^m m!(l−m)!].
For the complex radial disc, Bernstein–Walsh follows directly by
applying the exterior maximum principle to
w^−(l−m) P_l^(m)((w+w^−1)/2); it gives the factor rho^(l−m)
with no approximation on the sphere itself.

## Completed near side and whole compact square (00:41 UTC)

The restart correctly enclosed both remaining reciprocal ordered rows
[2/5,9/20] and [9/20,1/2], including the triangular diagonals. Physical
large-u prefix on just these two rows was
[5.05119827774665e−5,5.06092998126833e−5];
large-v [5.84712598147456e−5,5.85686527183913e−5].
Earlier first-three-row signed values given above are disjoint from
this restart. Summing, the corrected full near angular prefixes are
large-u [0.0000808672998533714,0.0000826192878074422],
large-v [0.0000922246490261413,0.0000941033246639211].
The memory-safe v restart also agreed with the entirely independent
single-run recovery over all five ordered rows. No old normalization
fallback is used for near.

Charge the independently bounded near angular omissions once:
7.904440479601e−6 for large-u, 1.825361699692e−6 for large-v.
This yields complete near [2,4]^2
[0.0001633621467002195,0.0001864524146506564].
Combining this with the corrected cross block and the conservative
far block gives the entire square [2,8]^2 signed contribution

  **[0.0003062822885948,0.0004343697669390]**.

This is strictly positive. No angular collision tube has been
subtracted or counted separately. There is no overlap with earlier
signed radius bands, with macro-(b), or with earlier focal strips
except null radial cut seams. Do not add any earlier provisional
partial square subtotal to this whole-square interval.

Complete verified covered subtotal through this square and marker C:
[0.00063946081,0.00146736200]. Exactly the remaining compact A region
with smaller ordinary radius <2 (minus the explicitly covered radial
bands in the compact atlas) is still unverified. The full entry has not
been signed.

Cold replay dependency table (all steps English-only and staged):
- Cross: compact-square-Chebyshev-Volterra-blocks-2026-12-21.py
  `14 18 u/v 16 cross`, and the block angular tail checker
  `14 cross u/v`.
- Far: same prefix checker, `12 18 u/v 16 far`, and block-angular checker
  `12 far u/v`. The reported far interval allows the more conservative
  full-weight-error scaling fallback.
- Near first three radial rows: blocks-tight-angular checker
  `24 24 u/v 20 near`, outputs through reciprocal upper endpoint 2/5.
  For a lower-memory full direct replay, use instead memorysafe script
  `24 24 u/v 20 near 0`.
- Near last two rows: blocks-memorysafe checker `24 24 u/v 20 near 3`,
  add to first three rows ONLY if using this restart.
- Near angular checker `24 near u/v` using block angular code.
- Exact orientation unit test is noted above.

Later independent replay checks: the exact outward ledger
ht-contact-entry10-compact-square-exact-outward-ledger-2026-12-21.py
recomputes the cold signed sum without float interval accumulation or a
collision-tube entry. A staggered corrected far-u numerical replay at
L12, G19, H17 with a different set of reciprocal radial cuts produced
prefix [2.07100341160205e−5,2.07150133895728e−5], inside the original
far-u enclosure. Script
ht-contact-entry10-compact-square-independent-staggered-far-u-2026-12-21.py
arguments `12 19 u 17 far 0`. This confirms the sign/order and angular
weight convention on an independently partitioned representative
large-angle block. It is not an additional contribution.