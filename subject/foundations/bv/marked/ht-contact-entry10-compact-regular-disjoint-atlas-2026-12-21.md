# Entry 10: entire remaining regular compact atlas

Let r=|u|, b=|u-p|, s=|v|, d=|v-p| with |p|=1, and h=1/8.
The region discussed here has max(r,s)<8. Every boundary below may
be assigned to one adjacent patch; it is null in the absolutely
integrable original expression. The available overall verified subtotal
is [0.00033376292,0.00102793634], excluding exactly the atlas below.
Use actual physical labels u,v within a patch; sorting radii does not
assert symmetry of the original source.

## A. Neither vertex lies in a focal ball

Require r,s>=h; at each ordinary radius r the focal variable b ranges
over [B(r),1+r], where B(r)=max(|1−r|,h). Similarly d ranges over
[B(s),1+s]. All relative azimuth is retained. Sort small and large
ordinary radii (r_min,R) and keep the two chronological labelings as
separate integrals. Subdivide by the disjoint common refinement with
ordinary radius cuts 1/8,1/4,1/2,3/4,7/8,1,9/8,5/4,3/2,2,5/2,3,4,6,8;
on coincident chart indices use the triangle r_min<=R, otherwise the
ordinary rectangle. Remove these already signed radial rectangles in
both orders:
* R in [2,3], r_min in [1/2,3/4];
* R in [3,8], r_min in [1/4,3/4];
* R in [2,3], r_min in [3/2,2].

All three removals have full physical angular spheres, so require no
additional overlap correction at a focal cap. The spherical angular
contraction is valid on the two product polar masks. In comparable
away-focal charts the high Legendre cutoff tail can be bounded as in
earlier core rectangles without using lambda<1 as a strict bound:
ellipse analyticity on one vertex gives exponential angular accuracy
even at ordinary radial equality. In the marker band around radius
one the polar masks are sharp and the same analytic extension does
not apply; use controlled angular fallback or a diagonal tube with
a separately certified bound.

## B. Exactly one vertex is inside the zero-focus ball

Choose whether physical u or physical v is active (two disjoint cases).
Let q denote its ordinary distance to zero and a the other ordinary
distance. The no-overlap remainder is exactly

  h <= a < 1,  a/8 < q < h,
  focal distance of active vertex in [1−q,1+q],
  focal distance of inactive vertex in [B(a),1+a].

The threshold follows from complementing the certified separated strip
q<=min(h,a/8), and the inactive vertex is outside both radius-h balls.
This whole sector has max ordinary radius <1 and cannot intersect the
previously signed three ordinary rectangles. Angular contraction can
use the active small vertex as analytic side: on Bernstein ellipse rho=4
its displaced squared distance has real part >=31/64. This controls
the Coulomb tail even when the active/inactive ordinary radii approach
each other. After a finite angular truncation one may Taylor-expand
only the active coordinate q in the affine focal coordinate b_active =
1+q*delta, integrating high shape polynomials in delta and q exactly.
The endpoint difference q=a/8 to 1/8 is a rational power of a, or log(a)
for exponent −1. Rescale any apparent singular t-power before bounding
a Taylor omission.

## C. Exactly one vertex is inside the displaced-focus ball

Again choose active label. Translate coordinates to p and take -p
as the new fixed unit vector. Let q denote the active marker distance
and a the inactive marker distance. With ordinary distances now being
the opposite focal coordinates, the chart is exactly isomorphic to B:

  h <= a < 1,  a/8 < q < h,
  opposite-focus distance of active vertex in [1−q,1+q],
  opposite-focus distance of inactive vertex in [B(a),1+a].

The inactive original ordinary radius is <2, and active original
ordinary radius <=9/8, so none of the previous ordinary radial
rectangles intersects this sector. The original numerator is not
symmetric under the translation. For translated u'=u-p, p'=-p,
use original projections u·p=1−u'·p' and v·p=1−v'·p',
original dot u·v=u'·v'−u'·p'−v'·p'+1, and swap each pair of
focal-distance variables. The Coulomb kernel is unchanged. This is
an exact degree-five-or-less angular transformation and provides the
same analytic active-coordinate treatment as in B.

No fourth chart is hidden: both-vertex focal cases were the four
certified joint focal blocks; when exactly one lies in a ball the
certified portion is precisely its separated strip. Those blocks and
strips are not to be included again. A, B, C are pairwise disjoint
and exhaust every remaining compact signed contribution.

## Compact comparable triangle: exact finite angular prefix reduction

For a fixed sorted radial chart with floor h, retain angular modes through
L with the proved addition-theorem finite separation. Each single-vertex
angular moment integrates in its focal distance over B(r) to 1+r. After
expanding the finite derivative polynomial, every integrand is a rational
combination of r,b,1+r+b with integer powers; b partial fractions have
only poles 0 and −(1+r). At each radial panel split B(r) is affine or
constant. The two endpoints therefore yield rational functions of r plus
single logs of affine functions. The remaining two radial integrations
on a same-cut-index triangle can be kept as a Volterra pairing
integral dR g_l(R) integral_{a_cut}^R dr f_l(r), with exact distinct
physical labelings and integer r^l/R^(l+1) weights. The inner primitive
contains rational functions, log products and real dilogs, so it is
one-dimensional final cubature per pairing, not four-dimensional
diagonal integration. All real branch poles are separated after the
focal distance cut; coincident elementary factors must be combined
before evaluation. This claim concerns the finite prefix, not the
remaining angular tail or the exact full period.

Both radial vertices can have nontrivial focal caps only in the single
square [7/8,9/8]^2. Outside it one vertex is full-angle and may be used as
analytic side of a spherical tail; even in that square the exact Volterra
prefix reduction holds. A rigorous tail there can start with the masked
Gram subtraction in earlier notes and the exact inequality
integral_{r<=R} (r/R)^(L+1) dr <= R/(L+2), rather than replacing lambda
by one on the entire comparable triangle.

## Atlas ledger update, 00:14 UTC

Remove complete B, covered by the independent signed residual-focal checker.
Remove from A the additional disjoint interval R in [4,8], r_min in
[1/8,1/4], both orders, with positive net [2.88984326269700e−6,
3.11743915727966e−6]. The sides of this new band are already among
the fixed radial atlas cuts. Current covered subtotal with these
additions [0.00033666762,0.00103173128]. C remains pending and the
rest of A is not signed. The true collision subdomain in A can be
bounded by the separate full-tube checker; it is not removed in the
ledger until a complementary integration explicitly excludes it.

### Important failed bound and coherent-tail next step

A tested deterministic macro A sector with both radii at least 5/4,
all remaining same/near-radius pieces and the pre-signed [3/2,2] x
[2,3] band excluded, gives only conservative angular tails of about
0.18077 (large u) and 0.10113 (large v) at L=40 if one takes termwise
absolute values of the Haar-contracted monomials. These are far too
large and must not be used as evidence for the sign. The associated
angular primitive remains sound; the pertinent failure is the
absolute separated angular majorant near the smallest full spheres.

A better bound should take the angular tail **before** expanding Haar
averaging. At fixed orientation, the exact source is a sum of four
separable products because its cross-vertex polynomial is
z_u(z_u+z_v)(t_u−t_v). For example the factors paired with U,V are
(z_u² t_u,1), (−z_u²,t_v), (z_u t_u,z_v), (−z_u,z_v t_v).
Combine local Laurent terms with the same b,P powers, use an exact
single-vertex Gram norm for each coherent local polynomial (including
its cross terms), and apply the angular tail or Chebyshev smoother
there. Haar expectation is last and can itself use Cauchy–Schwarz.
This approach avoids the artificial 3^q monomial blowup from expanding
the azimuthal invariant u·v. Exact coherent norms, not the individual
expanded term suprema, are the intended next quantitative step.

### Quantitative angular tail on the full previously untouched A square [2,8]^2

When both ordinary radii are at least 2 (and below 8), all angular spheres
are full and no earlier non-null compact certificate intersects this
square. Exact rational cellwise ellipse optimization, using a clipped
radial Coulomb moment that handles same-panel triangles, gives at L=24
angular tail <=7.9044457270231e−6 for large physical u and
<=1.8253621991555e−6 for large physical v, total <=9.7298079261786e−6.
Use ht-contact-entry10-compact-A-both-radii-ge2-angular-tail-2026-12-21.py
with `24 0 u/v`. The radial moment in each sorted panel is bounded
by the minimum of the rectangle area times lambda_max^(L+1) and the
exact Volterra integral upper bound using lambda_max^(L+2)/(L+2).
This is an error bound for the entire square without subdividing into
new integrated tiles. Its finite signed radial prefix is still uncomputed.

To implement that finite prefix efficiently, after angular separation
write t=1/r, delta=b−r at both vertices. Normalized height and transverse
radius use the same polynomial expressions as macro-(b); only the two
positive rational denominator factors carry Taylor error. Center their
radial Taylor series within each chart t in [1/8,1/2] rather than at zero
if needed. Both local delta moments are then integrated exactly and the
sorted radial integrals t<=s are double powers or powers times logs,
handled by elementary Volterra primitives on each fixed radial panel.
The direction of the triangle reverses under t=1/r. This is a roadmap
toward the finite prefix, not a numerical enclosure or sign claim.

## After eventual completion of the [2,8]^2 square

The remaining domain will be only A with min(r,s)<2 and max(r,s)<8,
minus all already signed radial tiles, since B and C now have complete
outward signed bounds. The collision tube is still a separate safe
absolute bound, not a signed addition. An exploratory direct elliptic
QMC check on that future residual gives net near +0.00174 and negative
occupation about 0.00025; neither number is a rigorous error/lower
bound. Among the repeatedly largest negative-occupation bins are
min [1/4,1/2], max [3/2,2], [2,5/2], [5/2,3], and min [3/4,1],
max [4,6]. The one-sided total target is to bound this remaining
negative contribution by less than the covered positive subtotal;
there is no requirement to certify each small tile's positive net.
A useful disjoint refinement is by radius-1/2 focal neighborhoods:
ordinary and marker balls of radius 1/2 are disjoint up to their
tangent point. The near-active spherical smoothing works around
either center by the exact source translation. Outside both balls
all focal denominators are at least 1/2 and the symmetrized collision
factor can be used to obtain a global coarse negative budget.
Hard mixed vertex placements near the tangent point still require an
explicit residual bound rather than assuming a smooth full sphere.

## Verified ledger update, 00:41 UTC

Both remaining focal regions B and C are now covered. The entire compact
A square with both ordinary radii at least 2 and below 8 is also covered,
with signed positive interval [0.0003062822885948,0.0004343697669390].
Replace any previous provisional cross or near subset of this square,
do not sum those subsets again. The full covered subtotal is now
[0.00063946081,0.00146736200]. The only remaining contribution is A
with min(r,s)<2, R<8, neither vertex in a radius-1/8 focal ball, and
excluding the previously certified ordinary radial bands. The positive
lower bound for the whole entry requires a valid lower estimate of that
remaining region; the approximately 0.00025 exploratory negative mass
there is not a certificate. If a subsequent algorithm excludes the
true collision tube, use the separately proved symmetric absolute
error and do not apply that tube bound to portions already integrated.

### Post-square residual across radius 2: angular tail only

For entire residual A with min ordinary radius <2 and max in [2,8],
exclude the old signed radial sub-bands exactly on the displayed cuts
in the checker. The large sphere is unmasked; the smaller sphere
retains its true polar cap B(a)=max(1/8,|1−a|). Exact rational
ellipse and radial panels give complete angular L24 absolute tail
<=5.069460712275e−8 (large physical u) and <=3.834904000704e−8
(large physical v), total <=8.904364712979e−8. This does not yet enclose
the sign of this large residual rectangle union. Replay
ht-contact-entry10-compact-residual-across2-angular-tail-2026-12-21.py
with `24 0 u/v`. Use the new whole-square signed enclosure only on
r,s both at least 2; this across-2 tail is an error budget for a
different residual union and not an independently integrated term.

For its finite prefix, both physical radial orders are conventionally
split into nonoverlapping rectangle panels (no same-radius triangle).
The high angular whole sphere can reuse the existing reciprocal radial
Chebyshev machinery. On the smaller vertex use ordinary radius a and
the focal chart [B(a),1+a] split at 7/8 and 9/8, with angular exact
rational-plus-log node moments or outward Gauss. This is the tractable
next whole residual block, in contrast to the both-radii<2 macroregion
where the angular cutoff near the two masked marker patches still
needs a sharper coherent Gram bound.

### Possible one-sided strategy for the future both-radii<2 remainder

Once the across-2 rectangle union is enclosed, only a,s<2 remains.
A useful non-overlapping split classifies each vertex relative to the two
radius-1/2 focal balls. Those balls do not overlap except at a null tangent
point. If one vertex is chosen within either ball, use that focus as angular
origin and keep its complete sphere; the other focal distance is then
automatically at least 1/2. The second vertex has at worst a product polar
mask, including the upper opposite-focus distance 2 in the translated
coordinates. Give physical u any priority when both vertices qualify so
no geometry is counted twice. If neither vertex lies in one of the two
radius-1/2 balls, all four local focal denominators are at least 1/2 and
the true collision ideal gives a stable algebraic bound near the common
diagonal.

For a coarse one-sided sign budget in this unfocused region, work with the
symmetrized polynomial numerator and its relative-azimuth Bernstein
coefficients. The Coulomb angular moments against each Bernstein basis
function are positive. Bounding signed coefficients times their
individual positive moments gives a legitimate conditional lower
enclosure without taking the absolute value of the whole polynomial before
pairings. Near singular angular parameter, use the exact collision ideal:
D*F+alpha² G+alpha beta H+beta² K and |alpha|,|beta| <= sqrt(D)/2.
This prevents the unphysical divergence of any interval box which
contains the actual coincidence point. If using the separately certified
physical collision tube instead, subtract its domain explicitly from
cubature or include its interval only as a conservative error; never add
it as another covered piece. These are candidate numerical methods, not
new verified signed bounds.

### Exploratory half-focus class prioritization and initial rigorous tails

On the prospective final residual with both ordinary radii <2, the
nine half-focus classifications (vertex type 0, p, or neither) are
pairwise disjoint. Two independent exploratory direct elliptic QMC
runs estimate net about +0.001047 and projected negative occupation
about 0.000144. Among those shape bins, both near marker has net
around −1.24e−5, while neither-focused vertices dominate net around
+6.77e−4. These are priorities only, not numerical certificates.

The exact translated source permits an initial independent angular
tail for both vertices near the same focus, respective focus distances
in [1/8,1/2]. These two same-focus squares are full angular about their
chosen focus and entirely contained in the final residual: opposing
focal distance is at least 1/2 and original radius <2 automatically.
Use ht-contact-entry10-compact-below2-same-focus-angular-tail-2026-12-21.py
with `26 0 u/v` or `26 p u/v`. Here the mode label means the
**smaller** radial vertex and chooses the analytic side, not the
larger physical label convention of the earlier across-2 checker.
For the same-origin sphere L26 omitted angular mass totals
<=3.5097759452e−7; for the same-marker sphere L26
<=1.9360109770e−5, so a higher cutoff is useful there.
These are absolute tails, not finite-prefix values or signed contributions.
The finite angular prefix can reuse the exact ordered Volterra triangle
calculator, but with ordinary radial variable q (both q<=1/2)
rather than reciprocal variable, so the larger physical radius is the
outer triangle coordinate. Existing translated source checkers fix the
physical orientation before any such ordering.

## Verified ledger update, 01:04 UTC

The entire across-2 residual is certified strictly positive
[0.0006493675715996572,0.0007261947095345736].
See ht-contact-entry10-compact-residual-across2-signed-rectangles-2026-12-21.md
for exact verified finite prefix, angular tail replays and mask exclusions.
The current covered subtotal is [0.00128882838,0.00219355671].
The only still unaccounted region is now compact A with both original
ordinary radii <2 and all four focal distances >=1/8. No residual ordinary
radial credits overlap it. The nine half-focus classes are a disjoint
refinement of this entire final gap. A rigorous lower bound on their
sum greater than −0.00128882838 suffices for the whole-entry sign;
exploratory negative mass is not an acceptable substitute.
At L30 the independently checked same-marker two-orientation angular
tail is <=1.55520029453e−6 (checker `30 p u/v` with the label denoting
the smaller focus radius), so finite same-marker signed prefix is
an attractive small representative of the possible negative sector.