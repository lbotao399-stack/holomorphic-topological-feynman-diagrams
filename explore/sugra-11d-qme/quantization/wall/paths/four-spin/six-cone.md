# A comparison for six spinors of the ninth insertion

Take six ordered Dirac factors, $h$ positive vectors and spatial
degree $45+h$. Use the [projective model](six-projective.md)
with differential $\mathbb D$ and evaluation to the actual
abelian-spinor complex with differential $d_S$. Both differentials
include vector transport. Degrees here count skew and vector
arguments and include the indicated homological shifts.

Suppose an actual coefficient $Y$ of degree sixteen and a
projective source $\mathcal A$ of degree seventeen satisfy
$$
              d_S Y+\operatorname{ev}\mathcal A=0,\qquad
              \mathbb D\mathcal A=0
$$
through eight vectors. There exist $V,\mathcal U$ through seven
vectors with
$$
       Y=d_S V+\operatorname{ev}\mathcal U,\qquad
       \mathbb D\mathcal U=-\mathcal A .                         \tag{1}
$$
This applies in particular to a closed actual input, with
$\mathcal A=0$. The physical signed projection is allowed.
The comparison concerns global sections in the derived sense.
Residues on a prescribed chart and their contacts require
additional tests.

## Generator filtration

Resolve the actual coefficient over the Gram ring and cancel
the constant pairs on the projective side, as in the
[four-row calculation](six-projective.md#the-actual-maps-on-generators).
Use the [lift of the Taylor actions](../spin-ten/comparison.md#a-lift-on-all-gauge-orders)
with six copies and relative momenta in their five-dimensional
difference space. Lift the comparison on alternating fresh
inputs by the same projective induction. The frame calculation
can use total momentum elimination on any one spinor. Equivalently
take the centered momenta. Changes between these conventions
are triangular in relative order. In a frame-cochain model the
evaluation is zero outside the top section degree, so any
homotopy lowering the section degree in the cancellation again
gives zero on evaluation. The comparison lifts therefore have
the same fresh-input order bound as the actions themselves.

For transposed shape $\lambda$ put $p=|\lambda|/2$,
$t=\max(0,\lambda_1-19)$ and let $l$ be the relative
spinor momentum degree. Use the filtration by
$$
                            l+p-t .
$$
A map with $s$ fresh letters, $d$ momentum derivatives and
$g$ Gram entries has $d\ge s$, and changes $p$ by $s-g$.
After transposition every Gram pair removes at most one
box of the first row. Thus $t-t'\le g$, writing $t'$ for
the target. The filtration is preserved and equality requires
$d=s$, $g=t-t'$. This works on both complexes and on the
comparison. Vector transport does not increase $l$.

Next filter by $l+i$, adding one on the shifted projective
side. Gauge splitting comes first. On a preserving action
$i$ changes by $s-1$, and on a comparison it changes by $s$,
so every other gauge arrow lowers this second filtration
by one. On the splitting page the
[path calculation](../README.md#the-open-paths) leaves exterior
first-jet words of lengths one to five and the jets of the
closed two- and four-forms. Use cycle count as in the
[determinant-ten comparison](ten-cone.md#lifting-the-comparison)
so a cap closing a path drops out.

## The actual shapes

The shifted transposed sequence for a traceless type with
columns $u,v,w$ starts at
$$
                    (u-8,v-9,w-10,-11,-12,\ldots).
$$
Count changed positions at least four separately from
positions two and three. With none, the ordinary resolution
has the four rows of the projective comparison. With one,
at position $4+t$, write $a=(a_1,a_2,a_3)$ for one of
the four rows for the reflected type $(16-u,v,w)$ and
$i'$ for its row index there. Then
$$
       \lambda=(19+t,1+a_1,1+a_2,1+a_3,1^t),\qquad
       i=3+t+i',\qquad p-i=8+|a|/2-i' .
$$
With two changed positions write them as $5+x,4+y$ with
$x\ge y$. The corresponding diagram and degree are
$$
  (20+x,20+y,2+a_1,2+a_2,2+a_3,2^y,1^{x-y}),\qquad
           i=7+x+y+i',\qquad p-i=16+|a|/2-i',
$$
now using the unreflected type. In general each such later
change adds eight to the offset and toggles the reflection,
by sign change in the displayed sequence. The remaining offset
$|a|/2-i'$ is nonnegative, with equality only at $i'=0$,
$a=0$. An effective degree $q=16-h$ requires
$p-i+e+q_c=q$, where $e$ is excess open length
and $q_c$ is the current degree. For two later changes one
would thus have $h=e=q_c=0$ with $23+x+y$ singletons.
The first two counts would sum to $40+x+y$ but are at
most $15+23+x+y$, by the fifteen singleton slots with both
ends among two labels. Higher counts are absent as well.
There is no such term in either the tested or preceding
degree.

The actual single-tail part cannot map to any of the original
four rows in the associated complex. The first row would drop
by at least $t+1$ with at most $t$ Gram pairs. We verify
below that the projected single-tail differential gives the
stated complex. Its vanishing in the tested degree suffices:
a projected primitive for a closed single-tail remainder
cannot introduce any term with two later changes, as these
are absent in the tested degree.

After projecting away the later changes, the actual
four-row terms compare by isomorphisms on generators with
the projective terms of first row at most eighteen. A
preserving map from the excessive projective terms cannot
reach them by the same first-row bound. Quotienting by the
excessive projective subcomplex here gives an acyclic
comparison: filter by fresh-input count to use the constant
isomorphisms. The remaining first rows $19+t$ on the
projective side are nonincreasing. At fixed row there is
no Gram entry, so their complex is computed by projected
singleton multiplication on the three-space, before right
cochain cancellation. Indeed a succession of multiplications
with unchanged total first row must preserve it at each
step. This is the first term of the
[flag calculation](six-flags.md). It has zero contribution,
including the current tests there.

## The maps on one tail

At fixed $t$ the associated actions have no Gram entries.
A preserving arrow between single tails with $g>0$ must
decrease $t$ by $g$. In any intermediate shape obtained
by adjoining all fresh pairs first, the difference from
the target then includes $g$ boxes in the first row and
$g$ rows beyond its last one. This exhausts the $2g$
positions for Gram entries. The fresh positions were
therefore all in the middle rows. The deleted skew
diagram consists of a horizontal $g$-strip and a disjoint
vertical $g$-strip. For $g\ge2$ its product has shapes
$(g+1,1^{g-1})$ and $(g,1^g)$, neither with all columns
even as required by the $g$th symmetric power of the
alternating pair. Thus there is at most one Gram entry,
and it takes the old head and the old tail. For $g=1$
this is precisely the mixed cap on those positions.

The compositions determining these arrows can be tested
on single tails alone. At zero Gram count an intermediate
diagram cannot have a first row shorter than the source
or second row longer than the target. With one Gram pair,
one first and one last box must be deleted even in the
composite. In particular a diagram with two later changes,
whose second row would be at least twenty, cannot intervene.
The first four rows have first row too short. A bracket of
fresh letters uses a Gram entry on those fresh letters,
excluded from these comparisons.

To identify the middle maps, specialize the natural functors
to one odd head label, three odd labels $R$ and one even
label $\tau$, before transposition. After transposition these
are the four even labels and the odd tail of
[the simultaneous cochains](six-tail.md#the-simultaneous-calculation).
Set every Gram entry to zero except those of $R$ by a derived
quotient. Take head degree $19+t$ and tail degree $t$.

* In the minimal resolution, the largest changed position
  $b$ gives first row $15+b$. The $b$th row has at least
  one box, since all of the first $b$ shifted entries after
  sign changes are at least $-(b+6)$. Hence $b\ge4+t$
  by the head degree and $b\le4+t$ by the tail degree.
  Every row beyond the fourth must have length one. Two
  later changes would give length at least two in the
  fifth row. This selects exactly the single-tail terms.
  The head and the tail are saturated, leaving
  $\det R\otimes S_a R$ in the middle.
* In the Koszul calculation on the actual coefficient the
  first label has at most sixteen occurrences in the actual
  polynomial tensor. The three head–middle Gram variables
  supply at most three more from their exterior Koszul
  variables. The head–tail entry has a commuting Koszul
  variable and can supply at most $t$. Every bound is an
  equality. The result has homological shift $3+t$,
  factors $\det V$ and $\det R$, and otherwise the actual
  three-label coefficient on the remaining Gram ring.

These two calculations agree by the tensor of the two
resolutions. In particular the restricted free complex is
the minimal resolution of the reflected middle coefficient
after removing the common factors. Chirality on one Clifford
factor implements $\det V$, interchanging the components
of the isotropic Grassmannian and commuting with the skew
actions. By the [derived restriction argument](ten-cross.md#identifying-the-two-letter-map)
the identification respects the lifted actions up to
comparison homotopies on fresh $R$ inputs. Explicitly the
two augmentations from the tensor complex are surjective
quasi-isomorphisms. Lift the middle comparison across them
on the free generators and then on alternating lists of
fresh inputs, filling each intertwining error in the
acyclic kernel. On the actual Koszul term the action on
fresh $R$ inputs is just the ordinary one on the reflected
coefficient. No old-variable derivative acts on the Koszul
variables.

Set the remaining Gram entries to zero. The comparison
from the reflected projective complex identifies all four
middle rows on generators. Excessive middle rows cannot map
to a genuine one at zero Gram count. The positive-input
homotopies in the comparison are allowed: together with
the zero-input isomorphism they give a triangular
isomorphism on the genuine quotient by nilpotence in the
relative momentum degree. Thus at fixed $t$ the actions
are identified with the transferred projective singleton
actions, with first middle row at most eighteen.

These restrictions detect the full operations. For one
ordered fresh pair use the maximal head and minimal tail
counts in the corresponding Pieri map. With unchanged
first row and tail all fresh positions belong to the
three middle rows. The projection to those counts is the
ordinary three-row Pieri map, nonzero by taking the
extremal row filling in the source and projecting the
added positions on the target. For several pairs every
intermediate diagram must keep those outer counts.
The successive Pieri projections restrict to the distinct
corresponding middle projections. They are independent
before imposing alternating fresh-input symmetry, hence
also detect the alternating maps. With a single old Gram
entry the same test extracts the unique additional
head–tail factor, using the alternating projection on the
two removed positions. In particular one may recover the
maps using only the middle labels and the ordinary mixed
cap on the full open-path tensor.

## Compatibility between consecutive tails

At positive $t$ the linear cap on each generator is
nonzero. At $i'=0$ this is forced by minimality and
exactness. To check the possible targets at homological
degree one less, a decrease of $t$ by more than one
would increase the middle row index and require a larger
middle diagram. Keeping $t$ requires the preceding
middle row. The only possible target among the original
four rows at $t=1,i'=0$ has second row $18-v$, larger
than $17-u$. Thus the only arrow at $i'=0$ is the
cap to $t-1$. At $i'>0$ the same-tail arrow to the
preceding middle row is nonzero by the derived restriction.
Use the square to the preceding middle row at $t-1$.
The composition going first to the preceding row is
nonzero by induction: on the saturated head and tail
coefficient it multiplies the nonzero middle arrow by
the single head–tail Gram entry. The middle arrow here
uses only middle Gram entries, since removing a tail
would already violate the minimum tail count. The two
types of entries are independent. The other composition
in the square must therefore be nonzero too. This proves
the claim, including the adjacent rows with nonlinear
middle arrows.

There may be higher terms with this one old Gram entry.
Use the differential identity at the coefficient of
the old cap. After removing that cap it is precisely
the comparison identity between the two consecutive
fixed-$t$ actions. The two terms are the two orders of
one cap operation, including all its fresh inputs, and
one zero-Gram operation. The ordinary cap is odd and
commutes with multiplication on the middle positions
with the total signs. Removing its common sign gives a
degree-zero comparison. The test on the old pair is
faithful by the preceding restriction, also on every
choice of the fresh positions. Its zero-input operator
is invertible on every middle representation by the
cap calculation just proved. Its remaining terms decrease
momentum degree. Recursively identify level $t$ with
level $t-1$ using this invertible comparison. This
makes the inter-level operation the bare cap and the
fixed-level actions the same at every $t$. In particular
no vanishing assumption on positive-input comparison
homotopies is needed.

Before transferring through the frame cochains, the
middle multiplication and the bare cap commute with
one another and the cap does not act on the frame.
Thus the resulting complex is the projective calculation
of [three middle labels](six-tail.md), with the head and
tail cap. The upper and lower endpoint comparisons there
give its vanishing in the required spatial types.

## Transport and lifting

Use the [relative quotient through excess four](ten-cone.md#lifting-the-comparison)
for strict vectors. At fixed generator filtration take
the cycle filtration before gauge and vector cohomology.
Every preserving fresh operation on an old cap adds the
fresh labels in the middle, so the cap never consumes
a fresh singleton or a closed trace. The resulting open
gauge calculation tensors with the closed two-form and
four-form currents with their full transport. The above
comparisons bound the open linear types and are valid
with those currents as spectators. Filter by derivative
degree off the currents so only linear action remains
on the open types. The only surviving passive positions
are the [one-current tests](six-flags.md#spatial-bounds-and-the-currents)
through three vectors. Their outgoing quadratic actions
are retained. Undo polarization by averaging.

Lift the primitive equivariantly and extend by zero on
linear vector arguments. Above this strict excess and
on the invariant complement with at least one linear
argument the passive tests alone exclude all terms
through seven. Take the true gauge cohomology first in
these remaining subcomplexes. At the first remaining
vector degree the outgoing equation makes the gauge
class transport closed. Lift a transport primitive by
a gauge cocycle, then remove the gauge boundary there.
This procedure through seven uses the equation at eight
and never a primitive there. Resolution augmentation is
a quasi-isomorphism at each vector degree by filtration
by fresh letters, so the result descends to the
unresolved coefficient. This proves (1). The even
signed rotations of the six axes act throughout:
the homotopies can be chosen equivariantly, and the
final projection preserves evaluation and the cone
equations.
