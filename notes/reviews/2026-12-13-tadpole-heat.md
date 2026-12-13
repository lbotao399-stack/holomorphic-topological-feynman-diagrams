# Independent check of the collision identity and positive heat scales

I checked the [angular argument](../../explore/sugra-11d-qme/curvature-coupling/even-weights/tadpole/angular.md)
and its [finite-scale extension](../../explore/sugra-11d-qme/curvature-coupling/even-weights/tadpole/finite.md)
in the flat full-wedge model. Both pass in the stated formal, compactly
tested sense. I take the local solution in the [recursion](../../explore/sugra-11d-qme/curvature-coupling/even-weights/tadpole/README.md)
as input to the second assertion. The solution allows a linear density,
changes the scalar-ghost equation and drops the original grading. The
argument gives no quantization claim for the original vacuum or for
untwisted supergravity.

## Degree, rotation and scale

On a difference the radial vector corrected by rotation is
$H=x\partial_x+2\sum\bar z_i\partial_{\bar z_i}$.
It kills the holomorphic coordinates and differentials. Its divergence
in the six real and antiholomorphic slots is $1+2\cdot5=11$,
and $H(r^{-11})=-11r^{-11}$. This proves closure of the uncut
propagator off the diagonal. A holomorphic derivative at a fixed
difference multiplies its numerator by a scalar, since differentiation
does not hit $x$ or $\bar z$. Repeated differentiation preserves the
common kernel.

For $s$ vertices with $e$ internal edges and $m$ internal jet
derivatives the relative scale degree, counting differentials, is
$$
 (5-10)e-m+5(s-1)=-5(e-s+1)-m .
$$
It equals the rotation weight because each differentiated propagator
has weight $-5$ minus its derivative count. Deleting a relative $dz$
subtracts one from both. A Taylor term costs at least its rotation
weight in scale powers, with equality only for holomorphic factors.
In particular a relative external $dx$ costs one and has weight zero,
and a relative $d\bar z$ costs one and has weight minus one. A smooth
component field on a test slot therefore cannot give a new critical
term through one of these slots.

After averaging, at relative degree zero all the relative six-slot
differentials come from internal edges. Simultaneous $H$ on the
cluster annihilates those forms, so they cannot fill the relative
space. The top integral gains at least one positive integer power.
With a single extra logarithmic differential only an internal pair can
restore the missing direction. A surviving link must satisfy
$5e=6(s-1)-1$. For loop number $l=e-s+1$ this gives
$s=5l+2$, $e=6l+1$. Reflection of the real axis gives
$(-1)^{e+s-1}=(-1)^l$, leaving even loops. Removing a univalent vertex
from a larger contact leaves $5(e-1)=6(s-2)$ occupied slots on the
remaining vertices, impossible by the same kernel argument.

## Simultaneous collisions

I checked the corner estimate in variables consisting of centers and
the successive **ratios** of child scale to parent scale. For one
shrinking class the vector $H$ at leading order is its logarithmic
scale derivative plus $\mathrm i$ times the rotation of all its relative
positions. For two nested classes, changing only the larger ratio
scales the entire inner configuration as well. Changing the smaller
ratio leaves the larger configuration fixed. Their logarithmic
components in the ratio coordinates are consequently independent.
Disjoint classes give independence directly. With all internal radial
cutoffs held invariant, the zero-degree tests apply in each ratio
separately at any values of the others. At their joint zero a single
one-form can remove at most one kernel direction.

The rotations can be performed on fixed domains by the smooth
all-pair distance partition. Derivatives on separated factors cost
bounded powers in parent units. Internal heat profiles can be kept as
functions of their own edge scale divided by heat length, since the
argument uses bounded logarithmic derivatives, and no differentiated
profile breaks the internal rotation. Taylor remainders at the finite
orders needed in a fixed graph then have one positive ratio power
everywhere except possibly at one marked ratio. This is a bound on the
angular averages. It would not justify taking absolute values before
the angular cancellations.

For the analytic regulator the exceptional sum is controlled by
$\eta/(1-2^{-\eta})$ as $\eta\downarrow0$. For a marked heat edge
set $a=r^2/(4\epsilon)$ and $b=11/2+m$ for derivative count $m$.
The corresponding radial derivative of the gamma ratio is
$$
 \frac{2a^b e^{-a}}{\Gamma(b)} .
$$
Each fixed number of logarithmic derivatives multiplies this
expression by a polynomial in $a$. Its absolute sum along dyadic
radii is uniformly bounded, by geometric decay at zero and
exponential decay at infinity. The estimated contribution where
two ratios are below $2^{-M}$ is thus bounded by a graph-dependent
constant times $2^{-M}$ in either prescription. This permits isolating
one collision, summing the partition functions to one there and then
removing the separation from other collisions. The gamma derivative
alone integrates to one in $d\log r$. On the whole cluster one takes
the radial derivative of the product of lower profiles. Fixed upper
profiles tend to zero at that collision. The combined radial mass is
again one.

## Descending, sewing and signs

For a holomorphic derivative on an input, regulated Stokes with a
single $dz$ removed has two possible types of residue. If the missing
slot is internal, the inner edges would have to fill all $6(s-1)$
real and barred slots. If external, the outer edges would fill all
$6(N-s)$ such slots after contraction. Both are impossible. This
checks descent for nonroot derivatives, and simultaneous translation
gives the root derivative modulo a total derivative.

In the quadratic identity, each surviving split has odd numbers of
inner and outer edges and odd counts of relative vertices on both
sides. Moving the outer edge forms across the inner holomorphic volumes
gives the same sign for every split. Both link dimensions are even,
so ordering the two radial slots also gives one common orientation
sign. The odd Wick contractions are in edge order. Reordering a pair
of edges changes the form and contraction signs together.
For a marked heat edge in position $i$, applying the differential past
$i-1$ odd forms and bringing the new one-form to the front give
$(-1)^{2(i-1)}=1$. This is why the radial product rule is unweighted.
The one-edge link has unit heat mass and fixes the tree normalization.
The labelled factor $\binom Ns/N!=1/(s!(N-s)!)$ gives exactly one
distinguished inner insertion in the outer operation. These checks
give the unrooted composition identity with no loop-dependent change
of scale or sign.

## Positive scale

At fixed total loop power $\ell$ and arity $a$, the graph loop number
$l$ leaves at most $\ell-l$ positive-order vertices. The equality
$\sum_v(d_v-2)=a+2l-2$ bounds the sum of positive excess valences
because any valence below two costs positive perturbative order.
Classical quadratic vertices supply only $\beta,\mu$, which never pair
with each other. Their count is bounded by the other available flags
and the external slots. This rules out infinite strings of classical
quadratic insertions at a fixed coefficient.

Every connected nonvacuum term has an anchored test. At fixed upper
time Gaussian decay on a spanning tree of separated bounded groups is
integrable even after the finitely many Taylor derivatives. A vacuum
term lacks the six common-center differentials. The collision test
above includes the all-vertex cluster at finite scale, so unmarked
terms have positive small-scale degree after averaging. Rescaling by
$\sqrt L$ and taking Taylor remainders in the finite test seminorms
therefore gives the local expansion with leading term $J$.

Finally the propagator commutator is $\Delta_\epsilon-\Delta_L$.
Since the Wick operators graded commute, moving the free differential
through the heat exponential gives
$$
 (d'+\hbar\Delta_L)e^{\hbar\partial_{P_{\epsilon,L}}}
 =e^{\hbar\partial_{P_{\epsilon,L}}}(d'+\hbar\Delta_\epsilon).
$$
On a single input $d'J=0$ by full-wedge integration by parts, and
$\Delta_\epsilon J=0$ by restriction of the difference differentials
to the diagonal. In the connected expansion the surviving marked
collisions give the tested propagation of the vanishing local
defect. Fixed positive-time edges are smooth in the same estimates.
This proves the effective equation at each fixed $L$ and the
compatibility of any two positive scales. No infinite-time limit is
used.
