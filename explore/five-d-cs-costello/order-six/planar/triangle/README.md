# A three-point recursion for the planar coefficients

Use the [planar single-word normalization](../README.md#1-the-coefficient-multiplying-one-cyclic-word).
Write
$$
 F(z)=e^{bz} A(z),\qquad b^2=-1/4,\qquad
 A(z)=1+\sum_{n>0\text{ even}} A_n z^n .
$$
Here $F$ collects the top power of rank in the original interactions,
with coefficient $k_n^{\rm top}$ for even $n$ and $b k_n^{\rm top}$
for odd $n$. The common exponential can be removed from the local
equation. We give a recursion using **only trivalent external data**.
In particular there is no unknown weighted four-point sum in the
right side of (1) below.

The [joined coefficient estimate](entire.md) makes both series entire, with $|A(z)|\le\exp(59|z|/2)$ and a complex zero inside $|z|<39$. The [signed 97-disk estimate](../../cartan/loop_split.md#sharper-leading-and-phase-intervals) gives $A_6<0$ after the lower insertions.

The whole series $A$ also governs the [large-area limit of the rank-one interaction](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/planar-rank.md) and the response of the reduced eleven-dimensional bracket near a singular normal endomorphism. An [independent four-loop soft calculation](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/edge-four.md) fixes one linear combination of the two bare six-loop integrals while leaving $T_6(1)$ itself open.

The [fixed-triangle primitive](static.md) gives the
[joined integral for each rank coefficient](join.md).
The [single marked face](marked.md) and the
[ternary tree inequalities](ternary.md) narrow the leading sixth
coefficient to $-1/696<k_6^{\rm top}<1/829$. The [radial comparison](radial_ratio.md)
gives a strict positive lower bound for the entire marked area
insertion and improves this to $-1/755<k_6^{\rm top}<1/912$.
The [second enumeration](../../../../../notes/reviews/2026-12-13-ternary.md)
reconstructs all the inequalities and checks the endpoint floors.

The [sign chambers](chambers.md) reduce the unknown at sixth
order to one signed mean. Disk 539 takes both signs already for
the all-positive choice of direction.

The [Hermite expansion](hermite.md) is absolutely summable even after
integrating the positions. Its [offset identity](offsets.md) gives a
pointwise proof of insertion. At six labels the [fifteen matching
supports](matching.md) admit a bound at once for every positive odd
multiplicity. The [independent pair integral](../../../../../notes/reviews/2026-12-13-matching.md)
sharpens their joint upper bound to 409/250 in the unscaled mean.
The [stars](star_bounds.md) cover 66 more supports. The
[independent sign and moment check](../../../../../notes/reviews/2026-12-13-star-bounds.md)
gives sharper bounds on both kinds of star. The other supports
still contribute.

## Disk formula

Take an oriented disk with three boundary vertices labelled
$0,1,2$ counterclockwise and $h$ interior vertices. For each
simple triangulation use one positive variable $t_e$ per internal
edge, including the edges from the boundary to the interior.
There are $3h$ such variables. Divide out a common positive scale.
Throughout, disks are counted up to oriented equivalence preserving
each boundary label. An unlabelled interior is meant. An automorphism
fixing an oriented boundary edge fixes its incident triangle, then
every triangle, so its order is one.

Set the three boundary points to $P_0=0,P_1=(1,0),P_2=(0,1)$
in a plane with determinant $[\ ,\ ]$. Place each interior point
$Y_i$ at the weighted mean of its neighbours with weights $t_e$.
Denote the grounded weighted Laplacian by $M$. Its diagonal at $i$
is the sum of the incident weights, and its off-diagonal at $ij$
is minus the weight between the two interior vertices.
For an oriented triangle $v$ with corners $a,b,c$ set
$$
 \Delta_v=[Y_b-Y_a,Y_c-Y_a],
$$
where at boundary vertices $Y_a=P_a$. For any even $h>0$ define
$$
 \rho_h=\frac{\operatorname{Pf}(-\tfrac12 dM\,M^{-1}\wedge dM)}
                  {\sqrt{\det M}},\qquad
 \Theta_h=dY^1_1\wedge\cdots\wedge dY^1_h
           \wedge dY^2_1\wedge\cdots\wedge dY^2_h .
$$
Interior vertices here are numbered in an arbitrary chosen order.
When a derivative of the exterior points is taken, $dY$ includes
that derivative. Write $D$ for varying $P_1$ with velocity $P_1$
and holding the other two corners fixed. Define $T_h(W)$ by summing
$$
 \frac{\sigma}{\pi^{h/2}}\int W\,
 \rho_h\wedge\iota_D\Theta_h
$$
over the triangulations, with oriented projective measure as below.
The contraction means inserting the velocity in the first argument
of the alternating form. The polynomial $W$ may depend on all
triangle areas of the disk.

**Theorem.** With $[z^r]$ denoting coefficient extraction,
$$
 \boxed{\displaystyle
 n A_n=\sum_{0<h\le n\text{ even}}
 T_h\left([z^{n-h}]\prod_v A(z\Delta_v)\right).} \tag{1}
$$
In particular, if $S_j=\sum_v\Delta_v^j$ and
$S_{22}=\sum_{v<w}\Delta_v^2\Delta_w^2$, then
$$
\begin{aligned}
 2A_2&=T_2(1),\\
 4A_4&=T_4(1)+A_2T_2(S_2),\\
 6A_6&=T_6(1)+A_2T_4(S_2)+A_4T_2(S_4)+A_2^2 T_2(S_{22}).
\end{aligned}
$$
The [low-order evaluations](low.md) recover the original second and
fourth coefficients, with all signs included. Evaluating all
lower-order insertions gives the exact reduction
$$
 \boxed{\displaystyle k_6^{\rm top}=\frac{T_6(1)}6
 -\frac{3261482016059593}{1482902733312000000}
 +\frac{101866583257931}{482061079019520000}\pi^2 .}
$$
Only the unweighted six-interior contribution remains here.
Its finite-period evaluation is open.

## Orientation and the four-point equation

For the proof allow any triangular disk cellulation arising from a
connected planar trivalent ribbon graph with all external slots on
the designated boundary. A triangle corresponds to a trivalent
vertex, an internal edge to a propagator, an interior vertex to
a bounded face of the ribbon. Allow loops, multiple edges and
folded triangles here. The successive exterior arcs between slots
supply the labelled boundary points. Equivalently, glue the cyclic
triangles along paired half-edges, reversing their directions.
The nonempty trace is the oriented exterior word and the empty
traces give the interior vertices. An external slot is an unglued
side, with momentum the displacement along it. A common sign
reversal on the two current components leaves all the forms and
determinants above unchanged.

Order triangles and internal edges arbitrarily. Direct each internal
propagator, listing its tail slot before its head slot. The first
factor in $\sigma$ is the sign of the permutation taking the external
slots in boundary order followed by the propagator pairs in order
to the cyclic slots of the triangles in triangle order. Let $B$
have one row per propagator with $+1$ at its tail triangle, $-1$
at its head, omitting the final triangle column. Let $C$ have the
oriented interior face cycles as rows in the chosen order. The
second factor is $\operatorname{sgn}\det\binom{B^{\mathsf T}}{C}$.
For example on a directed side $ij$ of the tail triangle one can
take $C$ there to be the unit vector at $i$ minus that at $j$, with
the boundary unit vectors set to zero. The integration orientation
is $\iota_{\sum t_e\partial_{t_e}}\bigwedge_e dt_e$.
These conventions give the same result on changing any auxiliary
order or direction. For a quadrilateral with sides $01,12,23,30$
the two trees have signs $+1$ on the $02$ diagonal and $-1$ on $13$.

Here is the comparison with the physical equation. The first sign
is the single-word Wick sign, since reversing two local slots
reverses the bare commutator. The other factor converts the [positive
cycle convention](../../../../../code/htk/CONVENTIONS.md) to the
face basis. The duality of complementary spanning trees makes the
face basis unimodular. The current differences between neighboring
faces give every conserved extension, and the voltage equations
are precisely the displayed means. The two holomorphic blocks are
$-M\,dY^a$, cancelling $(\det M)^{-2}$ with positive sign.
The remaining metric block is $\rho_h$. In the [heat and Wick
normalization](../../ladders/README.md#integration-and-physical-signs)
the Wick exponent for $2h+2$ vertices is
$\binom{2h+2}2+\binom{2h+1}2+5(2h+1)$, even. The raw sign
$(-1)^{\binom h2}$ cancels the sign in the stripped power of the
coupling for even $h$, leaving $\pi^{-h/2}$.
The vertex weights after removing the common exponential are
$A(z\Delta_v)$. The weight of the disk also includes $z^h$.
Fixing an oriented word removes the graph automorphism divisor by
orbit counting, as the rooted ribbon has trivial stabilizer.

It follows from the [all-input equation](../../../../../notes/5d-cs-all-orders/sections/all_orders.tex)
that the resulting four-sided sum, now with $3h+1$ internal
edges, integrates to zero at each coefficient. Its integrand uses
$\rho_h\wedge\Theta_h$ with fixed exterior points, and the tree
convention $\rho_0=\Theta_0=1$. Adding zero graphs does not change
this assertion. In particular an edge with no face column or a
second copy of the same pair with the same endpoints makes the
integrand independent of a nonradial resistance direction. More
generally if a connected subgraph with $r>0$ independent cycles
has at most $3r$ internal edges, adapt the cycle basis to start with
those cycles. Use the [Gaussian section formula](../../logarithmic/count.md#a-signed-determinant-as-a-zero-count)
pointwise, with $W=C\operatorname{diag}(\sqrt t) f$ conditioned
to vanish. The first $r$ rows of each of the two voltage blocks
and of $dW$ are supported on the subgraph. All three sets annihilate
its scale, by the voltage equations and $W=0$. Thus their wedge
vanishes, and the conditional average gives zero also for the
Pfaffian form. This accounts for the extension beyond the tight
graphs in the physical sum.

## External variation and the three-contact term

The metric form is closed. In the metric $M$, the connection
$d+\tfrac12 M^{-1}dM$ has curvature
$-\tfrac14 M^{-1}dM\wedge M^{-1}dM$. In an oriented orthonormal
frame $\rho_h$ is the Pfaffian of twice this curvature, closed by
the Bianchi identity. Equivalently, in the frame of weighted
cycles $\operatorname{diag}(\sqrt t)C^{\mathsf T}$ the connection
is the Euclidean one followed by orthogonal restriction to the
cycle space.

We describe the regularity needed for Stokes' theorem. In a sector
$t_1\le\dots\le t_E=1$ take $s_i=\sqrt{t_i/t_{i+1}}$. The minors
of the weighted cycle frame are constant multiples of products
of square roots. The greedy basis choosing columns from largest
to smallest maximizes the number in every terminal segment of
the order. Dividing all minors by its minor therefore leaves
monomials with nonnegative exponents in the $s_i$, including
one constant. In this chart one gets a smooth frame by making
the chosen minor the identity via column operations. The induced
connection and its Pfaffian are smooth up to every cube face.
The harmonic coordinates are smooth there too. The grounded
tree formula expresses them as weighted averages of boundary
positions with products of $t$ from the same bases. This also
follows from Cauchy–Binet applied to the Laplacian equations.
The same greedy factor squared works in numerator and denominator.
These assertions include arbitrary external variations. Thus the
forms being differentiated are integrable on the compact sector
cubes, and common walls where two lengths agree cancel in pairs.

Use a variable exterior parameter $u$ changing the polygon corners.
Write $W=\prod_v A(z\Delta_v)$, a polynomial at each fixed order.
For $\omega=W\rho_h\wedge\Theta_h$ on the extended space,
$$
 d\omega=du\wedge (\partial_u^{\rm ext} W)\rho_h\wedge\Theta_h .
$$
The partial derivative here changes only the exterior corners at
fixed interior coordinates. Every differential of an interior
coordinate already occurs in $\Theta_h$. Hence differentiation
of the integrated four-point equation gives the integrated
partial derivative plus the outward boundary integral of
$\iota_{\partial_u}\omega$, with a plus sign. This applies also
to the two trees, where the boundary term is empty.

A scale face has a nonempty proper edge set $H$ shrinking with
one common scale. Write $r$ for the cycle rank of $H$. A cycle
basis beginning with those $r$ rows, rescaled by the inverse
square root of the shrinking scale, limits in the weighted frame
to the orthogonal sum of those cycles and the quotient cycles.
The connection on the face splits, so the Euler form is the
ordered product and vanishes if $r$ is odd. The voltages give
the quotient currents first and then the current solution on $H$
with the incident flows prescribed. Indeed for cycles internal to
$H$ divide the voltage equation by its common scale. For the
other cycles the shrinking edges disappear. This proves the
factorization on each open scale face, sufficient by smooth
extension. If $H$ has several edge components the individual
component ratios supply an unused scale direction, so the
boundary integral vanishes.

For connected $H$ with $k$ slots leading outside it, counting
also the original external slots there, one has
$|E_H|=3r+k-3$. The small projective factor has dimension
$3r+k-4$. At most $r$ Euler and $2r$ holomorphic degrees are
available on that factor. Thus $k\le4$. When $k\le2$ and $r>0$
all inner currents are multiples of a single vector for fixed
exterior data. The number of inside holomorphic directions is
then at most $r$. The only remaining dimensional possibility
for $r$ positive even is $r=k=2$, since for $k=1$ all incoming
momenta vanish. In a two-terminal subgraph with two slots the
two crossing flows agree up to sign. If both are internal
propagators outside $H$, their two cycle columns in the quotient
agree up to the same sign. The difference of the two crossing
lengths is then unused on the face. If one is an external slot
the other is a bridge and its length is unused. In this latter
case the quotient has at least two propagators since the original
graph has four external slots. Both slots cannot already be
external on a connected proper part. A tree component with an
edge has $k\ge4$.

For a nonzero contribution the slots of $H$ all lie on its
unbounded face. To see this directly in the dual, any further
edge drawn in a bounded face must attach there without an
original exterior leg. If it only gives bridges, their lengths
are absent. Otherwise there are at least two regions in the
subdivision of that bounded face. On the limiting face all their
points agree. Indeed they form one connected component after
deleting the dual edges of $H$, with no fixed exterior corner.
The limiting mean equations force a common value there, by
connectedness. Thus two rows of each complete holomorphic block
coincide, also in the exterior differential. The boundary form is
zero. This also disposes of components of the quotient attached
only inside a bounded face. Consequently the surviving faces are
computed by ordinary disk insertion.

For clarity, the insertion signs can be read before any integration.
Put the small edges first and write their lengths as
$\varepsilon t'_e$, choosing a sum-one scale in each factor.
Contraction of the full ordered volume by its Euler vector gives
the sign $(-1)^{|E_H|}$ in front of $d\varepsilon$, followed by
the two projective orientations. The outward boundary at zero
has sign $(-1)^{|E_H|+1}$. The incidence sign factors without
an extra sign. Order the small vertices first, replacing the
last small incidence row by the sum over those vertices to make
the quotient row. Moving the $r$ small cycle rows across the
quotient incidence rows costs even parity. One may root the
reduced incidence matrix at a vertex outside $H$. When the
quotient consists only of the insertion vertex and self-edges,
omit the last small vertex instead. Expanding the slot of the
quotient vertex by the ordered small slots and their edge pairs
also factors the half-edge sign, since whole edge pairs have
even length. In the Pfaffian and the two holomorphic blocks all
inside and outside row counts are even. These choices give the
same face sign for every filling of a fixed quotient slot.
Conversely, a quotient with a distinguished slot and an oriented
filling recovers the graph and shrinking edge set. For a fixed
quotient vertex choose any one start in its cyclic order to
label the filling. There is no further cyclic multiplicity.

* For $k=4$ the sign is positive. The inside form is saturated
  in the scale-face variables of $H$, so the contraction in $u$
  acts on the outside form. Summing the inside forms gives the
  four-point equation on the incident flows. It vanishes at the
  required lower order, since $|E_H|<|E|$ implies $r<h$.
  The quotient corner values can be held arbitrary in this
  cancellation, including degeneracies.
* For $k=3$ the sign is negative. Now $r>0$ and the small factor
  requires one of its holomorphic differentials in an exterior
  direction. The quotient $\Theta_{h-r}$ already contains every
  differential of the quotient interior positions. Before
  contracting in $u$, discard terms containing another copy of
  any of these differentials. What remains is precisely the
  contraction of the small triangle by the variation of its
  **original exterior corners**, keeping the quotient interior
  positions fixed. This rule follows from the wedge on the
  extended space and so includes terms where the contraction
  initially appeared to fall on an outside row.

In the trivalent term, if a vertex of the small ribbon has an
outside leg, its corresponding boundary side is fixed by the
slot. All other inside weights are exactly those of the
three-sided disk. A loop, two edges with the same endpoints,
or an edge between two boundary vertices in that disk gives a
nonradial resistance direction absent from the metric and the
positions. Its transgression vanishes. Thus only simple
triangulations of the boundary triangle remain.

## Identification of the triangle one-form

Fix the order $n$ of the sum over fillings of a single triangle.
Its contracted integral is a polynomial one-form in the three
corner positions. Under simultaneous affine changes the form
transforms by the $n$th determinant power. Each pair of
holomorphic blocks contributes the $r$th power and the vertex
weights give the remaining $n-r$. The form is symmetric in all
three corners. Cyclic rotation preserves all signs. For reversal
there are $2r+1$ triangular vertices with reversed cyclic orders
and the external three slots are reversed too. The permutation
sign is therefore unchanged. The $r$ bounded faces may be taken
with the reversed directions, also with unchanged determinant
since $r$ is even. The even series $A$ is invariant under all
the resulting triangle sign reversals.

When the base corner moves, use absolute positions throughout.
Changing the origin adds a common translation to all velocities,
while the resistance differentials stay fixed. The combined form
kills this ambiguity because the cyclic symmetry fixes no nonzero
translation covector.

At a noncollinear triple each permutation is realized by an affine
map of determinant $\pm1$. Its linear part acts as the two-dimensional
standard representation of the three-letter permutation group.
The tangent space is the tensor product of that representation
with the three-letter permutation representation. Its invariant
covectors have dimension one, since the latter representation
is the sum of the trivial and the standard representations.
Equivalently a matrix commuting with the 120-degree rotation and
a reflection in an equilateral frame is scalar. Hence the one-form
is a scalar multiple of $d(\Delta^n)$, with $\Delta$ the oriented
area determinant of the exterior triangle. The coefficient is
constant on all noncollinear triples by affine covariance and the
formula extends by polynomiality. Evaluating at the specified
unit triangle with velocity $D$ gives $n$ times this coefficient.

Finally compare the partial derivative of each original vertex
factor with the negative three-contact term replacing that factor.
Assume equality of the two one-forms at all lower positive even
orders. For every outside graph with positive loop number their
difference at order $n$ vanishes by this induction assumption,
since the outside loop degree is positive. In the two trees only
the order $n$ difference can remain, with the other vertex bare.
It multiplies
$$
 d(\Delta_{012}^n+\Delta_{023}^n-\Delta_{013}^n-\Delta_{123}^n).
$$
This covector is not identically zero. At corners
$(0,(1,0),0,(0,1))$ moving the second point by itself gives
$-2n$. Thus the order $n$ difference is zero as well. This
proves (1) starting at $n=2$ and fixes the sign without using
any fitted coefficient.
