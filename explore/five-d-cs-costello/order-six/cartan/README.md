# A three-point formula at every rank

The [disk recursion](../planar/triangle/README.md) takes the largest
rank power. Here there is an analogous recursion **before taking
any rank coefficient**. It uses connected graphs with three labelled
external slots. At positive loop order the summand is a single
contraction of the holomorphic volume form, with an adjoint insertion
summed over its internal edges. We give both the single- and
double-trace identities, including the term due to removing the
scalar matrix. They determine the cubic from positive-loop trivalent
integrals involving only lower cubics.

Take the [all-input local equation](../../../../notes/5d-cs-all-orders/sections/all_orders.tex)
in its defining trace convention. Write $z=\hbar\sqrt\mu$ with
$\mu=\epsilon\pi\nu$ and $b=a/(N\sqrt\mu)$, so $b^2=-1/4$.
For three traceless matrices with incoming momenta of sum zero put
$\omega=[p_0,p_1]$ using the determinant in two dimensions. The
trilinear Taylor coefficient at a vertex is the series
$$
 T=\sum_{n\text{ even}} k_n(N)(z\omega)^n f+
   bN\sum_{n\text{ odd}} k_n(N)(z\omega)^n D,\qquad k_0=k_1=1,
$$
where $f=\operatorname{tr}(X_0[X_1,X_2])$ and
$D=\operatorname{tr}(X_0\{X_1,X_2\})$. The braces denote the
anticommutator. Use a traceless diagonal matrix $H$ and a two-vector
$v$. On input matrices satisfying $[H,X_i]=\lambda_i X_i$, write
$$
 c_i=[v,p_i],\qquad
 \dot\omega=\lambda_0 c_1-\lambda_1 c_0,\qquad
 B=\sum_{i=0}^2 c_i\operatorname{tr}(HX_i)
                    \operatorname{tr}(X_{i+1}X_{i+2}),
$$
using cyclic subscripts. Only $\sum_i\lambda_i=0$ contributes.
Extend by multilinearity.

The full leading coefficient at sixth order is
[strictly negative](riesz.md). The proof includes all 97 supported
disks and the lower-order insertions. It uses [32 exact factorial
expansions](atlas.md) with a separate [arithmetic check](../../../../notes/reviews/2026-12-14-riesz.md).

Combining all [97 individual lifts](atlas_cuts.md) on common
networks gives [two-sided bounds](mesh_bounds.md) on the integrated
sum and the leading coefficients. For the phase convention there,
a positive four-phase representation through order seven exists
with all four shifts strictly between zero and one.

The [marked cube](cube_rank.md) retains the three rank powers
together on a single integration domain. It gives 8,217,018
distinct powers from seventeen placements.
[Simultaneous integral bounds](rank_prices.md) on all these powers
give strict negativity of the cube contribution for squared
rank at least $1177/50$.
The [marked triangle placements](triangle_merge.md) on core three
give five combined polynomials containing 26,025,729 monomials.
The [integrated triangle bounds](triangle_prices.md) give a negative
triangle contribution for squared rank at least $971/50$, and a
negative full planar sum for squared rank at least $1001/50$.

[Pressure coordinates](pressure.md) give the three signed densities
from a cubic Hessian. The [two distinct ratios on 2117](pressure2117.md)
persist after integrating the pressure variables at fixed currents.

For [rank at least 2507](cotree_cap.md) the full sixth-order
coefficient and all six rank derivatives are strictly negative.
A separate cotree argument bounds absolute integrals even with
a power of the ratio of largest to smallest core length.
The [joint fourth moment](../paired-extra/strand_four.md) lowers
the sufficient threshold to 2231. Excluding
[forbidden path pairs](../paired-extra/strand_paths.md)
further lowers it to 1725.

At seventh order, a [four-point test](rank_seven.md) and
[two-source flow volumes](area_seven.md) give strict negativity
of the full factor and its first six derivatives at every real
rank at least 12940.

## Two coefficients per even order

Let $U_n$ be the positive-loop integral below. Then for every $n\ge2$
$$
\boxed{
 U_n=\omega^{n-1}
 \begin{cases}
  (n k_n+N^2 k_{n-1}/4)\dot\omega f + N k_{n-1} B,&n\text{ even},\\
  bN(n k_n-k_{n-1})\dot\omega D,&n\text{ odd}.
 \end{cases}}                                                     \tag{1}
$$
For all numerical extractions take $N\ge4$,
$H=\operatorname{diag}(1,0,0,-1,0,\ldots)$ and
$(p_0,p_1,p_2)=((1,0),(0,1),(-1,-1))$. Use the matrix units $E_{ij}$.

* The first detector has $(X_0,X_1,X_2)=(E_{12},E_{23},E_{31})$
  and $v=(1,0)$. It gives $\dot\omega f=\dot\omega D=1$, $B=0$.
* The second has $(X_0,X_1,X_2)=(H/2,E_{23},E_{32})$ and $v=(0,-1)$.
  It gives $\dot\omega=0$, $B=1$.

The identity is in the formal trace algebra and specializes also at
smaller rank. Extraction by the two separate tests uses the indicated
larger ranks. At order six write $U_{6,h}^{(1)},U_{6,h}^{(2)}$ for the
two tests at loop number $h$. In the [sixth-order table](../tensor/README.md)
the three missing numbers consequently have the common formula
$$
 c_d=\frac16[N^d]\left(
    U_{6,6}^{(1)}+U_{6,4}^{(1)}+U_{6,2}^{(1)}-N^2 k_5/4
                      \right),\qquad d=2,4,6.                   \tag{2}
$$
The second detector gives $\sum_h U_{6,h}^{(2)}=N k_5$ with no unknown
terms. [Exact theta values](cartan.json) give $U_{6,2}^{(i)}$ for
both tests. In that file the field `higher_without_unknowns` at order
six gives the sum of the four- and six-loop tests after subtracting
$6\sum_{d=2,4,6}c_d N^d$ from the first test.
In particular its constant coefficient is $179/61776$ and the
coefficient of $N$ in the second test is $-179/61776$.
This is a reduction, leaving the numerical integration of the
unknown six-loop terms open.

## Definition of the three-point integrals

Sum over connected trivalent graphs with the three labelled slots,
$h$ independent cycles for each positive even $h\le n$, hence
$2h+1$ vertices and $3h$ internal edges. Include the reciprocal
automorphism order fixing the labels. Use the trace pairing on
traceless matrices. At one end of each edge choose an eigenbasis
for $\operatorname{ad}_H$ and at the opposite end its trace-dual
basis. Sum over all paired assignments. At each vertex the product
of traces is zero unless its three weights sum to zero, since
the trace of a commutator is zero.

Direct each edge, taking the incoming momentum $p_e$ and weight
$\lambda_e$ at the **tail slot**, with their negatives at the head.
The edge momenta are the unique flows conserving momentum at each
vertex and satisfying $C\operatorname{diag}(t)p=0$ for positive
resistances $t_e$, where the rows of $C$ form an integral cycle
basis. With a fixed particular conserved routing $p^0$, define $Y$
by $p=p^0+C^{\mathsf T}Y$ on the internal slots, so
$$
 M=C\operatorname{diag}(t)C^{\mathsf T},\qquad
 Y=-M^{-1}C\operatorname{diag}(t)p^0 .
$$
Write $C_e$ for a column. Use
$$
 \rho_h=\frac{\operatorname{Pf}(-dM\,M^{-1}\wedge dM/2)}
                   {\sqrt{\det M}},\quad
 \Theta_h=\bigwedge_{j=1}^h dY_j^1\wedge\bigwedge_{j=1}^h dY_j^2,
 \quad
 \dot Y=-M^{-1}\sum_e C_e t_e\lambda_e v.                        \tag{3}
$$
Insert the array $\dot Y$ into the **first** argument of the volume
form on the $Y$ space and pull the other differentials back along
the resistance solution. Equivalently vary the external momenta by
$\lambda_i v$ and the particular routing by $\lambda_e v$. This
explains why every internal edge occurs in (3). The particular
routing at zero variation only shifts $Y$ by a constant.

The summand, before the automorphism divisor, is
$$
 \frac{\sigma}{\pi^{h/2}}
 \int_{t>0\,/\,\mathbb R_{>0}}
  \left([z^{n-h}]\prod_{w\text{ vertex}} T_w\right)
        \rho_h\wedge\iota_{\dot Y}\Theta_h.                     \tag{4}
$$
Use arbitrary orders of vertices, edges and the three local flags.
Here $\sigma$ is the product of the following two signs.

1. Permute the three listed external slots followed by the ordered
   tail-head pairs to the vertex flags in order.
2. Take the determinant sign of the incidence rows ($+1$ at a tail,
   $-1$ at a head) omitting the last vertex, then the rows of $C$.

The orientation is contraction of the edge volume form by its
positive radial vector. Reordering edges, reversing an edge, changing
a cycle basis, reordering vertices or changing flag orders all leave
the signed integral unchanged. For example a cycle orientation
change negates the Pfaffian sign and the second sign at once.

## Proof by one soft external leg

Use the four-point equation in external order $H,X_0,X_1,X_2$ and
differentiate at momentum $p_H=\delta v$ with $\delta=0$, adjusting
$p_2$ by $-\delta v$. Its positive-loop integrals have the same
signs and metric factor as (4), with four external flags,
$3h+1$ edges and $\Theta_h$ in place of its contraction.
The [Wick and cycle calculation](../planar/triangle/README.md#orientation-and-the-four-point-equation)
applies before choosing any trace word. In an arbitrary integral
cycle basis the two voltage blocks are $-M\,dY^a$, cancelling the
two inverse determinants. The real block and the normalization
use only the cycle number. The two half-edge orders enter through
the first sign, with both words retained in each $T$. Keep the
original graph symmetry divisors.

One may include all connected trivalent graphs. For a connected
subgraph with $r>0$ cycles on at most $3r$ edges use the
[Gaussian determinant identity](../logarithmic/count.md#a-signed-determinant-as-a-zero-count).
Choose the first $r$ cycles inside. The first $r$ rows of both
voltage blocks and of the differential of
$C\operatorname{diag}(\sqrt t)g$, conditioned on this last array
vanishing for a standard Gaussian vector $g$, are supported there
and kill the subgraph scale. These $3r$ rows wedge to zero.
This supplies precisely the needed extra zero graphs, also
with vertex polynomials. Bridges give a missing resistance direction.
The integrals are differentiable in external momenta coefficient by
coefficient. For example order the lengths with maximum one and
use square roots of consecutive ratios. The weighted-cycle minors
are square-root monomials. Divide them by the minor from the greedy
basis taking longest edges first. All ratios have nonnegative powers,
since the basis takes as many edges as possible from each terminal
segment. The resulting frame with this minor made the identity
is smooth on the closed cube. Hence so is the metric Euler form in
that frame. The flow formula uses the same squared minors by
Cauchy–Binet, giving a smooth quotient with denominator at least one
after the same division. This proves integrability for (3)–(4)
as well, including derivatives. The argument is the
[sector calculation](../planar/triangle/README.md#external-variation-and-the-three-contact-term)
with cycle columns replacing the planar face columns.

In a positive-loop graph the vertex carrying $H$ must subdivide
an internal edge, since an additional external slot there leaves
a bridge. Suppress that vertex and call the merged edge $e$.
Conversely insert a vertex, last in vertex order, on any directed
edge $e$, last in edge order, with local flags (preceding edge,
$H$, following edge). Give the two segments resistances
$(1-r)t_e,r t_e$ with $0<r<1$. The cycle column is duplicated.
A particular flow on the second segment is that on the first
minus $\delta v$. Thus
$$
 \partial_r Y=\delta M^{-1} C_e t_e v .
$$
The metric is independent of $r$, so the full form is zero at
$\delta=0$. At first derivative only this column contributes.
In particular every vertex weight can be taken at zero variation.
The new vertex has determinant zero there, leaving only its
commutator. Contracting its colors inserts $[H,\cdot]$ on the
original tail, with eigenvalue $\lambda_e$. The remaining integrand
is independent of $r$, giving unit mass.

For the sign, the two-edge chart has positive Jacobian. In the
new half-edge permutation, moving $H$ and the two added flags
to the final vertex has even total parity. In the incidence
determinant replace the last old vertex row by the sum over old
vertices. It has entries $(1,-1)$ on the two segments and moves
past $h$ cycle rows with even parity. Subtract the first segment
column from the second and expand in the last row, giving
determinant ratio $-2$. Moving the final $dr$ from the last
argument of the holomorphic block to the first contributes $-1$.
Finally (3) itself has a minus sign. The differentiated graph
therefore contributes **minus** (4) at the chosen edge.
Summing over the edges with the old automorphism divisor is exact
by orbit-stabilizer, since a subdivided graph with labelled $H$
remembers the chosen edge, including both of its flags as an
unordered pair. This argument includes parallel edges.

The three trees can be written with $H$ paired with slot $i$ and
the other two labels in cyclic order. This makes each tree sign
positive. Put
$$
 J_H X=\{H,X\}-2\operatorname{tr}(HX)I/N .
$$
If the vertex at $H$ is bare it sends $[H,X_i]$ into slot $i$.
Differentiating the remaining vertex then gives the change of
$T$ under $p_i\mapsto p_i+\delta\lambda_i v$ for all $i$,
since the common adjustment of $p_2$ cancels by weight balance.
The only other possibility is the order-one vertex at $H$,
giving $bNz\sum_i c_i T(\ldots,J_H X_i,\ldots)$. The trace identities are
$$
 \sum_i c_i f(\ldots,J_H X_i,\ldots)=-\dot\omega D,\qquad
 \sum_i c_i D(\ldots,J_H X_i,\ldots)=-\dot\omega f-4B/N .
$$
Indeed on a forward matrix-unit cycle $ab,bc,ca$ the three
anticommutator weights are $H_a+H_b,H_b+H_c,H_c+H_a$.
Their $c_i$-weighted sum is $-\dot\omega$, using
$c_0+c_1+c_2=0$. The reversed word gives the opposite, and linear
extension includes diagonal slots. Only the symmetric trace
receives the scalar subtraction. Combining the trees with the
negative contribution (4) proves (1). Thus division by $n$ in
the recursion has no fitted normalization.

## Direct theta evaluation

For $h=2$ remove bridges and suppress the three labelled bivalent
vertices. The remaining cubic core has two vertices and three
paths between them. A self-loop would require a bridge. Orient
the paths left to right with cycle columns
$C_0=(1,0), C_1=(0,1), C_2=(-1,-1)$. Put $T_i$ for path totals
in this calculation, and $r_l$ for the fraction downstream of the
mark with label $l$. These fractions decrease along each path.
For path $i$ let $d_i=\sum_{l\text{ on }i}r_l p_l$ and put
$q_i=(1/T_i)/\sum_j (1/T_j)$. The beginning momentum of the path
is $x_i=d_i-q_i\sum_j d_j$, since $T_i(x_i-d_i)$ is common to
all three paths. Subtract $p_l$ when crossing mark $l$.
The terminal determinants are $[x_0,x_1]$ and the corresponding
determinant at the other end. The determinant at a mark is
$-[x,p_l]$ for the momentum $x$ just before the mark.

Write $L=\sum_{i<j}T_iT_j$. The real form is the projective
volume of the three totals divided by $2L^{3/2}$. In the
holomorphic determinant remove $M^{-1}$ from both blocks,
giving $L^{-2}$. This leaves columns

* $-C_i\otimes v$ for the chosen segment on path $i$, multiplied
  by its length and the tail weight,
* $C_i\otimes p_l$ times $T_i$ for the mark $l$ on path $i$.

Here the rows are in the order of (3), component first. If $m_i$
counts columns on path $i$ then $m_i\le2$ is necessary and
$\sum m_i=4$. Write the chosen length as path total times segment
fraction. The scalar projective measure after stripping fractions
is $\prod T_i^{m_i}/(2\pi L^{7/2})$. Inverting all three totals
and normalizing their reciprocals to sum one gives the Dirichlet
integral in $q$ with parameters $5/2-m_i$, all strictly positive.
Thus the moment for $\prod q_i^{a_i}$ is
$$
 \frac{\prod_i\Gamma(5/2-m_i+a_i)}
 {2\pi\,\Gamma(7/2+\sum_i a_i)} .
$$
For the remaining fractions integrate monomials on each ordered
interval by successive primitives. The chart sign moves all totals
before the fractions, then the fractions to label order. Each
path's own chart has positive determinant.

There are six ordered labelings with path lengths in marks $(2,1,0)$
and one with $(1,1,1)$ after fixing path order. Divide both sums by
two for reversal. The $(3,0,0)$ terms vanish by the column test.
[cartan.py](cartan.py) performs the integrations and contracts trace
words by joining or splitting at paired flags. The scalar term
$-1/N$ is needed only between two symmetric vertices and never on
the adjoint insertion. A cut leaves both trace strings separate
at that pair of flags. Each empty string contributes $N$.
The two tests select respectively only $\operatorname{tr}(X_0X_1X_2H)$
and $\operatorname{tr}(X_0H)\operatorname{tr}(X_1X_2)$.

For odd orders the file divides the first test by $bN$. Its
`pi2` variable denotes $\pi^2$. In particular
$$
 (U_{2,2}^{(1)},U_{2,2}^{(2)})=(-N^2/20-1,N),
 \qquad U_{3,2}^{(1)}/(bN)=-N^2/20 .
$$
They reproduce $k_2=-(3N^2+10)/20$ and $k_3=-(2N^2+5)/30$
independently. The remaining rows use the
[known lower cubics](../../../../notes/5d-cs-all-orders/README.md).
At order four, removing theta leaves the leading coefficient
$760321/13608000-130727\pi^2/23224320$, in agreement with
[the separate disk integral](../planar/triangle/periods.md).

~~~sh
python3 -B cartan.py | cmp - cartan.json
~~~

## Checks and six-loop support

The [independent matrix-unit replay](../../../../notes/reviews/2026-12-13-cartan.md)
checks the theta results including the two choices of external trace.
The [minimum-cut argument](soft.md) gives the signed six-loop
formula on 1,303 trivalent graphs, with 2,606 independent densities
when counted separately on each graph.

The [actual four-loop derivatives](four.md) have now been integrated.
Together with a [new symmetric input](resolve.md), they separate the
full four-loop contribution from the six-loop sum for all external
traceless matrices. [Independent reconstruction](../../../../notes/reviews/2026-12-13-cartan-resolve.md)
also determines which sets of matrix sizes suffice.
The three unknown sixth-order coefficients remain in the six-loop term.

## Removing known integrals

The [optimal shifts](shift.md) leave 2,490 directions on 1,293 graphs.
The [independent computation](../../../../notes/reviews/2026-12-13-cartan-shift.md)
checks optimality within the specified class, the solved part and the
remainder. All [188 solved tensors](known.md) together already span
the 23-dimensional real space. The rational ranks include explicit
conditions on the two extra period classes.

For commuting colors the bare six-loop sum has [definite signs on
identical inputs](rank.md). The [chamber analysis](../../../../notes/reviews/2026-12-13-cartan-rank.md)
classifies the other eigenspaces, including the transition at size
seven. None of these commuting tests determines a missing cubic.

The [bipolar flow calculation](../paired-extra/bipolar.md) restricts both
flows jointly using voltage reciprocity and four constraints. The
[independent lattice counts and dual certificates](../../../../notes/reviews/2026-12-13-bipolar.md)
give strict enclosures for the quadratic and quartic coefficients.
Both still contain zero.

[Removing triangles on either side of the cut](star.md) replaces 694
six-loop summands by elementary weights on 62 five-loop graphs.
After grouping there are 1,292 sufficient scalar integrals across
the two loop orders. The [independent calculation](../../../../notes/reviews/2026-12-13-cartan-star.md)
checks all signs and both minimizing shifts for these grouped matrices.
The three coefficients still require integration.

[Integrating the three mark fractions](core.md) on each of the
remaining 598 six-loop terms gives 33 sufficient scalar integrals
on 14 cubic cores. The [independent four-node calculation](../../../../notes/reviews/2026-12-13-cartan-core.md)
recovers all 5,382 entries. Separately the [joint area inequality](../paired-extra/sweep.md)
improves every one of the 9,716 paired volume bounds. The
[second computation](../../../../notes/reviews/2026-12-13-sweep.md)
checks the resulting strict intervals, which still contain zero.

For the [62 five-loop graphs](fractions5.md) the three position
integrals leave ten scalar integrals on four cubic cores. The
[independent verification](../../../../notes/reviews/2026-12-13-cartan-fractions5.md)
includes the 44 singular corners. Combining the two loop orders
leaves 43 integrals on 18 domains, of which seven integrals suffice
for the sixth power of the matrix size. The [incident length formula](tripod.md)
integrates three further variables for all 33 six-loop densities. A
[second computation](../../../../notes/reviews/2026-12-13-tripod.md)
checks all 140 vertex deletions and the 26,130 moments in the controls.
[Averaging over every graph automorphism](orbits.md) still leaves
exactly 33 six-loop directions before the incident-length integration.
The [independent orbit computation](../../../../notes/reviews/2026-12-13-cartan-orbits.md)
checks the six unshifted tests and the Petersen relation.

The [fourth length](four_lengths.md) integrates at weight at most
two with square-root letters for all 1,680 choices. The
[determinant and endpoint review](../../../../notes/reviews/2026-12-13-four-lengths.md)
also gives a separate direct integral of the scalar control. This
leaves ten dimensions for the 33 six-loop integrals. The [five-loop orbit minors](orbits5.md)
complete the rank test before incident integration on all eighteen cores.

The [sharp determinant pole](poles.md) reduces the incident rule to
259 nodes. All 33 six-loop directions survive on the respective cores
after this integration. The [larger rule on core 64](post.md) and
[separate position integrals](../../../../notes/reviews/2026-12-13-cartan-poles.md)
check the ranks on that core and the sharpness on every core.
The [alternative triangle split](fold.md) keeps 1,143 terms on
the six-loop cores and contracts the other 149. Integrate five
lengths on [eight cores with triangles](five_lengths.md) and
[six without triangles](adjacent.md), then use the
[four smaller cores](adjacent5.md). This gives 33 integrals in
dimension nine and ten in dimension six. Compare the
[two-order scalar integral](five_control.md) and the [moving pole](moving.md).
Independent checks cover the [split and ordered positions](../../../../notes/reviews/2026-12-13-cartan-fold.md),
[triangle changes of variables](../../../../notes/reviews/2026-12-13-five-lengths.md),
[transport across the four terminals](../../../../notes/reviews/2026-12-13-cartan-adjacent.md)
and the [order-ten pole](../../../../notes/reviews/2026-12-13-cartan-moving.md).
The [conic reduction](genus.md) and [independent third-angle check](../../../../notes/reviews/2026-12-13-cartan-genus.md)
remove the elliptic curve from the triangular fifth integration.
[Integrating all six incident lengths](six_lengths.md) leaves the
twenty triangular six-loop sums in dimension eight with at most
two integrations per word after the common factor of π. An [independent series](../../../../notes/reviews/2026-12-13-six-lengths.md)
checks the six-length scalar integral. [Local cancellation](periods.md)
removes the only possible positive-genus term there and leaves
just two common angle integrals beyond logarithms and dilogarithms
for each of the nine adjacent cores. On five-loop core one [both angle coefficients](periods5.md)
survive on the actual sixth-power column. On five-loop cores zero
and three [all 87 marked terms](triangle5.md) now admit six
length integrations and leave five sums in dimension five. [Fixing the three-terminal response](fiber.md) now integrates
eight lengths on the eight triangular six-loop cores, leaving
twenty sums in dimension six. The [grounded verification](../../../../notes/reviews/2026-12-13-cartan-fiber.md)
checks all 2,560 coefficients and eight positive boxes.
For the remaining 62 five-loop terms [seven integrations](seven5.md)
leave five scalar sums in dimension four. For core one the [rational coefficients](lift.md) and
[rigorous enclosures](positive.md) prove strict positivity of the
two-angle part at the marked control. On the six triangle-free six-loop
cores [seven length integrations](adjacent7.md) reduce 358 placements
to thirteen sums in dimension seven. The [physical rank check](adjacent7test.md)
retains all thirteen columns after the first of the two new integrations.
A [ninth integration](ninth.md) gives dimension five for all twenty
triangular six-loop sums. The [independent calculation](../../../../notes/reviews/2026-12-13-cartan-ninth.md)
checks 24 grounded response charts.
[All nine lengths on marked triangles](nine5.md) leave dimension two on
the 87 five-loop terms. A tenth integration on the [five split charts](tenth.md)
and [two parallel stars](parallel.md) leaves dimension four for fifteen
of the twenty six-loop triangular sums. The [three-edge cut on 49](block49.md)
also gives dimension four for two triangle-free sums.
The [three stars on 51](three_stars.md) bring the number of triangular
six-loop sums in dimension four to eighteen. [Eight integrations](adjacent8.md)
leave dimension six on seven sums from cores 52, 53 and 54.
On the marked five-loop core 3, [ten integrations](ten5.md)
leave one positive ratio for all 58 terms. The
[conjugate pole calculation](conjugate.md) gives the same dimension for
fifteen inner marks on core 0. The [shared network on 58](shared.md)
takes all twenty six-loop triangular sums to dimension four. The
[paired trees](paired8.md) give dimension six on four sums from 57 and
65. The [moving cubic](elliptic0.md) leaves one ratio also for the
fourteen exterior marks on core 0. On six loops the [direct edge](direct.md)
on 50, 56 and 59 leaves two variables for eight sums, and the
[second triangle](doubled.md) on 62 leaves three for two sums.
The [two fixed cubics](bridge61.md) on 61 and the
[adjacent triangles](paired_triangles.md) on 64 give three-dimensional
formulas for five further sums. The [second arm on 64](paired_twelve.md)
brings three of these to dimension two. The [diagonal variation](diagonal5.md)
leaves three variables on marked cores 1 and 2. On core 3 the
[final two ratios](last3.md) reduce to iterated integrals with
complete elliptic coefficients for all 58 terms. See the
[independent class check](../../../../notes/reviews/2026-12-13-last3.md).
The [fifteen inner marks on core 0](last0.md) have an elliptic
reduction as well. The [thirteenth integration](paired_thirteen.md)
leaves one ratio on core 64. On the fixed core-one control the
[complete five-length integral](signed5.md) has negative sixth
power despite its positive two-angle part, with an
[independent interval certificate](../../../../notes/reviews/2026-12-13-signed5.md).
The [moving pole on 61](bridge_twelve.md) and
[fixed cubic on 62](doubled_twelve.md) give two remaining ratios
for four further sums. At fixed exterior lengths the [three rank powers](full5.md)
on core one are all negative. The [exterior branches](branch5.md)
also certify rank two on cores zero and two. On zero the
[remaining moving poles](move0.md) require systems of ranks at
most 34 for the fourteen exterior marks.
The [rank on core three](triangle_rank.md) gives all ten
directions after five integrations, counting the four domains
separately. For the two adjacent cores the [four-terminal response](star_response.md)
reduces to one inhomogeneous Gauss equation and lower faces.
The [exterior systems](chains5.md) and [voltage slices](voltage5.md)
cover all 62 marks on these cores. A separate
[sector recurrence](recurrence.md) gives rational initial data
and order bounds on all 43 directions across both loop orders.
For the fourteen six-loop cores, [constant edge velocities](velocity.md)
reduce the position integrations to 27 or 21 nodes on every
placement. Each [edge insertion](edge_poles.md) separately has a
degree-26 polynomial and integrable monomials after restoring its length.
The [insertion ranks](edge_rank.md) reach the individual upper
bounds on all 1,143 placements and give 527 independent directions
grouped by core on the leading placements. The [disk correspondence](disk_map.md)
matches all 97 planar disks to 39 trivalent classes. It identifies
the known derivative with the integral of disk 1385 alone.
On disk 1055 the [three-loop cut](three_cut.md) gives strict
negativity. The [Gaussian lower bound](three_lower.md) and
[Hölder upper bound](three_upper.md) give
$116825872196/10^{20}<-T[1055]<1657/10^{11}$.
An [independent check](../../../../notes/reviews/2026-12-13-three-cut.md)
uses the original eighteen edges.
The [five-loop factorization](height.md) gives strict signs for
31 further disks. The [integrated estimate](height_upper.md)
makes the sum over all 45 supported disks with a cut strictly
negative. [Direct contractions](../../../../notes/reviews/2026-12-13-height.md) check
each sign in the original variables. On the other 52 disks a
[moving-corner expansion](../planar/triangle/moving_hermite.md)
bounds all perfect matchings. In the centroid convention
[all thirteen classes](../planar/triangle/moving_sign.md) change
sign even after any one chord integration, including
[arbitrary real redistributions](../planar/triangle/moving_weights.md)
among transports. In the original
one-corner convention [the three fans](fan.md) have fixed signs.
The [sum on class 1099](fan_bounds.md) is strictly positive
after full integration. The [two-vertex replacement](patch.md),
[endpoint calculation](patch_end.md) and [terminal signs](terminal.md)
give twelve further fixed one-corner signs in classes 648, 1903
and 1095. Thirteen more strict signs follow from
[interior poles](internal_pair.md), a [common quartic](quartic.md),
a [displaced exterior corner](offset.md) and the two final
contractions in [class 647](shift_apex.md) and
[class 1905](last_pole.md). [Disk 1082](twin.md) completes
the [sign table](signs.md) for the original directed motion.
All 23 reversals persist after integrating [three spoke fractions](spoke.md).
They also persist after [integrating a degree-four centre](rectangle.md)
on each of the 67 available pairs of a changing disk and a centre.
For [disk 1153](lift64.md) three centres can be treated together.
The resulting density still has both signs after six integrations.
The [two motions of class 1095](repeat.md) give exact
[angular averages and transfers](mass1095.md) on disks 1333 and 1783
with [independent checks](../../../../notes/reviews/2026-12-13-repeat.md).
Their [full signed integrals](signed1095.md) are strictly below
$-3141/10^{13}$ and $-2980/10^{13}$ respectively.
In class 1196, [pentagon interpolation](pentagon.md) and
[angular integration](mass1196.md) give [two further strict signs](signed1196.md)
with $10^{13}T[1151]<-13730$ and $10^{13}T[1213]<-4602$.
The [full signed integral on disk 1153](signed64.md) is strictly below
$-1942/10^{13}$ in the one-corner convention. The [angular checks](../../../../notes/reviews/2026-12-13-signed64.md)
use the original eighteen lengths.
The [factorial moment formula](factorial.md) eliminates the entire
exterior array for any even number of interior vertices. At sixth
order its unit grounded lengths give 26 positive and 71 negative
values. Before integrating the exterior array there are 25 positive
and 49 negative densities, 23 of both signs
and 2,433 identically zero. The complete sixth-order coefficients
remain open.
