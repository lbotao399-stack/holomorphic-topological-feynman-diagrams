# Finite bulk3 formulas on three eight-vertex families

Take the [five-loop census](../fiveloop/enum_d3.json), original oriented
edges and arbitrary balanced rational three-component sources supported on
vertices 8 through 11. For each of the **180 original graphs** in the
[route list](routes.json), the bare integral and every finite product of
original currents have a finite evaluation formula over

$$
  \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)
   +\mathbb Q\zeta(3)^2+\mathbb Q\zeta(7).
$$

This includes repeated edges, arbitrary ordered directions and every
coefficient of the source polynomial. No independence of the constants is
assumed. The integer level can always be taken to be $8+r$ for a word of
length $r$. The proof first gives a separate convergent expansion at
$16+r$, then proves exact polynomial cancellation at $8+r$.

| Original core | Number of bare gaps covered | First-current gaps covered | Stars | Parallel pairs merged | Terminal vertices, edges, loops | Integration graph |
|---|---:|---:|---:|---:|---|---|
| V8_1 | 117 | 120 | 0 | 0 | 8, 12, 5 | Six-vertex dual path |
| V8_2 | 34 | 39 | 1 | 1 | 7, 11, 5 | V7_3 |
| V8_3 | 21 | 21 | 2 | 1 | 6, 11, 6 | V7_2 by duality |
| Total | 172 | 180 | | | | |

Counts are relative to the [bulk3 star baseline](../bulk3-star/README.md)
of 299 bare and 319 first-current gaps. The eight other covered bare
answers are known signed zeros at indices 176, 191, 194, 220, 224, 230,
237 and 238. This is a finite reduction and period-space result. The counts here precede the individual
integrations below. Outside these
routes remain 127 bare and 139 first-current gaps, distributed as
23 and 32 on V8_2, 17 and 17 on V8_3, and 87 and 90 on V8_4. These
counts describe the three target tests, without excluding other routes.

## Four shares on all 410 graphs

The [exact share spaces](share_space.md) give the minimum number
of independent marginal functions before the final length integration.
The dimensions sum to 48,752, with maximum 555. Each of the 410
[integer inverse matrices](share_complete.json) recovers the four
shares times their chain lengths from original currents. The
[full minor proof](share_exact.md) settles the last 91 upper bounds.
These dimensions apply independently of how many final period
expansions have been evaluated.

For the cube with two heavy faces the [shifted star argument](cube_lift.md)
gives an ordinary multiple zeta bound of weight seven for the bare
integral at 298. The [independent calculation](../../../notes/reviews/2026-12-13-cube-lift.md)
confirms all 280,090 reduced terms. The [first moments](cube_first.md)
at 298 also have weight at most seven. The 48 entries reduce to
the bare integral and two other scalars. The [signed bare period](cube/README.md)
is now evaluated, with a [separate Euler check](../../../notes/reviews/2026-12-13-cube298-euler.md).
The two other scalars remain open.

## Physical values and residual graphs

**All 180 angular bare values are now evaluated.** The [first-family table](path_bare.md) adds 117 results. The [other two families and combined ordering](more_bare.md) add 51 and prove separation of all 172 nonzero absolute values. Together with the earlier eight signed zeros this completes the bare part of the displayed list. The historical tables now have 283 of 410 bare entries and 93 of 410 first-current tensors at this stage. The [common slot proof](../../../notes/reviews/2026-12-13-more-bare.support.md) treats the sharp span in every nonsingular rational frame.

The [Wagner graph at 320](wagner/README.md) is the first new evaluation outside these 180 routes. The [independent integration](../../../notes/reviews/2026-12-13-wagner-bare.md) includes an absolute bound and both endpoint and triangle sectors. This brought the explicit bare count to 284 of 410. The [twelve-edge calculation](wagner/cascade.md) at 337 and the [two V8_2 graphs](wagner/pair.md) at 253 and 261 raised it to 287 of 410. The [eight Wagner values](wagner/partition.md) and [five further V8_2 calculations](../../../notes/reviews/2026-12-13-double-star.md) brought the count to 300 of 410. [The last V8_2 double star and seven more Wagner values](wagner/more.md) gave 308 of 410 at the first checkpoint. The extension by 7 in that table and the [signed calculation of 401](wagner/signed.md) gave 316 of 410. Five further rows and [366](wagner/more.md#a-separate-positive-value-at-366) gave 322 of 410. [333 and 361](wagner/more.md#graph-361) gave 324 of 410. The [streamed calculation at 398](wagner/double.md#graph-398) gave 325 of 410. [362](wagner/more.md#graph-362) gave 326 of 410. [392](wagner/double.md#graph-392) gave 327 of 410. [354](wagner/double.md#graph-354) gave 328 of 410. [405](wagner/double.md#graph-405) gave 329 of 410. [396](wagner/double.md#graph-396) gave 330 of 410. [368](wagner/double.md#graph-368) gave 331 of 410. [383](wagner/double.md#graph-383) gave 332 of 410. [357](wagner/double.md#graph-357) gave 333 of 410. [322](wagner/double.md#graph-322) gave 334 of 410. [400](wagner/double.md#graph-400) gave 335 of 410. [335](wagner/double.md#graph-335) gave 336 of 410. [330](wagner/double.md#graph-330) gave 337 of 410. [375](wagner/double.md#graph-375) gave 338 of 410. [370](wagner/double.md#graph-370) gave 339 of 410. [334](wagner/double.md#graph-334) gave 340 of 410. [336](wagner/double.md#graph-336) gave 341 of 410. [378](wagner/double.md#graph-378) gave 342 of 410. [Cube 298](cube/README.md) gave 343 of 410. [Wagner 363 and 393](wagner/double.md) give 345 of 410. The [nine side subdivisions](v7_spokes.md) admit exactly 80 minimal six-label sets for the padded incidence calculation. [Independent signed integration](../../../notes/reviews/2026-12-13-wagner-signed.md). The [six-slot theorem](wagner/fixed_slots.md) works with five graphs fixed in advance per family, now including V8_4. The [earlier all-order reduction](residual.md) remains valid over the original residual set.

The [four integrated bare kernels](direct_rank.md) and
[complete first-current tensor on graph 307](direct_307.md)
realize all five generators at every positive word length and
every ordered direction list in the unit frame. The
[other 139 graphs](residual.md) admit a separate all-order
reduction with alternating sums of [weight at most eight](star-triangle/weight-eight.md). These
bounds use the original source support. After counting the four
new bare polynomials and both tensors, including
[all 48 entries on graph 286](direct_286.md), the explicit tables
had 115 of 410 bare and 93 of 410 first-current entries before the two new tables. The four
graphs attain the five-generator span for every nonsingular rational
source frame. The [second review](../../../notes/reviews/2026-12-13-cube-currents.md)
gives the ranks for each direction and the single-edge construction
when the frame is allowed to vary.
The [independent review](../../../notes/reviews/2026-12-13-bulk3-angular.md)
checks the sign, the cubatures on the original graphs and the
separate Euler integrations.

The [full current on 195](current_195.md) gives 94 of 410 first
tensors, together with all positive dipole powers. This includes a
general interpolation theorem for arbitrary mixed current words
on purely holomorphic graphs.

The [first tensor on 289](current_289.md) brought the total to 95 of
410. Its two-share density has dimension 17 and the unintegrated
four-share density has dimension 46. The [first tensor on 190](current_190.md)
brought the total to 96 of 410. Its two sign changes at dipole power
five are exact. The [joint integral](../../../notes/reviews/2026-12-13-current190.md)
admits arbitrary simultaneous polynomial weights on four tree events
by [chain elimination](chain_omissions.md). The [complete first tensor
on 358](wagner/current_358.md) brought the total to 97 of 410. An
[independent check](../../../notes/reviews/2026-12-13-current358.md)
recovers the transfer and the 33,063 deletion terms.
The [complete first tensor on 204](current_204.md) brought the total
to 98 of 410. The [direct reconstruction](../../../notes/reviews/2026-12-13-current204.md)
checks all nine integrations and the first positive values at
powers three and thirty-seven.
The [cube at 288](current_288.md) brought the complete first tensors to
99 of 410. With 286 it gives the five formal period channels for every
nonempty list of nonzero rational directions. The [independent reconstruction](../../../notes/reviews/2026-12-13-current288.md)
also checks the exceptional directions and all 48 signs.
The [two symmetric zigzags](z5_first.md) at 129 and 150 bring
the first-current count to 101 of 410. An [independent integration](../../../notes/reviews/2026-12-13-z5-first.md)
checks all fourteen new scalar integrals and the simultaneous rank tests.
[Graphs 117 and 127](z5_general.md) bring the complete first tensors
to 103 of 410. Together they realize five formal channels in every
direction. The [independent check](../../../notes/reviews/2026-12-13-z5-general.md) includes
the 28 scalar integrations and the joint splitting group.
[Graphs 73, 75 and 96](z5_mixed.md) raise the first-tensor count
to 106 of 410. Their [independent replay](../../../notes/reviews/2026-12-13-z5-mixed.md)
also finds all 73 common choices of eight edges recovering the
currents simultaneously on the seven zigzags.

The [incident triangles](z5_triangles.md) add 69, 70, 71 and 74.
[Graphs 82 and 90](z5_quadratic.md) bring the first tensors to
112 of 410. On 82, 90, 96 and 127, second responses recover every
exceptional first direction. Independent checks cover
[joint subfamilies](../../../notes/reviews/2026-12-13-z5-binary.md),
[the first defects](../../../notes/reviews/2026-12-13-z5-geometry.md),
[twelve differentiated integrals](../../../notes/reviews/2026-12-13-z5-differentiated.md)
and [a direct square](../../../notes/reviews/2026-12-13-z5-square.md).

The [one-square test](one_square.md) adds 144, 95 and 76 for
115 complete first tensors of 410. A single integrated rational
square suffices to certify the exceptional directions on each
of the three. With the bare row supplied, the
[minimum numbers of mixed measurements](four_readings.md) are
four over the rationals and five over the reals. See the
[independent moment](../../../notes/reviews/2026-12-13-z5-extra.md)
and [directional tests](../../../notes/reviews/2026-12-13-four-readings.md).

## Several dipoles

[Joint moments](simultaneous.md) on the same graph satisfy a determinant
identity. For a pair the [inverse formula](../../../notes/reviews/2026-12-13-dipole-determinant.md)
reduces each individual product to a single sum of mixed cross currents.
The identity holds for signed densities even at zero total mass.
For the [coupled chain variables](coupling.md) a conditional formula
gives sharp maximal correlation $1/735$ on graph zero. The
[weighted orthogonality calculation](../../../notes/reviews/2026-12-13-weighted-jacobi.md)
also covers determinant weights and signed periods.

## Current and orientation conventions

Take the first three supported sources to be the unit vectors, and the
last their negative sum. To restore arbitrary sources multiply the bare
answer by $\det(\lambda_8,\lambda_9,\lambda_{10})^5$. For a positive
word of length $r$ also contract the $r$ original direction slots with
the corresponding source entries. Explicitly the factor on the entry
with indices $j_1,\ldots,j_r\in\{0,1,2\}$ is
$$
  \det(\lambda_8,\lambda_9,\lambda_{10})^5
       \prod_{k=1}^r\lambda_{8+j_k}^{a_k}
$$
for free holomorphic indices $a_k$. This follows by linearity of each
current and the determinant in each of five three-direction cycle blocks.
It holds for singular source frames by polynomiality. Displacement
derivatives multiply a positive word by $(-1)^r$.

Use the [kernel conventions](../../../code/htk/CONVENTIONS.md) with
edge-ordered Kruskal tree $T$. Its sign $\sigma_T$ is the sign of
placing the tree first times the grounded incidence determinant on
its ordered rows. Write $x_j=\log(t_j/t_{15})$ for original resistances,
$j=0,\ldots,14$. For the ordered list $y$ of original chord currents,
chord first then direction, the log-chart density is
$$
  D(t)\prod_{e=0}^{15}t_e
   =(-1)^{15}\sigma_T^3(-1)^{15+\binom52\binom32}
       \det(\partial_x y)
   =\sigma_T\det(\partial_x y).
$$
At the terminal use lexicographic edges and log ratios to the last
resistance, followed by the shares in reverse order of creation.
Call these coordinates $v$. The density in positive chart volume is
$\sigma_T\chi\det(\partial_v y)$ where
$\chi=\operatorname{sign}\det(\partial_x v)$.
The [sign list](transport.json) records $\chi,\sigma_T$ and their product
per original graph. No second resistance Jacobian enters this wedge.

## Ordered transformations

All surviving edges retain their order. Append new edges, oriented
from the smaller endpoint to the larger. At each vertex take the
neighbors in increasing order. Write $Y_{ab}=-Y_{ba}$ for the directed
current of an individual new edge.

1. Eliminate vertices 8, 9, 10, 11 in that order. For a series vertex
   with neighbors $a,b$, arm resistances $x,y$ and current injection
   $\lambda$, append the edge $ab$ of resistance $x+y$. With
   $u=x/(x+y)$ add $(1-u)\lambda,u\lambda$ at $a,b$. The old outgoing
   currents are $(1-u)\lambda-Y_{ab},u\lambda+Y_{ab}$. This also treats
   adjacent source sites, using their updated injections.
2. Eliminate the indicated centers in order. They are pairwise
   nonadjacent and originally touch no source chain, so have zero
   injection. For neighbors $a,b,c$ append private triangle sides
   $ab,ac,bc$. Their resistances are
   $R_{ab}=t_a+t_b+t_at_b/t_c$ and its permutations. The inverse is
   $t_a=R_{ab}R_{ac}/(R_{ab}+R_{ac}+R_{bc})$ and its permutations.
   The old outgoing arm to $a$ carries $-Y_{ab}-Y_{ac}$ using the
   private sides only. This is the eliminated Kirchhoff equation.
3. Merge the first repeated pair in edge order, repeating until simple.
   For parallel resistances $x,y$ use $R=xy/(x+y)$, $u=y/(x+y)$.
   Reverse to the two currents $uY,(1-u)Y$. Finally sort the terminal
   edges lexicographically.

These positive homogeneous maps are bijective with each new share in
$(0,1)$. To recover $\chi$ in full log coordinates, move the chosen
old edges to the end in neighbor order or parallel order and include
the permutation sign. The local signs are $-1,-1,+1$ for the three
steps, as seen at equal resistances. The local determinants never
vanish. Include the final sorting sign, and multiply by $(-1)^{16-m}$
to move the last log scale past the shares for $m$ terminal edges.
The scale derivative is one and every share is scale invariant.

## A finite absolutely convergent sum

The [tree expansion](../twistor-completion/transfer.md) works on these
terminals as follows. For every spanning tree $\tau$ of the terminal
multigraph let $b_\tau$ be the indicator vector of edges **outside**
the tree. For terminal resistances $R$ define
$$
  U(R)=\sum_\tau R^{b_\tau},\qquad p_\tau=R^{b_\tau}/U(R).
$$
The flow on a tree edge equals the total injection on the tail side
after cutting the edge. Put zero on omitted edges. Reverse all three
steps on that flow to get a vector $f_\tau$ of original currents,
polynomial in the shares. The matrix-tree identity gives
$y=\sum_\tau p_\tau f_\tau$ on the chords, and likewise on each
inserted edge, since the reverse maps are affine in the terminal flows.

Expand the Jacobian by its $16-m$ share columns. Each such column
gives $\sum p_\tau\partial_u f_\tau$. Let $I$ denote the ordered
complementary $m-1$ rows. Give matrices $F,B$ the respective tree rows
$(1,f_{\tau,I})$ and $(1,b_{\tau,0},\ldots,b_{\tau,m-2})$. Subtracting
the mean currents times the first row from the remaining rows of
$F^{\mathsf T}\operatorname{diag}(p)B$ leaves the log-derivative
minor. Its determinant equals
$$
 \sum_{|S|=m}\det(F_S)\det(B_S)\prod_{\tau\in S}p_\tau .
$$
Use the usual signed Laplace expansion, multiply by the $r$ inserted
tree means and integrate the polynomial shares by
$\int_0^1 u^a(1-u)^b\,du=a!b!/(a+b+1)!$.
Every remaining term is rational times
$$
 I_q(G;\alpha)=\int_{R_{m-1}=1}
  \frac{\prod_e R_e^{\alpha_e}}{U(R)^q}
    \prod_{j=0}^{m-2}\frac{dR_j}{R_j},
 \qquad q=16+r,\qquad \alpha=\sum_{k=1}^q b_{\tau_k}.
$$

For every nonempty proper edge subset $A$, write $h(A)$ for its cycle
rank. Each tree omits at least $h(A)$ edges of $A$. Nonzero $\det B_S$
gives $m$ affinely independent vectors in the hyperplane of fixed
coordinate sum, on which the sum over $A$ is nonconstant. At least one
of the $m$ chosen vectors strictly exceeds the lower bound on $A$.
Hence $\alpha(A)\ge qh(A)+1$. These inequalities give convergence by
ordering the resistances and using successive ratios. In each sector
Kruskal's tree minimizes the omitted count on every initial segment
simultaneously, so its omitted monomial bounds $U$ below and each ratio
has positive power in log volume. In particular $0<\alpha_e<q$ by
testing a singleton and its complement. The argument applies at every
intermediate step, including before any moves or parallel mergers.

## The smaller level and exact perimeter division

Alternatively start with the [linear current minor](../../nonSP/verify/k4_periods/README.md#a-linear-determinant-for-the-current-numerator).
The original density is a degree-24 polynomial divided by $U^8$
since the loop number is five and there are three directions. Each
inserted tree mean adds one $U$ in the denominator. Keep
$q=8+r$ throughout. Work now with scalar monomials
$t_e^{a_e-1}\,dt_e$, fixing one exterior edge to one. The original
density already contains the sign. Use absolute Jacobians exactly once.

* Series chains give the total power $\sum a_e$ and multiplier
  $\prod\Gamma(a_e)/\Gamma(\sum a_e)$.
* For star powers $a,b,c$ put $x=R_{ab},y=R_{ac},z=R_{bc}$,
  $P=x+y+z$, where the subscript letters denote the ordered neighbors.
  The absolute inverse Jacobian is $xyz/P^3$ and
  $U_{\rm star}=U_{\rm triangle}/P$ by the central Schur complement.
  The transformed numerator in ordinary volume is
  $x^{a+b-1}y^{a+c-1}z^{b+c-1}P^{q-a-b-c}$.
* A parallel pair of powers $a,b$ gives the power $a+b-q$ and
  multiplier $\Gamma(q-a)\Gamma(q-b)/\Gamma(2q-a-b)$.

The [fixed-level implementation](../bulk3-star/transport.py) divides
whole groups when the perimeter exponent is negative. Here exact
division is forced for **all** words. Indeed immediately after a star,
before the parallel step, the alternative tree calculation gives the
same scalar density with denominator only $U_{\rm triangle}^{16+r}$
in ordinary volume, after integrating the same earlier shares. It has
no perimeter pole. To see this, $P$ is prime and cannot divide the
multiaffine $U_{\rm triangle}$. A quotient by $P$ would be independent
of all three side variables by comparing degrees in each variable,
so every monomial would contain exactly one of the three sides.
The exterior after deleting this star center is connected on **all**
remaining vertices, as checked on every route. A spanning tree entirely
in the exterior omits all three sides. This contradicts divisibility.
Thus all negative powers of $P$ cancel. The argument is homogeneous and
can be made before fixing the exterior scale. Since $P$ involves no
exterior variables, cancellation holds separately at each exterior
monomial. Homogeneity fixes $a+b+c$ there.

Absolute integrability before any moves follows from the larger-level
proof. It persists after change of variables and integration of shares.
For each collected nonzero numerator monomial the same strict inequalities
must hold at the smaller level. Indeed shrink any proper nonempty $A$
at a common rate, fixing an exterior scale. The lowest nonzero homogeneous
piece in those variables is nonzero on an open set of positive ratios
and exterior values. The denominator has leading degree $qh(A)$ since a
maximal forest on $A$ extends to a spanning tree. A lowest log-volume
power at or below this degree would contradict absolute integrability.
This also justifies all beta factors before the next merger. Thus the
two expansions use levels 8 and 16 for the bare integral, 9 and 17 for
the first current, and $8+r$ and $16+r$ in general.

## Exact gluing and evaluation

Let $\pi(e)$ be the zero-based `target_slot` recorded for terminal edge
$e$. The [enumeration](routes.py) checks the whole spanning-tree set
under every recorded map. For a direct map, target trees are images
of terminal trees. For a complementary map, target trees are images of
their complements. Thus the latter obeys
$U_G(R)=\prod_e R_e\,U_{\rm target}(1/R)$ in matched slots. Inversion
preserves absolute log volume. Write $\beta$ for **position** powers.

| Core | $\beta_{\pi(e)}$ | Target Schwinger powers | Sum of target Schwinger powers |
|---|---|---|---:|
| V8_1 | $\alpha_e$ | $q-\alpha_e$ | $7q$ |
| V8_2 | $q-\alpha_e$ | $\alpha_e$ | $5q$ |
| V8_3 | $\alpha_e$ | $q-\alpha_e$ | $5q$ |

With two target vertices held at zero and a unit vector, the
[position dictionary](../graphical/REPORT.md) is
$$
 I_q(G;\alpha)=
 \frac{\prod_j\Gamma(\beta_j)}{\Gamma(q)}
 \int\prod_{v\ \mathrm{free}}\frac{d^{2q}x_v}{\pi^q}
        \prod_{j=uv}|x_u-x_v|^{-2\beta_j}.
$$
The product includes a possible edge joining the two fixed vertices.
The reciprocal chart and slot permutation do not introduce an orientation
sign in this scalar integral. The function `routes.position` gives
$\beta$ and the multiplier. In contrast, [glue.target_record](glue.py)
supplies the target **Schwinger** powers and integer numerators for
routines incorporating this multiplier internally. Apply it once.

* For V8_1 the target is the complete graph on six vertices missing
  $04,05,15$. With hubs 2 and 3 the remaining path is $0,1,4,5$.
  Apply the [sequential integration](../zigzag-angular/dual.md) to the
  three successive links and the final vertex. The weight bound is
  $2+2+2+1=7$. The direct plan of [seq.py](../graphical/seq.py) uses
  the target Schwinger tuple.
* For V8_2 use the [three-link path and two triangles](../zigzag-angular/multiply.py)
  on V7_3. The [spectral sum](../zigzag-angular/spectrum.md),
  [diagonal argument](../zigzag-angular/diagonal.md) and
  [upper-weight cancellation](../zigzag-angular/higher.md) give the
  same finite bound at every integer level.
* For V8_3 use the [two paths](../zigzag-angular/paired.py) on V7_2,
  or the [sequential dual proof](../zigzag-angular/dual.md) of the
  same bound. This second duality is independent of the initial
  terminal-to-target map.

These constructions use the full strictly convergent scalar period
at each term. The resulting coefficient ring through weight seven
gives the stated rational span.

## Checks

From this directory with NetworkX and python-flint run

~~~sh
python -B routes.py | cmp - routes.json
python -B check_transport.py | cmp - transport.json
python -B glue.py | cmp - glue.json
~~~

The search tests 1,369 center sets and finds 188 eligible sets on
180 graphs. The [replay](check_transport.py) differentiates the forward
chart, the weighted terminal tree cuts and the reversed currents at two
positive rational points per graph. A separate grounded Laplacian and
the original component-major cycle minor check all 17,280 current
entries, 259,200 derivatives and 360 signed, nonzero densities.
The [gluing check](glue.json) compares the reciprocal or relabeled
log densities on all six distinct maps at levels 8, 9, 16, 17 and
tests 114,592 proper edge faces in total. These last power tuples are
strictly convergent test inputs. They are independent of the physical
numerator coefficients. Point checks test the implementations, while
the identities above prove the transfer for every positive chart point.
