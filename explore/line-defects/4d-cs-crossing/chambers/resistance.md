# Six resistance integrals for the fourth-order Wilson connection

Take the [two power-dependent coefficients](gaussian.md#the-two-power-dependent-terms)
$b,d$ of the linear connection on a symmetric power, with tests of
degrees one and three. The 35 nonpath shapes give **six** projective
graphs after integrating the two test positions. One triangle has
a [closed value](bridge.md). A further beta integral leaves at most
seven variables on any remaining graph.

## Formula

In the following table $ij$ denotes an edge with endpoints $i,j$.
The two edges beginning with 0 are the pair whose ordering sign
occurs at four slots. Those beginning with 1 are the other Wilson
attachments. **Every attachment starts as a distinct leaf**.
Use the edge resistances as variables in the indicated order.

| Graph | Edges | Contributions | $b$ terms | $d$ terms |
|---|---|---:|---:|---:|
| 0 | 02 02 13 14 25 34 35 45 | 1 | 0 | 0 |
| 1 | 02 03 12 14 25 34 35 45 | 4 | 73 | 153 |
| 2 | 02 03 14 14 23 25 35 45 | 1 | 48 | 0 |
| 3 | 02 03 14 15 23 24 35 45 | 22 | 3,365 | 535 |
| 4 | 02 03 14 15 24 25 34 35 | 12 | 0 | 823 |
| 5 | 12 13 14 23 25 36 45 46 56 | 19 | 14,820 | 2,330 |
| 6 | 12 13 14 25 26 35 36 45 46 | 6 | 0 | 3,972 |

Write $\int_{\rm pr}$ for integration over positive resistances
with one fixed to one, using ordinary Lebesgue measure on the rest.
Let $X$ be the cycle determinant with every attachment a separate
leaf, $H$ the determinant after identifying just the two leaves
labelled 0, and $Y$ the determinant after identifying all leaves.
Thus $H=X$ at three slots. For each channel let $P$ denote its
integer numerator constructed below. Its pole parameter $q$ is 7,
except that $q=9$ for the $b$ channel on graphs 3 and 5. Put
$$
  J_j(P)=\frac1{2359296\pi^3}
          \int_{\rm pr}\frac{P}{X\sqrt H\,Y^{q/2}}
$$
on graph $j$ in its channel. The complete equations are
$$
 \boxed{\begin{aligned}
 b &=\frac1{5760}+\frac{431}{829440\pi^2}
       +\frac{3-2\zeta(3)}{23040\pi^2}
       +\sum_{j\in\{1,3,5\}}J_j(P_b),\\
 d &=\sum_{j\in\{1,3,4,5,6\}}J_j(P_d).
 \end{aligned}}
$$
Here $\zeta(3)=\sum_{n\ge1}n^{-3}$. The first two summands
in $b$ are the integrated chain. The third comes from graph 2.
The [evaluation on graph 1](triangle.md) further reduces the
first line to two remaining integrals on graphs 3 and 5.
For the second line, [graph 4](square-opposite/README.md) reduces
after multiplication by the cube of pi to level-four words of
weight at most six. The [reverse integration](../../../../notes/reviews/2026-12-13-square-opposite.md)
checks the transverse coefficients.
The [adjacent square](square-adjacent/README.md) admits a weight-six
bound on both channels with algebraic letters. The [independent calculation](../../../../notes/reviews/2026-12-13-square-adjacent.md)
checks 48 coefficients in the two pole orders.
The [prism](prism/README.md) gives level twenty-four through
weight seven for both numerators after multiplication by the cube
of pi. A [reversed calculation](../../../../notes/reviews/2026-12-13-prism-wilson.md)
checks the sixteen rational coefficients.
The [bipartite graph](bipartite/README.md) gives level four
through weight seven with the same scaling. An [independent calculation](../../../../notes/reviews/2026-12-13-bipartite-wilson.md)
checks the radial and folded primitives. Thus the two displayed
equations above have finite multiple-polylogarithm formulas with
algebraic arguments after multiplication by the cube of pi.
The angular reductions retain factored expressions for the words.
[Arbitrary pole powers](arbitrary-poles/README.md) on these seven
cores admit bounds uniform in all three shifts. The [separate
sector calculation](../../../../notes/reviews/2026-12-13-wilson-sectors.md)
verifies the examples and the integral on graph 0.
The [scalar triangle](triangle_scalar.md) leaves just
$$
 d=\frac{87-22\pi^2-384\zeta(3)}{552960\pi^2}
    +J_3(P_d)+J_4(P_d)+J_5(P_d)+J_6(P_d).
$$
All nonzero coefficients on graph 1 are positive in $P_b$ and
negative in $P_d$, so these strict signs persist after integration.
On graphs 3 through 6 both signs of polynomial coefficients occur
in each nonzero numerator.

## Cycle variables

Use the [fixed-heat formula](gaussian.md#2-the-exact-gaussian-formula)
and its incidence and orientation conventions. Replace each
conductance $t_i$ by $1/\alpha_i$ and let $D$ be the diagonal
matrix of these resistances $\alpha_i$. For any of the connected
graphs take a matrix $R$ with columns an integral
cycle basis in edge coordinates. For example, insert edges in order,
adding a cycle along an earlier path each time the endpoints are
already connected. Elimination in reverse edge order gives integral
coordinates uniquely. Define
$$
  Q=R^{\mathsf T}D R,\qquad U=\det Q,\qquad
  K=-R\operatorname{adj}(Q)R^{\mathsf T}.
$$
The cycle determinant $U$ sums products of resistances off spanning
trees, by complementary incidence minors. Thus the corresponding
grounded conductance determinant is $U/\prod_i\alpha_i$.
With an oriented path current $p$ carrying a unit source to its
sink, the electrical current is
$$
                       I=p+KDp/U.
$$
It has the same divergence as $p$ and $R^{\mathsf T}D I=0$,
which proves uniqueness and path independence. The voltage
drop on edge $i$ equals $\alpha_i I_i$.

For the real Gaussian the covariance of edge differences is
$(D+D K D/U)/2$. Indeed with grounded incidence $B$ having
one row per edge, $B(B^{\mathsf T}D^{-1}B)^{-1}B^{\mathsf T}$
and $D+D K D/U$ have identical actions on $D^{-1}B$ and $R$.
Only distinct edges are paired. After taking out a resistance
per edge the covariance is therefore $K_{ij}/(2U)$ in every
pairing. For the complex variables a test gives the current
from its vertex to ground after the same extraction. For a pair
of Wilson slots $i,j$ take the path $p$ from $j$ to $i$
in the longitudinal graph. The variance of $x_j-x_i$
is $p^{\mathsf T}D I/2=H/(2X)$, by adjoining $p$ as a new
cycle and taking the Schur complement. Thus the moment
against its sign contributes the longitudinal current times
$\sqrt{X/(\pi H)}$ after resistance extraction.

On a fixed-edge section the measure contributes
$\prod_i\alpha_i^{-2}$. The conductance product and the two
Gaussian determinants give $\prod_i\alpha_i/\sqrt{X Y^3}$.
Every edge except the reference carries one numerator difference.
Only the reciprocal resistance of the reference survives.
Choose that reference away from both tests, possible on all these
graphs. Changing the slot order for this choice also changes the
flag sign and the determinant columns, whose permutation signs cancel.

## Removing both tests

Each test is an interior vertex of degree two on the propagator
graph. The tests are nonadjacent by the original exclusions.
Replace each resistance pair by its sum and a splitting fraction
in $(0,1)$. The Jacobian at each test is the sum. The cycle
determinants do not depend on either fraction. We show that the
remaining integrand is constant in the first fraction and at
most quadratic in the second.

Write the exterior groups as $W,B,C$ as in the fixed-heat formula.
Before averaging, use formal real circulations for the transverse
displacement after resistance extraction, and for the longitudinal
one at three slots. Their covariances are the $K/(2U)$ above.
These moments can be defined by multiplying real Gaussian vectors
by the imaginary unit. At four slots use the longitudinal current
for the single $W$ entry. Write $I$ temporarily for the sum of the
two complex test currents with indeterminate coefficients.

Up to a fixed overall sign the exterior sum is a determinant with
one row per nonreference edge and three column blocks. The row at
edge $i$ contains

* the longitudinal cycle row times its longitudinal circulation
  or current,
* the transverse cycle row times $I_i$,
* the transverse cycle row times its transverse circulation.

Indeed the incidence determinants on the three axes omit respectively
$W,C,B$. Their complementary minors are cycle minors. The signs
from complementing row indices have constant product because each
nonreference edge is omitted once. Exchanging adjacent distinct
groups changes the sign of grouping by axes, since precisely one
axis is common. This is the row partition sign in the block
description. The program retains the original signed determinants
throughout, so the overall sign in this description is immaterial.

The two rows along a split edge have identical circulation blocks.
Reversing an edge reverses both the cycle row and its current.
Subtract the second row from the first. Only the middle block
remains, with coefficient equal to the jump of the current, the
test variable times the sign of the first edge at that test.
Hence the first edge of each pair must occur in $B$. Its partner
cannot then occur in $B$ by dependence of the cycle rows.

The two jumps exhaust the first test and one copy of the second.
On other edges a unit source at the latter test gives the affine
interpolation of the currents from the two ends of the merged
edge, by solving the two-resistance equation at the test. Write
$A_i,B_i$ for the numerators of those two currents with common
denominator $Y$. For the two remaining spectral edges $i,j$ the
integrated numerator is
$$
  2(A_i A_j+B_i B_j)+A_i B_j+B_i A_j .
$$
Indeed the integrals of the squared interpolation weights are
$1/3$ and that of the cross weight is $1/6$. The complex
contraction supplies $1!3!$.

## Exact numerator construction

Here are the remaining instructions to generate every coefficient
of $P$. They are implemented by [the replay](resistance.py).
Use the shape indices and signed weights from
[the color table](gaussian.json), with the orbit factors in
[the power formula](gaussian.md#the-two-power-dependent-terms).

1. For each determinant term satisfying the two jump conditions
   multiply its signed determinant, jump signs, the two resistance
   sums and the interpolated numerator above. Multiply by the sum
   of the three pairings of the four $C$ edges, with each pairing
   using entries of the transverse $K$.
2. For three slots multiply by the longitudinal $K$ entry for
   the two $W$ edges. For four slots multiply by the entry of
   $X I$ at the single $W$ edge for the signed path. Sum all
   terms and divide by the reference resistance. This gives a
   polynomial of degree 16 whenever nonzero.
3. Multiply by the shape's signed color weight, including the
   factor $1/24$ and the inverse symmetry order, and by
   $-\epsilon/2^{v+1+\mathbf1_{\{l=3\}}}$ for $v$ original bulk
   vertices and $l$ slots. Here $\epsilon$ is the original flag
   sign. This power of two includes both real transverse pairings
   and the longitudinal pairing when present. The common
   denominator so far is $\pi^3 X\sqrt H\,Y^{11/2}$, with
   $3/2+2+2=11/2$ from the transverse measure and contractions.
4. Relabel to the least edge list in the table, averaging over
   all such maps, including permutations of parallel edges.
   Equivalently change integration variables by each of these
   permutations and average the answers. Sum with common
   denominator multiplier $2359296$. Divide the resulting
   integer numerator by $Y^{(11-q)/2}$ to get $P$.

The polynomial divisions are exact identities, checked by integer
arithmetic. Division by one $Y$ already works on every individual
signed shape before averaging. The additional factor on the entire
$d$ channel and on the two surviving triangles in $b$ is checked
after averaging. Each of the 65 contributions is also compared
directly with its original Gaussian calculation at a positive
resistance assignment. The first splitting fraction is varied
and the second uses the three nodes $1/4,1/2,3/4$ with weights
$2/3,-1/3,2/3$, exact for quadratics.

## Convergence and another integration

For a proper nonempty edge subset $S$, write $\nu_S$ for the
least total exponent on $S$ among the nonzero monomials of a
polynomial. For every nonzero numerator the replay checks
$$
 \min_S\{2|S|+2\nu_S(P)-2\nu_S(X)-\nu_S(H)-q\nu_S(Y)\}=1 .
$$
It follows that each monomial separately is absolutely integrable.
In a sector ordered by decreasing resistance with the largest
fixed to one, use successive ratios. Each small suffix $S$ gives
a radial power with its measure exponent plus one at least $1/2$.
For each denominator one monomial attains all suffix minima
simultaneously by the greedy basis algorithm on complementary
tree bases. This bounds the integral by a product of convergent
power integrals. The finite permutations before combining terms
are justified by the [joint bound](links.md#joint-decay-estimate)
on the original graphs.

In particular choose any resistance $u$ on an edge labelled
$1j$. Both $X,H$ are independent of it. Put $Y=Y_0+uY_1$.
Both coefficients are positive on positive remaining variables.
For each power $u^k$ in the numerator one has $k+1<q/2$. Hence
$$
 \int_0^\infty \frac{u^k\,du}{Y^{q/2}}
    =\frac{k!\,Y_0^{k+1-q/2}}{Y_1^{k+1}
                         \prod_{a=1}^{k+1}(q/2-a)} .
$$
This gives the claimed dimension bound without introducing
any further transcendental functions.

## Reproduction

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B resistance.py | cmp - resistance.json
python3 -B bridge.py | cmp - bridge.json
~~~

The generator **cores()** returns the full integer polynomials.
The [receipt](resistance.json) stores their monomial counts,
values at all ones and hashes of sorted pairs of exponent
tuples and integer coefficients, serialized as compact JSON.
An [independent spanning-tree computation](../../../../notes/reviews/2026-12-13-resistance.md)
reconstructs every numerator with a different reference rule.
