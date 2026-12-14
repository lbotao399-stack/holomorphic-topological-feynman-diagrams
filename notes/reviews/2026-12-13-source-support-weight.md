# From paths to trees, and a six-loop census

The [spatial weight argument](../../explore/circuit-general/source-support/weight.md)
also works when deleting two fixed hubs leaves a **forest**. This
extension gives ordinary multiple zeta values for all convergent
positive integer scalar powers on 30 of the 76 simple
three-vertex-connected six-loop cores, including ten nonplanar
graphs of vertex width four. All ten require genuine branching.
Below the [exact replay](2026-12-13-source-support-weight.py)
also gives a common set of physical sources with nonzero current
volume for the entire 76, irrespective of the weight test.

## A forest with two fixed hubs

Work in dimension $2q$, with $q\ge2$ an integer. Fix the hubs at
zero and a unit point, use powers $\alpha_e$ on squared distances
in the denominator and measure $d^{2q}x/\pi^q$ at each integration.
Suppose the integral is convergent, all $\alpha_e$ are positive
integers, and the $m$ free vertices form a forest of $c$ nonempty
components. Then the result is a rational combination of
multiple zeta values of weight at most
$$
                            2m-c .
$$
A hub-to-hub edge contributes unity. The components are independent.
Root each tree at any free vertex. By induction for all $q$, a
subtree of $s$ vertices before integrating its root is a generalized
single-valued hyperlogarithm in the two-hub alphabet of weight
at most $2(s-1)$. The class and its weight count constants as
in the proof of [Borinsky and Schnetz, Theorem 45, Lemma 97,
Section 25](https://arxiv.org/pdf/2105.05015). We use their
unit-edge operation with the endpoint checks below.

The starting point is rational. Given a branch of size $s_i$,
attach it to the parent by integrating its root with the prescribed
connecting power. This raises the bound by at most two. At the
parent multiply the branch functions and the rational hub factors.
The shuffle product adds the weight bounds, giving
$\sum_i 2s_i=2(s-1)$. The last integration raises the bound by one
by the plane primitive in the cited proof. Products over components
give the asserted bound.

Here are the details of the attachment, including a check of the
dimension shift. Write $x,y$ for parent and child coordinates,
$R,S$ for their perpendicular lengths and $u$ for the cosine
between their perpendicular parts. Write $a=|x|^2+|y|^2-2x_0y_0$,
where the subscript denotes the coordinate along the hub axis.
Let $T_{q,j}$ integrate against the link $(a-2RSu)^{-(q-1-j)}$,
where $0\le j\le q-2$ by integrability at a generic link collision.
Factoring one copy of the denominator into the numerator and
integrating the $u$ term by parts gives
$$
 T_{q,j}f=T_{q,j-1}(a f)-2(q-j) R^2 T_{q+1,j-1}f,\qquad j\ge1.
$$
Indeed the normalized angular factor in dimension $2q$ divided by
that in $2q+2$ is $(q-1)/(S^2(1-u^2))$. The differentiation
contributes $-(2RS)^2(q-j)(1-u^2)/(2(q-1))$.
This proves the constant and sign. Boundary terms vanish for
$a>2RS$, which suffices almost everywhere. The shifted integral
uses the same axial function evaluated at the two axial coordinates.

After $r$ dimension increases in $j$ steps, the only link is of
power $q+r-1$. The multiplier in the input is a polynomial of
degree at most $j-r$ in the two squared hub distances. Every
monomial is integrable separately. At infinity its growth together
with the radial shift is at most order $2j$, covered by the
additional decay $2(j+r)$ of the link. Near a generic parent
point the unit link is integrable in its own dimension. Near
the hubs the extra factors are bounded. The preceding branch
functions are locally bounded away from the hubs by positivity
and comparison of their kernels outside a ball around the
evaluation point. Inside a smaller ball use local integrability
of the link and boundedness of the input. This argument starts
from rational hub powers, and finite products preserve the bound.

To realize the shifted input, introduce positive Schwinger
variables on all earlier edges meeting an integrated vertex
of the branch. Let $L$ be the internal Laplacian with the
branch root and both hubs held fixed. The Gaussian determinant
is $\det(L)^{-q}$. Write this as
$\det(L)^r\det(L)^{-(q+r)}$. The energy minimum depends only on
external distances and is unchanged. Cauchy–Binet expands each
factor $\det(L)$ as a positive sum of square-free monomials.
A shift by $h_e$ on an edge therefore uses the positive multiplier
$\Gamma(\alpha_e+h_e)/\Gamma(\alpha_e)$ with $0\le h_e\le r$.
This gives finitely many convergent shifted trees, by positivity.
For a subtree with just its root use the empty determinant one.
The argument applies **before** expanding any incoming child
function into individual hyperlogarithms.

At a branch point the endpoint condition needed for a unit
attachment is stable under products. The
[local expansions](../../explore/circuit-general/source-support/weight.md#endpoint-justification-for-the-unit-edge-step)
have radial powers $s$ starting at $2M$, with angular polynomials
of parity $s$ and degree at most $s-2M$. For products add the
lower bounds $2M$, multiply the polynomials and convolve the
series on a smaller disk. The initial coefficients of the
highest log degrees multiply to a nonzero polynomial, and the
bounds on coefficients remain exponential. Integrability gives
$M\ge1-q$ in the dimension of the current step. For the unit
convolution itself the normalized spherical factor
$2/\Gamma(q)$ times the Gegenbauer multiplier
$(q-1)/(q-1+\ell)$ equals
$2/((q-2)!(q-1+\ell))$, exactly the coefficient in the linked
expansion. The resulting lower bound at zero and one is $2-q$
for each of the two complex exponents. Inversion gives upper
bound $-1$ at infinity. Inverting a whole tree preserves its
links and adds integer hub powers at each vertex. These arguments
supply the endpoint conditions throughout, including when
polynomial factors at the new input change a hub power to a
negative integer. Thus no general assertion about nonunit
attachments is assumed.

## Exact scope on simple three-connected cores

For a graph with $V$ vertices and six loops the edge count is
$V+5$. Simplicity and minimum degree three give $5\le V\le10$.
For a scalar term with positive integer Schwinger powers $\alpha_e$
summing to $6q$, use the
[position convention](../../explore/circuit-general/zigzag-angular/dual.md#dual-edges).
The primal position powers are $q-\alpha_e$. On a planar dual
the powers are $\alpha_e$. In both cases the scalar prefactor
is rational, the product of the gamma factors of the position
powers divided by $\Gamma(q)$. Strict convergence makes every
position power lie between one and $q-1$. On all 34 planar
graphs the replay checks tree complementation in the indicated
dual edge order, testing 76,241 subsets altogether.

Deleting two hubs leaves a connected graph by three-connectivity.
For the forest test this means a single tree. The primal bound
is $2V-5$, and the dual bound is nine since the dual has seven
vertices. Use the smaller available bound.

| Vertices | Cores | Planar | Primal trees | Dual trees | Both | Union | Width four in union |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 6 | 4 | 2 | 3 | 2 | 2 | 3 | 1 |
| 7 | 14 | 8 | 9 | 5 | 4 | 10 | 4 |
| 8 | 24 | 11 | 10 | 6 | 3 | 13 | 5 |
| 9 | 19 | 8 | 0 | 3 | 0 | 3 | 0 |
| 10 | 14 | 5 | 0 | 1 | 0 | 1 | 0 |
| Total | 76 | 34 | 22 | 17 | 9 | 30 | 10 |

There are three bounds of seven, twenty of nine and seven of
eleven. The ten nonplanar cases require maximum tree degree at
least three in every successful deletion. For nine the best
degree is three, for one it is four. This last example is
$K_{3,4}$. The [subdivided bipartite calculation](../../explore/circuit-general/subdivided-bipartite/README.md)
gives sharper information in its sector. The $K_5$ core does
not pass this forest test and has its own
[three-period theorem](../../explore/circuit-general/k5-boundary/four_dimensions.md).

For comparison the [vertex-width method](../../explore/circuit-general/fiveloop/two-resistances/README.md#period-spaces-of-the-remaining-integrations)
uses [Brown, Theorem 118 and Corollary 122](https://arxiv.org/pdf/0910.0114).
Of the 76 cores, 26 have width three, 49 width four and one
width five. Twenty width-three examples pass the forest test.
For eighteen of those, the displayed weight bound improves the
elementary $|E|-2$ count obtained after one beta integral. On two
the counts coincide. The two criteria together cover 36 cores
for the ordinary multiple-zeta alphabet. These are sufficient
criteria. The remaining forty may admit other reductions.
No linear independence or new evaluations of entire period tables
are asserted.

### Enumeration checks

For each sorted degree list the sum of excesses above three is
$10-V$. Select the next vertex's neighbors among unprocessed
vertices. Among those with the same target degree and identical
already chosen neighbors, only the number chosen matters by
permutation symmetry. At completion remove isomorphic duplicates
and test connectivity after each pair deletion.

The [receipt](2026-12-13-source-support-weight.json) also verifies
completeness by a second labelled count before discarding graphs.
Take the largest residual degree, choose neighbors by **residual**
degree alone with the binomial multiplicities, decrement and
recurse. This counts graphs with the fixed degrees on fixed
labels. Independently each isomorphism class contributes the
product of the target degree multiplicity factorials divided by
the number of automorphisms. The totals agree for every list.
Widths are computed by recursion on edge subsets, minimizing
over the last added edge the maximum of the previous width and
the number of vertices incident to both selected and remaining
edges. Dual vertex labels are consecutive in face traversal
order, with dual edges in primal order. A missing witness in
either column of the receipt concerns only that test.

## Actual physical witnesses at a common source

Every admissible purely holomorphic kernel at rational balanced
sources with a scalar reduction to any of the thirty cores obeys
the corresponding weight bound, at arbitrary insertion order.
Indeed the [original tree expansion](../../explore/circuit-general/twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
first supplies individually convergent scalar terms. Positive
integer powers and convergence persist through series and
parallel integration by the beta identities, including when
the inserted currents lie on removed edges. This also applies
to higher-loop graphs admitting those reductions.

To check that physical realizations exist, the replay goes beyond
the thirty and constructs one subdivision of each of the 76
cores in three holomorphic dimensions, and of all 43 cores with
at most thirteen edges in two. Every edge is split at most once.
The split subset is listed in zero-based sorted edge order.
Orient each edge from smaller to larger vertex and split it in
that orientation, placing the midpoint next in vertex order.
The two segments replace the edge in order. At dimension $H$
there are $6H+1$ edges and $6H-4$ vertices. Use the same integer
source frame in every graph at that dimension, with row
$$
 \big(1,(v+1)^2,\ldots,(v+1)^{2(H-1)}\big)
$$
at each vertex $v$ except the last, whose source is minus the sum.
At resistances $1,2,\ldots,6H+1$ every original signed density
is nonzero. Full rank implies the
[strict subgraph inequalities](../../explore/circuit-general/source-support/README.md#why-a-small-support-forces-a-zero).

A nonzero density alone would allow cancellation in the bare
integral. To obtain an actual nonzero period, take as a polynomial
insertion the determinant of the volume columns $C_e\otimes Y_e$
omitting the first edge, in the [kernel convention](../../code/htk/CONVENTIONS.md).
Multiplying by the original density gives the square of that
determinant divided by the first resistance and $U^H$.
This is integrable by the current bounds and positive on an
open set. At least one original word of degree $6H$ therefore
has nonzero integral. Multiplication by a nonzero source at a
vertex and use of the divergence equation shows the same at each
higher degree.

The simultaneous construction continues to all $H>3$. Start
from the three-dimensional frames, split the six edges of any
cotree once each, and put one new source component equal to
one at each new midpoint and minus six at the original balancing
vertex. Extend earlier source rows by zeros in the new direction
at all other old vertices, and put zero in all old directions
at new vertices. Label the new vertices consecutively after the
old ones. Route the new component by minus one on each first
half of a split edge, followed by fixed tree flows to the
balancing vertex. The latter are independent of the split
fractions. Hence the added chord derivatives have the same
absolute determinant $\prod_j R_j/U$ as in the
[cotree calculation](../../explore/circuit-general/source-support/README.md#adding-further-source-components),
where $R_j$ are the split edge totals. Inductively the frame
is common to all 76 graphs and the nonzero-density witness
persists. The period conclusion by the squared determinant
again applies.

Run from this directory with Python, python-flint and NetworkX.

~~~sh
python3 -B 2026-12-13-source-support-weight.py | cmp - 2026-12-13-source-support-weight.json
~~~
