# Changing the three external vertices

The [path argument](weight.md) allows the two fixed hubs to change
at every integration. This gives an ordinary multiple zeta bound on
**46 of the 76** simple three-connected six-loop cores. Ten cases
are nonplanar of vertex width four and also fail the
[two fixed hubs test](../../../notes/reviews/2026-12-13-source-support-weight.md).
They give new coverage even after taking the union of those earlier
tests. One of them extends to a nonplanar family at **every** loop
number from six on, with a nonzero integrated current moment at
every sufficiently large prescribed length.

## A test with three terminals

In position space in dimension $2q$ use the normalized measure
$d^{2q}x/\pi^q$ at an integrated vertex and the power
$|x-y|^{-2p}$ on an edge. Assume $q\ge2$ and the powers are
positive integers and the integral converges. Combine parallel
powers. Use three distinct terminal vertices, held fixed. Apply the
following recursion on the remaining vertices.

1. Disregard edges between terminals. If no vertices remain, stop.
   If the remaining vertices form several connected components,
   do the test on each with the same three terminals.
2. On a connected component choose a terminal with just one
   neighbor in the component. Delete that terminal and make the
   neighbor a terminal instead. Charge two units of weight.
3. A terminal with no neighbor in the component may be replaced by
   any vertex of the component, charging one unit. Recurse after each
   replacement, including splitting as in step 1.

A successful test reaches the empty set in all branches. The
three-point function is then a generalized single-valued
hyperlogarithm in the alphabet $0,1,\bar z$ with weight at most
the sum of charges, counting constant weights. Here the other two
points are normalized to zero and a unit point and $z$ is the
complex coordinate of the third as in [the path proof](weight.md#a-path-between-two-fixed-hubs).
For a period in which two vertices are fixed and $V-2$ integrated,
choose the third terminal and integrate it last. This costs one
extra unit. In particular at $V\ge3$ the period is a rational
combination of multiple zeta values of weight at most $2V-5$.

### Proof of the test

We use [Borinsky and Schnetz](https://arxiv.org/pdf/2105.05015),
Section 2.4 and the proof of Theorem 45, for the alphabet under
terminal permutations, external factors, products, a **unit**
attachment of power $q-1$ and the last residue. See Lemma 97 and
Section 25 for the unit attachment. We show how to handle every
positive power permitted by convergence for this recursion. No
assertion for unrestricted reductions of completed graphs in
Conjecture 46 is needed. The [vertex-width result of Brown](https://arxiv.org/pdf/0910.0114),
Theorem 118 and Corollary 122, already supplies the multiple zeta
alphabet in the width-three cases.

Induct on the number of integrated vertices simultaneously for all
$q$. For any given distinct external points, finiteness implies
local boundedness and finiteness for all other distinct placements.
Indeed a smooth change of coordinates equal to the identity off
a compact set can move three distinct points to any other triple
in dimension at least two. Move them one at a time along paths
avoiding the others, using auxiliary points if needed and smooth
cutoffs on translating vector fields. This gives bounded Jacobians
and bi-Lipschitz constants locally uniform in the target placement.
Apply it to all integrated coordinates. Positivity and Tonelli
therefore give the required convergence at earlier stages from an
almost everywhere assertion.

The empty case is rational. A split gives a product and adds the
bounds. On a branch with a missing terminal, place the two others
at distance one. The branch is a constant given by the last
integration of its inductively reduced three-point function.
Restoring scale multiplies by an integer power of the squared
distance, so the charge is one. Permuting any three terminal
positions replaces the argument by a fractional linear permutation
of $0,1,\infty$, up to conjugation. The normalization contributes
a rational factor, since scaling by $r$ multiplies an integral
with $m$ internal points by $r^{2qm-2\sum p}$. These operations
preserve the alphabet and cost no weight.

Suppose the terminal $x$ has one internal neighbor $y$. The
integral after stripping external powers is a convolution of
the input at $y$ with a link of power $p\le q-1$ by local
integrability. Normalize the two other terminals as hubs. Use
the [angular identity](weight.md#angular-identity) with $j=q-1-p$.
Its terms are unit convolutions in dimensions $2(q+r)$,
$0\le r\le j$, of the same axial input times monomials of degree
at most $j-r$ in the two squared hub distances. The separate
convergence estimate there applies unchanged. At infinity the
growth with the measure change is at most order $2j$ and the
additional decay is $2(j+r)$. Away from $x$ on bounded sets
the new factors are bounded. Near $x$ use local boundedness
and the locally integrable unit kernel.

For each of those convolutions apply the
[internal determinant expansion](weight.md#realizing-the-shifted-input)
to the whole graph at $y$ before any further recursion. Every
internal component touches a terminal by convergence. The
internal conductance Laplacian thus has positive determinant.
Its $r$th power is a sum of monomials with positive coefficients
and individual exponents at most $r$. They raise earlier powers
by integers without changing the graph. Positivity gives separate
convergence even with the new monomial at $y$. This monomial
changes only external factors in the input and may be kept
outside the induction. Every input therefore passes precisely
the same remaining test in its new dimension. The unit operation
costs two for each summand, proving the asserted charge.

For clarity, the [endpoint justification](weight.md#endpoint-justification-for-the-unit-edge-step)
continues to hold through these changes of terminals. At each of
$0,1,\infty$ take the local coordinate $s=z,z-1,1/z$
respectively. The local form there is a power $|s|^{2M}$,
$M$ integral, times a polynomial in $\log|s|$ with convergent
real analytic coefficients, with nonzero leading polynomial at
$s=0$. It is preserved by products. A permutation changes local
coordinates by $s\mapsto s h(s)$ or its conjugate, with $h$
analytic and nonzero at zero. Its modulus adds a real analytic
term to the logarithm and the leading polynomial stays nonzero.
Rational squared-distance powers have the same property. For a
unit convolution, formula (2) of the path proof applies to any
such positive axial input, including the inverted input, and
gives precisely the required lower exponents $2-q$ at the finite
points and upper exponents $-1$ at infinity in dimension $2q$.
For a lower positive power use the convergent chain of unit links
only to obtain local regularity, regardless of its weight count.
Interior real analyticity follows as in that proof by the local
Poisson equation for unit links. This closes the induction with
the endpoint hypotheses for every actual attachment.

## Six loops

Use the zero-based index and planar dual edge orders in the
[verified six-loop list](../../../notes/reviews/2026-12-13-source-support-weight.json).
For a scalar Schwinger term of level $q$ and exponents $\alpha_e$,
use position powers $q-\alpha_e$ on the graph, or $\alpha_e$ on its
planar dual, with the [rational gamma factors](../zigzag-angular/dual.md#dual-edges).
Both rules apply to all positive integer powers with strict
convergence. The [tree expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
and series and parallel integrations therefore give the bounds for
all purely holomorphic kernels reducing to these cores, for any
balanced rational sources and finite words of **original** currents.

| Vertices | Tested | Primal success | Dual success | Union | Beyond fixed hubs | Beyond both earlier tests |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 0 | 0 | 0 | 0 | 0 |
| 6 | 4 | 3 | 2 | 3 | 0 | 0 |
| 7 | 14 | 11 | 7 | 11 | 1 | 0 |
| 8 | 24 | 16 | 9 | 16 | 3 | 2 |
| 9 | 19 | 11 | 6 | 11 | 8 | 5 |
| 10 | 14 | 5 | 2 | 5 | 4 | 3 |
| Total | 76 | 46 | 26 | 46 | 16 | 10 |

Use the better successful bound in each row of the
[receipt](changing.json). The weights $7,9,11,13,15$ occur
$3,28,7,5,3$ times respectively. The ten additions to the
union of fixed hubs and width three are cases $35,40$ at weight
eleven, $43,44,48,55,56$ at thirteen and $65,67,72$ at fifteen.
The six other additions to the fixed-hub test all have bound
nine. Cases 22 and 24 improve from eleven to nine. The original
[physical witnesses](../../../notes/reviews/2026-12-13-source-support-weight.md#actual-physical-witnesses-at-a-common-source)
supply nonzero integrated words on every case, including the
ten new ones. Failure here gives no obstruction to other methods.

## Nonplanar examples at all loop numbers

Begin with case 35 on vertices zero through seven and use these
ordered edges, writing $ij$ for the edge from $i$ to $j$.
$$
 01,\ 02,\ 03,\ 04,\ 12,\ 15,\ 16,\ 25,\ 36,\ 37,\ 46,\ 47,\ 57 .
$$
Add $k\ge0$ independent new vertices each joined to $0,1,5$.
Optionally add the edge $05$, indicated by $b=1$ if present and
$b=0$ otherwise. The simple core now has $n=6+2k+b$ loops and
$8+k$ vertices. It stays three-connected by the three attachments
of each new vertex. The old core remains a subgraph, so it stays
nonplanar of vertex width at least four and deleting any two
vertices still leaves a cycle.

Begin at terminals $0,1,2$. Replace $2$ by $5$. Every added
vertex is now an individual branch and the optional edge is
external. In the original remaining component replace $1$ by $6$,
then $5$ by $7$. Vertices $3,4$ are separate one-vertex branches.
Each branch finishes by one replacement. Thus the bound on every
integrated word at arbitrary rational sources is
$$
                               11+2k .
$$

### A nonzero inserted period at every sufficiently large order

In two holomorphic dimensions make the following subdivisions.
For each new center $c$ add a distinct midpoint $m$ on its
branch to zero. Append the four edges in order
$(0,m),(m,c),(1,c),(5,c)$. For $b=1$ append $(0,M),(M,5)$
using one last midpoint $M$. The count is $2n+1$ edges, as
required. Use unit resistances. Give vertex $v$ of the old core
potential $(v+1,(v+1)^2)$, every center potential $(0,0)$ and
every midpoint potential $(0,1)$. Use the divergences of the
oriented potential differences as the integer sources.

In the [component-first order](../../../code/htk/CONVENTIONS.md)
take the determinant of the volume columns $C_e\otimes Y_e$,
omitting the first edge $01$. Here $C_e$ is the cycle column
and $Y_e$ the two current entries on edge $e$. Its value is
$$
                     34836480\cdot48^k(-35)^b .                 \tag{1}
$$
Indeed the base determinant is $34836480$ by integer elimination.
For example take the first four edges and $15,16,37$ as tree,
using cycles with positive chord coefficient. A cycle basis change
has determinant squared one. For each new star extend the tree by
its first two edges. Old cycle rows vanish on the new edges.
Group the new rows at the end, with no sign since the old cycle
rank is even. In the two new cycles the block on the new columns
is
$$
 \begin{pmatrix}
 -1&0&2&0\\ -1&0&0&6\\ 0&-1&4&0\\ 0&-1&0&36
 \end{pmatrix}.
$$
Its determinant is $48$. The optional final path adds a single
cycle, again after an even cycle rank. Its new columns are
$(1,0)$ and $(-6,-35)$, giving the last factor. The full rank in
(1) implies the [strict subgraph inequalities](README.md#why-a-small-support-forces-a-zero).

At arbitrary positive resistances the same minor, now a polynomial
in the currents, times the density is its square divided by the
first resistance and $U^2$ where $U$ is the cycle determinant.
The integral is strictly positive by (1) and convergence. We can
bound the order of an actual nonzero word more tightly than the
size of this square minor. Subtract the two columns on each of
the $k+b$ subdivided branches from one another, replacing one
column in each pair by the difference. Each difference is
constant by conservation at the midpoint and equality of the
cycle columns, so degree at most $2n-k-b$ suffices.

Independently, choose one fixed routing with these sources. The
variable part of the currents has form $C^{\mathsf T}A$, with
columns $a_1,a_2$ of $A$. Every variable volume column has
blocks $C_e C_e^{\mathsf T}a_i$ for $i=1,2$. These columns are
annihilated by the row $(a_2^{\mathsf T},-a_1^{\mathsf T})$,
so their determinant vanishes identically. Thus the degree in
$A$ is at most $2n-1$. The entries of $A$ are affine in the
original currents by restricting to a cotree. Together these
bounds imply a nonzero integrated word at some length at most
$$
                         \min(11+4k+2b,\ 12+3k+b).
$$
At each length at or above this displayed bound there is a
nonzero word for the same sources, by multiplying by a nonzero
source entry and using the divergence identity repeatedly.
This conclusion concerns the original integral before any
theory-specific tensor contractions.

## Replay

The [calculation](changing.py) searches every initial triple.
Each replacement in the receipt lists the old terminal, its
replacement and the next test. A list of tests denotes the
components in lexicographic order of their sorted vertices.
The empty list terminates the test. The last part of the replay
solves the actual Kirchhoff system for all sixteen examples
$6\le n\le21$ and checks (1) without using the displayed blocks.

~~~sh
python3 -B changing.py | cmp - changing.json
~~~
