# Two inputs realize the full four-loop period span

Consider the open fivefold supercharge in the
[bare convention](../../ward.md#orientation-and-the-normal-word) with
the defining trace pairing of $\mathfrak{gl}_N$ or $\mathfrak{sl}_N$.
For every $N\ge13$ and every fixed total number of holomorphic input
derivatives, **including zero**, the complete two-input matrix
elements of $Q_4$ on rational data span
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$
Here $\zeta(s)=\sum_{k\ge1}k^{-s}$. The
[integer-pole theorem](../../../../circuit-general/k5-boundary/four_dimensions.md#the-four-loop-cores-and-sharpness)
and the [current insertion bound](../README.md#exact-integration-and-general-bounds-for-the-operator-and-square)
give containment. We exhibit the reverse containment by an invertible
rational matrix, without assuming any linear independence of periods.

## One mixed trace

A face carrying only two input colours would give a symmetric trace.
The interchange of inputs with no jets would then cancel it in the
exterior sum. Use a mixed face with one output as well. For the
matrix unit $E_{ij}$ in row $i$, column $j$, act on
$\operatorname{tr}(D_0c)\operatorname{tr}(D_1c)$ where
$$
 D_0=E_{12},\qquad D_1=E_{23}.
$$
Take eleven ordered output waves $S_0,\ldots,S_{10}$. Write
$X=S_0=E_{31}$, let $S_1,\ldots,S_8$ be the consecutive units of
$4\to5\to\cdots\to11\to4$, and take
$S_9=E_{12,12}$, $S_{10}=E_{13,13}$. In the traceless theory subtract
$I/N$ from each diagonal unit. Every cubic bracket annihilates the
central line so one can compute using the full matrix inverse pairing
and the original units. An unhit input pairs to zero with every
output, also after differentiation. This tests the full operator.

At the origin read the coefficient of the eleven odd wave parameters
in the displayed order. A wave of label $a$ carries momentum the
$a$th coordinate covector, indexed from zero. The three columns are
coefficients in the order $1,\zeta(3),\zeta(5)$ for undifferentiated
inputs.

| Wave row | Rational | $\zeta(3)$ | $\zeta(5)$ | Sign |
|---|---:|---:|---:|:---:|
| $2,0,0,0,0,1,1,3,1,1,4$ | $40403833/69528040243200000$ | $-647/1341204480000$ | $0$ | $+$ |
| $0,0,0,0,1,1,1,2,3,1,4$ | $-1503121191732409/9490577493196800000$ | $-22334510690599/52725430517760000$ | $19242931/29889699840$ | $-$ |
| $0,0,0,1,1,1,1,2,3,0,4$ | $-49313308949921/1807729046323200000$ | $-549554124827/7532204359680000$ | $23200679/209227898880$ | $-$ |

The determinant is
$$
 \frac{567373919129459681}{415047449799353808462106507345920000000000}.
$$
The [receipt](check.json) includes its inverse matrix and the
[rational sign checks](../../../../circuit-general/high-four/lifts/README.md#recovering-all-170-cancellations).
Taking the total derivative on the input product in coordinate four
multiplies the integrand by the sum of the two original spoke currents
in that coordinate. By conservation this is one. Repeating and expanding
by Leibniz preserves the rational span at each higher derivative count.

## Exhausting the ribbons

Among the [53,260 rooted two-spoke classes](../../../../circuit-general/high-four/census/README.md#insertion-data)
every interaction graph has seventeen vertices and nineteen internal
edges. Removing the insertion leaves a connected graph of cycle rank
three. The [sparsity test](../../ward.md#orientation-and-the-normal-word)
forbids parallel edges, cut vertices and bridges in the augmented graph.
For a cut vertex or bridge, the two sides would already require more
than twenty-one edges in total.

Expand the two cyclic orders of $\operatorname{tr}(A[B,C])$ at each
vertex. Reversing a triple flips its tensor sign and its exterior
permutation sign, so assign the positive trace to each term and take
the exterior permutation in its own cyclic order. Inverse-trace
contractions identify the two index lines in opposite directions.
Each face gives the trace of the marks encountered in order.
The matrix units require four distinct occupied faces, with cyclic
lists $(D_0,D_1,X)$, $(S_1,\ldots,S_8)$, $(S_9)$ and $(S_{10})$.
Indeed a directed circuit on any of these disjoint supports requires
all its units. The number of faces is $4-2g$ by Euler characteristic
for the capped oriented surface of genus $g$. Thus every term is
planar, all faces are occupied and their product of traces equals one.

Prune any trees attached to the interaction cycles. Every attached
tree must contain a spoke, or the attachment is a bridge. It cannot
contain both spokes, for the same reason on the other side. All its
external flags occur consecutively in one face, as a tree has a
single boundary circuit returning to its attachment. Consequently
that tree can carry only one input and $X$. A trivalent tree with one
stem has two other external flags precisely when it has one vertex.
There is at most one such tree. Thus there are two cases.

* Both input sites carry direct spokes.
* At one input site the spoke is extended through a leaf bearing $X$.
  The two allowed leaf orders $D_1 X$ and $X D_0$ agree after summing
  with the respective other input. Exchanging the inputs and reversing
  the leaf triple give two minus signs. Both have identical currents
  for the undifferentiated matrix element. Use $D_1 X$ with factor two.

Suppress bivalent vertices of the pruned graph. Its four cubic
vertices have six edges. With no loop it is the tetrahedron or a
four-cycle with opposite sides doubled. A double edge forces one
remaining incidence at each end, going to different other vertices,
which must themselves have a double edge. With one loop, its stem
meets a triangle doubled on the opposite side. More than one loop is
impossible. Each loop would need a spoke on its path to prevent a
bridge, so three loops are excluded. With two loops the remaining
two vertices have a doubled edge between them. These give three
vertex-disjoint cycles of length at least six, exceeding seventeen
interaction vertices.

The [enumerator](check.py) takes both cyclic orientations at each of
the four cubic vertices, walks faces by crossing an edge then turning
to the next half-edge, retains four faces and assigns the four names
in all orders. Starting at any directed half-edge, successively visit
its paired half-edge and cyclic successor, appending a new one only
on first encounter. Connectivity visits all twelve. The list of the
paired index, successor index and face name in this order determines
the entire rooted map. Minimize this list over starts. Equal minima
identify isomorphic maps. The number of minimizing starts is the
automorphism order because the starting half-edge determines any
isomorphism. This order is one in every retained case. Consequently
the enumeration incorporates the labelled graph automorphism divisor.

## Sites, signs and reduction

Place the two input sites on paths incident to the mixed face. This
splits the six paths into eight. Join the two sites by a ninth chain
through the insertion. Let $\epsilon$ be zero for direct spokes and
one in the leaf case. The ninth chain has $1+\epsilon$ interior
vertices; the other eight contain $11-\epsilon$ outputs. Each
interior count $w_e$ is at most four, since deleting its whole chain
keeps at least three cycles and hence at least sixteen edges. An
unsplit loop at one vertex would violate the cut-vertex test. For
every subset of $v\ge2$ of the six branch vertices containing $m$
complete skeleton edges $I$, test
$$
 \sum_{e\in I}w_e\ \ge\ 4m-5v+6 .
$$
This is the [induced sparsity condition](../../../../circuit-general/high-four/census/README.md#enumeration-and-completeness)
after counting full chains. Partial chains add no cycles. Assign
each marked position to a side of its path so that the four face
capacities after pruning are $3-\epsilon,8,1,1$, including the two
input sites on the first face. In the direct case $D_0$ follows $X$
on that face. In the leaf case choose which site carries the leaf.
Take all eight cyclic shifts on the long face. This gives the following
complete counts with each pair of leaf orders counted once.

| Interaction core | Named maps | Direct | One leaf |
|---|---:|---:|---:|
| Tetrahedron | 2 | 232384 | 69280 |
| Doubled sides | 6 | 220400 | 65952 |
| Single loop | 24 | 0 | 0 |

Orient all paths in the listed core edge directions, any leaf edge
outwards, and both spokes toward the root. Order the four branch
vertices first, then the two sites in path order, then the ordinary
output positions in path order and finally the leaf if present.
Use the chosen branch cyclic triples. A site on the forward side
has flags incoming, external, outgoing, where external includes the
edge leading to the leaf if present. Swap the last two for the
reverse side. The leaf order is incoming, $D_1$, $X$. The sign $\chi$
takes these seventeen triples to the nineteen internal tail-head pairs
then the eleven output labels and two input labels. The geometric
sign $(-1)^4$ is positive in the
[positive cycle convention](../../../../../code/htk/CONVENTIONS.md).
The normal multiplier $(-1)^{21}\chi$ and left-derivative sign $-1$
leave $\chi$.

Each of the first two coordinates occurs four times. Subtracting
adjacent voltage columns across their positions gives, in each
coordinate block, the four corresponding cycle columns. These are
independent exactly when deleting their four distinct chains leaves
a spanning tree. In that case each determinant has absolute value
one by integrality of the fundamental cycles of that tree. Merge
the times across all eight such positions. By the
[signed subdivision identity](../../../../circuit-general/high-four/lifts/README.md#removing-four-subdivision-vertices-at-a-time)
the numerator reduces up to sign to the dimension-three numerator
on thirteen edges. Its only sources are three distinct unit vectors
and their negative sum at the root. Permuting these four positions
is a unimodular change in source coordinates and has multiplier
$(\pm1)^4=1$. The reduced polynomial thus depends only on the
ordered skeleton and reduced chain lengths, up to an orientation
sign. The same induced sparsity test now reads
$\sum_{e\in I}w_e\ge2m-3v+4$ with the reduced interior counts.
To fix the remaining sign, the replay evaluates both the original
oriented cofactor and the reduced polynomial at matching positive
times and requires an exact nonzero ratio in $\{1,-1\}$.

| Row | Both tree tests | Reduced sparsity | Reduced polynomials | Signed groups left |
|---|---:|---:|---:|---:|
| 1 | 474 | 373 | 34 | 156 |
| 2 | 992 | 746 | 39 | 499 |
| 3 | 1128 | 859 | 39 | 565 |

Group terms having the same reduced polynomial and the same ordered
list of group sizes $g_i$ in original times, with signs and leaf
multiplicities. For each monomial of exponents $b_i$ the skeleton
powers are $\alpha_e=\sum_{i\text{ on }e}(g_i+b_i)$. Apply the
[ordinary period](../../../../circuit-general/assembly/periods.py) at
pole nine, powers $\alpha$, with Dirichlet multiplier
$$
 \frac{\prod_i (g_i+b_i-1)!/(g_i-1)!}{\prod_e(\alpha_e-1)!}.
$$
The density retains its original pole even though the numerator is
computed in three dimensions. The [receipt](check.json) gives the
separate skeleton sums.

From this directory reproduce with

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~
