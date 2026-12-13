# Classification of tetrahedral terminal contacts

Let $L$ be the even geometric loop count for a connected cubic contact
with four external half-edges, one topological and two holomorphic
directions. Suppress vertices of degree two and combine parallel edges.
Among tight graphs admitting such a reduction to $K_4$, the number
of isomorphism classes with the four external slots unlabelled is
$$
 \boxed{2L\quad\text{for every even }L\ge 4.}
$$
There are none below four loops. A labelled assignment of the four
inputs and a choice of orientation are separate from this count.
[Enumerator](classification.py) · [Directed graphs and sign checks](classification.json)

## Why every layer is forced

The original graph has $2L+2$ vertices and $3L+1$ edges. For a set
$S$ of vertices write $E(S)$ for its internal edges, $\partial S$
for its edges to the complement and $b(S)$ for its external slots.
The [tightness test](../../census/README.md) has equivalent forms
$$
 2|E(S)|\le 3|S|-4
 \quad\Longleftrightarrow\quad
 |\partial S|+b(S)\ge4,\qquad |S|\ge2.
$$
Indeed every vertex has three slots. Deleting a vertex in the first
inequality forces its internal degree to be at least two. Thus there
are precisely four bivalent vertices, each carrying one external
slot. Original loops are excluded in the contact domain and a double
edge violates the two-vertex test. **Every cut of size two with both
sides of size at least two has exactly two bivalent vertices on each
side**, by applying the second inequality on both sides.

Reverse a reduction to the tetrahedron. Each of the six edges has
become a two-terminal network formed by series and parallel composition,
with disjoint interiors. Every terminal has degree three already on
the tetrahedron, so each incident network uses one edge there. In a
composition tree combine consecutive nodes of the same type.

Each parallel node has two internal trivalent endpoints. At either
endpoint it needs at least two edges plus an adjoining series edge,
so it has precisely two branches, each using one edge there. Its
whole vertex set, including its endpoints, has boundary two and
therefore contains exactly two bivalent vertices. The same argument
applies to the interior of its enclosing tetrahedron edge. Consequently
no bivalent vertex of that edge lies outside the parallel node.
Two parallel nodes in that edge must be nested. Otherwise their
vertex sets are disjoint, since a common endpoint would have degree
at least four. They would require four bivalent vertices inside a
single tetrahedron edge.

Call a network containing parallel nodes an arm. Its near and far
leads are single edges. At each layer except the last one branch is
a single edge and the other is the next layer, again with two single
leads. At the last layer the two bivalent vertices give the unordered
path lengths $(1,3)$ or $(2,2)$. All other tetrahedron edges are
ordinary paths. Each parallel node adds one loop, so the sum of the
arm depths is $L-3$. In particular there is at least one arm and
at most two. In the two-arm case the depths $k>n\ge1$ are unequal
because their sum is odd.

## The only placement obstruction

Mark every tetrahedron edge containing a bivalent vertex, including
all arms. The marked edges cannot share one vertex. Otherwise the
other three vertices induce a triangle of trivalent vertices with
boundary three and no external slot.

Conversely assume there is no such common vertex. We check every
set $S$ by its number of tetrahedron vertices. Each block lies on
paths between its terminals. If both terminals lie on the same side
of a cut and any interior vertex is across the cut, that block costs
at least two boundary edges.

* **Zero.** It suffices to verify the induced edge bound inside each
  block separately. The interior of an arm begins at its last layer
  as a four-cycle, which satisfies the bound. Each additional layer
  adds two vertices joined by an edge and attaches them by one edge
  each to distinct old vertices. If the old subset has at least two
  vertices, including one new vertex adds at most one edge, and including
  both adds at most three. Either choice preserves the bound. With at
  most one old vertex the subset induces a forest. Ordinary interiors
  also induce forests. For a subset meeting several blocks, sum the
  bounds, allowing $3|S|-2|E(S)|=3$ for a singleton.
* **One.** The three incident blocks already cost three boundary
  edges. A violation would require exactly three and no external
  slot in $S$. Each incident block would cross at a single bridge.
  The only bridges of an arm are its two outer leads. Including
  the arm interior includes both sources. An ordinary path also
  cannot contribute an interior vertex without a source. This
  leaves a singleton.
* **Two.** Four tetrahedron edges cross, giving at least four
  original boundary edges.
* **Three.** A violation again requires exactly three boundary edges
  and no source in $S$. The blocks between the three vertices must
  lie entirely in $S$, so every marked edge touches the fourth
  vertex, contrary to the assumption.
* **Four.** The whole graph has four sources. A proper subset omits
  some interior and pays at least two boundary edges. If it contains
  at most one source, the omitted sources occupy at least two blocks,
  giving at least four boundary edges.

## Orbits and exact count

The four tetrahedron vertices are intrinsic. In any subdivision of
$K_4$ its four branch vertices lie on the same side of every two-edge
cut, since every pair is joined by three edge-disjoint paths. Each arm
and every successive inner layer is separated by such a cut. Only
two trivalent vertices remain between successive cuts and only two
at the innermost layer. Hence all four branch vertices must be the
original terminals. Such a subdivision exists by choosing one terminal
path per edge. An isomorphism must therefore permute these four
terminals and preserve the corresponding networks.

Number the terminals $0,1,2,3$. Fix the first arm on edge $03$.
In the one-arm case the remaining two sources occupy an unordered
pair of the other five edges, allowing repetition. Permuting $0,3$
and $1,2$ independently gives the following complete list. In the
two-arm case the only available second arm is on the opposite edge.

| Base index | Ordinary marked edges | Second arm | Terminal orbit size with $03$ fixed | Terminal stabilizer |
|---|---|---|---:|---:|
| 3 | $12,23$ | none | 4 | 1 |
| 4 | $02,23$ | none | 2 | 2 |
| 5 | $02,13$ | none | 2 | 2 |
| 6 | $12,12$ | none | 1 | 4 |
| 55 | none | $12$ | 1 | 4 |

Of the fifteen unordered pairs, three have both marks at terminal
zero and three have both at terminal three. The remaining nine give
exactly the first four orbits in the table. Every terminal symmetry
preserving a placement extends along its paths, reversing entire arms
when necessary. With terminals fixed the only choices are swaps of
the two equal paths at a $(2,2)$ pair. Thus multiply the last column
by two for each such pair to get the full automorphism order.
Each arm independently has two possible last pairs. The total is
$$
 4\cdot2+4\#\{(k,n):k>n\ge1,\ k+n=L-3\}
 =8+4(L-4)/2=2L.
$$
A series move leaves the loop count fixed and a parallel reduction
decreases it, so counts below the three loops of $K_4$ are impossible.

## Signed ordering of an original graph

The arguments in the [code](classification.py) are the base index,
first and second depths $k,n$ and two booleans indicating the $(2,2)$
pairs. An absent second arm has $n=0$ and its flag is false. Use
the edge order $01,02,03,12,13,23$, oriented upwards except for
$03$ reversed with one arm, or $12$ reversed with two arms. Assign
trivalent labels $4,5$ then $6,7$ and so on, near and far at each
layer from outside in, first arm before second. Assign the final four
labels to the tails in order. On a $(1,3)$ pair both are on the second
path. On a $(2,2)$ pair put the first tail on the first path.

Emit each ordinary path in traversal order. For an arm from $a$ to $d$
with first-layer vertices $b,c$ emit $a\to b,c\to d$, then the first
and second paths from $b$ to $c$, using the same rule recursively.
Use the [original resistance chart](../original.md) with the last
tetrahedron resistance fixed at one. Order the chart by the first
five resistances, the triples $(x,s,u)$ in layer order and the four
tail fractions. The absolute projective Jacobian has one factor
$R^3x/(u^2(1-u)^2)$ per layer with entering resistance $R$, and one
factor equal to the corresponding full path resistance per tail.

Select the first edge of every first parallel path, then the first
edge in each block $12,13,23$ in directed order. Their complement
is a tree, by contracting each layer back to a path. Place these
unit selector rows below the ordered incidence rows, omitting the
last vertex and using $+1$ at the start of an edge. The determinant
is the sign of the ordered current coordinates in a positive integral
cycle basis. Indeed, a fundamental basis using this tree has the
identity in the selected slots. Adding incidence rows to these
selectors removes their tree component in the orthogonal decomposition
into incidence and cycle spaces. The resulting cycle rows differ from
that fundamental basis by the inverse of its positive Gram matrix.
The determinant therefore has the required sign, and the tree minor
gives absolute value one.

Multiply this sign by the sign of the determinant whose columns are
the original resistances followed by their chart derivatives. The
[sign under each insertion](pfaffian.md#sign-of-the-labelled-chart)
gives **$+1$ on one arm and $-1$ on two arms**. The replay independently
differentiates the complete substitution over the rationals. At six
loops the vertex lists in the [earlier convention](../original.md)
are $(3,4,5,6,2,7,8,1,0,9)$ and $(2,5,6,7,8,1,0,9,3,4)$, with the
last four labels unchanged. The sign of this relabelling times the
product of edge direction signs is respectively $+1,-1$. The signed
densities are evaluated directly on both edge lists at the same
resistances and sources.

## Replay

The exact checks scan all fifty four-loop and all 4,420 six-loop graphs
in the [census](../../census/README.md). They recover indices 3–10
at four loops and 3–10, 55–58 at six loops. The independent
[four-loop kernels](../../../../../deepen/o3/higher_orders/four_loop_reduction/kernels/core03.json)
use a different order. The eight rows here match indices $5,3,7,9,6,4,8,10$
there. For every one of the 27 graph isomorphisms the replay applies
the vertex sign and edge reversals, permutes the external vectors and
compares both complete quartic polynomials. It uses the earlier
[determinant coordinates](../../../../../deepen/o3/higher_orders/four_loop_reduction/source_kernels.py)
with the first determinant normalized to one. Homogeneity recovers
all three determinant variables.

For each generated graph
through ten loops, the replay checks the automorphism order, tests all
pairs for nonisomorphism at fixed loop count and verifies tightness by
minimum cuts. For each edge force its endpoints to the source side of
a cut, joining an auxiliary sink to the four bivalent vertices by unit
edges. The minimum cut must be four. A violating set would contain an
internal edge, so the tests suffice.

| Loops | Graphs | Minimum cuts | Pairwise tests |
|---:|---:|---:|---:|
| 4 | 8 | 104 | 28 |
| 6 | 12 | 228 | 66 |
| 8 | 16 | 400 | 120 |
| 10 | 20 | 620 | 190 |

Run from this directory. The first command compares the archive. The
second prints the full directed ten-loop list.

~~~sh
python -B classification.py
python -B classification.py --loops 10
~~~
