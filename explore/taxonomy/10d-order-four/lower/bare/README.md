# Four inputs without jets and the period span by operator order

At zero input derivatives the [two separate colour cycles](../README.md)
give zero by the alternating rotation of the four input labels. A
single **mixed** cycle removes this cancellation. Work in the same
[bare fivefold convention](../../ward.md#orientation-and-the-normal-word)
with the defining trace pairing on $\mathfrak{gl}_N$ or
$\mathfrak{sl}_N$, $N\ge17$.

Let $E_{ij}$ be the unit with row $i$ and column $j$. In that order
take $D_0,\ldots,D_3=E_{12},E_{23},E_{34},E_{45}$ as the colours of
the four factors $\operatorname{tr}(D_jc)$. The output list starts
with $X=E_{51}$ and continues with the twelve successive units along
$6\to7\to\cdots\to17\to6$. Extract the coefficient of their odd wave
parameters in this order at the origin. An unhit input would have
zero pairing with every wave. Thus these are full matrix elements
of $Q_4$. The identity component drops out of all internal brackets,
so they apply also with the traceless inverse pairing.

For the indicated wave rows use zero-based indices of the coordinate
momenta, starting with $X$. No holomorphic derivative acts on any
input. The three numeric columns are coefficients in the order
$1,\zeta(3),\zeta(5)$ with $\zeta(s)=\sum_{k\ge1}k^{-s}$.

| Wave row | Rational | $\zeta(3)$ | $\zeta(5)$ | Sign |
|---|---:|---:|---:|:---:|
| $0,2,0,2,4,1,0,3,0,1,2,1,1$ | $13492111412201/1210532843520000000$ | $32712437/1097349120000$ | $-394973/8717829120$ | $+$ |
| $1,2,1,1,4,3,0,2,0,0,2,1,0$ | $251532776731/15371845632000000$ | $533621/12192768000$ | $-6443/96864768$ | $-$ |
| $2,2,1,0,0,1,1,3,2,0,0,1,4$ | $3216826918351/32188907520000000$ | $10863383/40642560000$ | $-30269/74511360$ | $+$ |

The determinant is
$$
 \frac{13918133}{1190225926908721653350400000000000}.
$$
The [receipt](check.json) supplies the rational inverse and the
[Euler sign tests](../../../../circuit-general/high-four/lifts/README.md#recovering-all-170-cancellations).

## A ring with at most one leaf

The [connected interaction graph](../../ward.md#orientation-and-the-normal-word)
has one cycle. Expand each cubic bracket into its two cyclic orders,
using the exterior sign of its own flag triple for each term. As in
the [three-input argument](../three/README.md#from-all-interaction-graphs-to-three-paths),
inverse-trace contractions give a defining trace around each face.
Only the two named cyclic lists contribute, one for $D_0,D_1,D_2,D_3,X$
and one for the remaining twelve waves. Orient the ring so the
twelve-wave face goes forward.

Each tree off the ring must have a spoke, since otherwise its stem
is a bridge. Its external flags form one block on the reverse face.
A vertex deepest in the tree cannot have two spokes, so its two marks
are an input and $X$. This permits only one such vertex. If it had
a parent still off the ring, the sibling branch could only be a
single input. Two adjacent interaction vertices with spokes would
give a triangle through the root, violating the minimum cycle length
six. Thus there can be just one leaf.

With no leaf the ring has seventeen vertices. Each of the four
successive distances between spokes is at least four. Start the
ring at the beginning of the unique gap of five, obtaining gaps
$(5,4,4,4)$. Place $X$ at any of the thirteen other sites. Following
the reverse face from $X$ fixes all four input labels. Choose any of
the twelve cyclic shifts of the forward list. This gives 156 cases.

With a leaf start the sixteen-vertex ring at its attachment, site zero.
Use the leaf order $D_3,X$ with multiplicity two. The other order
$X,D_0$ gives the same term because reversing the leaf triple and
rotating four input labels each supply a minus. The remaining inputs
occur as $D_2,D_1,D_0$ in forward ring order. Each rim gap next to the
leaf has length at least three and the other two at least four.
Every chain has length at most five, since deleting the chain leaves
at least three cycles on at least sixteen edges. The full possibilities
are
$$
\begin{gathered}
 (3,4,4,5),\ (3,4,5,4),\ (3,5,4,4),\ (4,4,4,4),\\
 (4,4,5,3),\ (4,5,4,3),\ (5,4,4,3).
\end{gathered}
$$
For each the [check](check.py) tests all induced branch subsets of
the wheel with the four spoke lengths $(2,1,1,1)$ and the specified
rim lengths by the [chain criterion](../../../../circuit-general/high-four/census/README.md#enumeration-and-completeness).
The twelve shifts give 84 cases before the leaf factor. The labelled
faces fix the ring orientation and the start, so no automorphism
factor remains.

## Signs and integration

Take the vertex order along the ring, followed by the leaf if present.
At a forward mark use the flags incoming, mark, outgoing. At a reverse
mark use incoming, outgoing, mark, including the branch leading to the
leaf. The leaf order is incoming, $D_3,X$. Let $\chi$ take the triples
to the internal tail-head pairs in ring order then the leaf edge if
present, followed by ordered outputs and ordered inputs. Orient spokes
to the insertion. The geometric sign is positive in the repository
cycle convention. The normal multiplier $(-1)^{21}\chi$ and the
left-derivative sign $(-1)^6$ thus give $-\chi$.

Test that deleting the chains supporting each wave coordinate leaves
a connected graph and no chain is repeated in that coordinate. Remove
the eight sites in the first two coordinates as in the
[three-input reduction](../three/README.md#exact-polynomial-reduction).
Test the induced chain inequalities in dimension three. Each row
leaves three direct cases and two leaf cases before multiplicity.
The reduced numerator in the thirteen group totals uses the last
three components of the output momenta and the balancing source at
the insertion. The sign relative to the original coefficient is fixed
by nonzero cofactor evaluations at times $2^j$ in zero-based edge
order, using the ring edges, any leaf edge, then the spokes. The
[signed subdivision identity](../../../../circuit-general/high-four/lifts/README.md#removing-four-subdivision-vertices-at-a-time)
ensures only this sign needs comparison.

Apply the [Dirichlet factors](../three/README.md#exact-polynomial-reduction)
for each group and chain. The [integer wheel formula](../wheel_word.py)
at pole nine gives respectively 1179, 72 and 1018 nonzero power
coefficients before the final histogram reduction, then 213, 40 and
209 nonzero histogram coefficients.

## Consequence for all operator orders of the bare open supercharge

For **each** fixed total holomorphic jet count, including zero, take
the rational span over all rational data of the part of $Q_4$ hitting
the specified number of ghosts. In the indicated stable ranks the
answer is

| Number hit | Exact rational span | Lower witnesses |
|---|---|---|
| 0 or 1 | $0$ | Tightness excludes an isolated insertion and a bridge |
| 2 | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | [Mixed face and three pure faces](../two/README.md), $N\ge13$ |
| 3 | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | [Three pure faces](../three/README.md), $N\ge15$ |
| 4 | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ | Mixed ring above, $N\ge17$ |
| 5 | $\mathbb Q$ | [Directed path](../../README.md#directed-colours-and-the-unique-path), $N\ge19$ |
| More than 5 | $0$ | Fewer than sixteen internal edges cannot connect seventeen vertices |

For the upper bounds use the
[original-current convergence and pole bounds](../README.md#exact-integration-and-general-bounds-for-the-operator-and-square).
Interaction trees are rational also with polynomial current marks, by
the series and parallel eliminations there. For the lower bounds the
coordinate four total derivative on the input product multiplies the
integrand of each displayed witness by one, including the directed
path with its last output the fifth coordinate covector. Expanding
its powers realizes the same span at every larger prescribed count.
This classifies the span without deciding arithmetic independence,
or specifying the value of every individual matrix element.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~
