# Every original bare six-loop contact and its full physical color

The complete six-loop contact census contains **4,420** tight cubic graphs
with fourteen original vertices and nineteen original edges. Suppressing the
four external bivalent vertices gives **66** biconnected cubic multigraph
cores on ten vertices; **39** cores admit at least one tight four-subdivision.
The complete oriented chain data and automorphism orders are in
[`graphs_10.json`](graphs_10.json).

| Original graph automorphism order | Number of graphs |
|---:|---:|
| 1 | 3,473 |
| 2 | 747 |
| 4 | 165 |
| 8 | 28 |
| 16 | 7 |
| **Total** | **4,420** |

Every original full commutator color tensor is evaluated before choosing
external matrices or momenta. **4,373** tensors are nonzero and **47** vanish
identically. The exact formal-rank coefficients in all six cyclic single-trace
words and all three double-trace words are retained in
[`six_loop_colors.json`](six_loop_colors.json). These are unintegrated graph
colors, with the original orientation sign and without the automorphism
factor. No six-loop scalar period or complete sixth-order cubic is assigned.

The paired archive
[`four_loop_quadratic_colors.json`](four_loop_quadratic_colors.json) gives
all **500** order-two-vertex placements and all **2,250** pairs of distinct
order-one vertices on the original fifty four-loop graphs. **1,595** pair
colors are nonzero. Every original scalar inverse-pairing term is retained.

## Completeness of the original graph domain

At geometric loop number six, the original contact equations give fourteen
vertices and nineteen edges. Each cubic vertex has three total slots,
including the four external inputs. A vertex of internal degree at most one
violates tightness on its thirteen-vertex complement: deleting one edge leaves
at least eighteen edges, whereas the bound on that complement is

\[
2\cdot18>3\cdot13-4.
\]

Thus the four external inputs occur on four distinct bivalent vertices; the
remaining ten vertices are trivalent. Tightness excludes two parallel
original edges by its two-vertex test. It excludes a cut vertex because the
sum of the bounds on two induced parts meeting only there is strictly smaller
than the saturated bound of the whole graph. The same argument applies to
more than two connected parts.

Suppressing the four bivalent vertices therefore gives a loopless biconnected
cubic multigraph on ten vertices. A loop would disconnect the rest upon
removing its incident vertex. Three parallel edges would form a disconnected
two-vertex component. Consequently every core has off-diagonal edge
multiplicities zero, one or two and every row sum is three. Conversely every
original graph is obtained by distributing exactly four subdivisions over
the fifteen edges of one such core and applying the original tightness test.
There are exactly

\[
\binom{15+4-1}{4}=3060
\]

labeled subdivision distributions per core, before its automorphisms and
parallel paths are identified.

[`enumerate.py`](enumerate.py) exhausts these integer row constraints. Its
only generation reduction sorts the new multiplicities among future vertices
that have identical already assigned neighbors; this is a permutation fixing
all earlier rows. Exact individualization and integer neighbor-count refinement
canonicalize the completed cores. Every unresolved cell is branched over in
full. The subsequent subdivision calculation checks all induced subsets and
retains the graph exactly when

\[
2|E(S)|\leq3|S|-4\qquad(|S|\geq2).
\]

It checks **81,142,552** such inequalities, including rejected subdivisions.
For a fixed core automorphism, the only remaining automorphism freedom
permutes parallel paths of equal length. Their factorials multiplied by the
stabilizer of the complete length assignment give the original graph
symmetry factor. The full original four-loop table, including all fifty
symmetry factors, is reproduced without importing its enumeration routine.

## Independent completeness and tightness checks

[`verify_census.py`](verify_census.py) imports none of the production
refinement, core generation or induced-subset functions.

1. A separate C++ recurrence, [`labeled_count.cpp`](labeled_count.cpp), exhausts
   **94,949,400** labeled symmetric integer degree arrays. Of these,
   **94,008,600** are connected and **77,490,000** are biconnected. It reads no
   graph archive and performs no isomorphism reduction.
2. NetworkX independently checks all sixty-six supplied cores pairwise for
   nonisomorphism and calculates every vertex automorphism group. The sum of
   ten factorial divided by these group orders is exactly **77,490,000**.
   Thus the distinct supplied cores exhaust the separate labeled enumeration.
3. Every four-subdivision distribution is reconsidered using those independent
   automorphisms. Tightness is tested by max-flow/min-cut, rather than induced
   edge enumeration. Add a sink joined with unit capacity to each original
   external vertex. For every original edge, force both its endpoints onto
   the source side and require a minimum cut of at least four. The original
   degree sum proves that cut size equals the original boundary-edge count
   plus the number of external half-edges in the subset. This is precisely
   the displayed tightness inequality. Subsets without an internal edge
   satisfy it automatically. All **152,603** min-cut comparisons agree with
   the complete generated census and all its automorphism orders.

The finished independent receipt is
[`independent_verification.json`](independent_verification.json).

## Exact physical color contraction

The original local half-edge orders and orientation sign are retained.
Each commutator expands into its two cyclic trace orders with opposite signs.
The complete bare calculation enumerates all

\[
4420\cdot2^{14}=72,417,280
\]

ribbon orientations. The cycles of the boundary permutation determine the
original external trace words; closed internal faces give powers of the
physical rank. An external singleton trace vanishes on the stated traceless
input domain. No other trace channel is omitted.

For the bare graphs every internal edge has a commutator endpoint, and

\[
\operatorname{tr}[X,Y]=0.
\]

Hence the scalar term of the defining-trace inverse pairing vanishes on each
edge separately. This justifies the full physical bare color from the ribbon
contraction, without replacing the physical pairing by an assumption.

For the sixth-order four-loop decoration with two order-one vertices, the
scalar term survives only when an edge joins those two vertices. That edge
uses both actual contractions

\[
\delta_{il}\delta_{jk}-\frac1N\delta_{ij}\delta_{kl}.
\]

The second contraction removes the corresponding half-edge transposition
from the boundary permutation and contributes its exact factor minus one
divided by the rank. Every edge with a remaining commutator endpoint still
kills its scalar term. Original tightness excludes a double edge between
the two marked vertices, so this enumerates the entire physical inverse
pairing. Changing a vertex from its commutator tensor to its anticommutator
tensor removes exactly that vertex's orientation sign. The calculation keeps
all ten squared marks and all forty-five distinct pairs separately.

A separate fundamental matrix-index union calculation checks every ribbon
orientation for one graph from each of the **39** surviving six-loop cores:
**638,976** complete color controls. It also checks all fifty bare four-loop
graphs, and the original trace-word contraction implementation reproduces
each of those complete tensors. The independent scalar-pairing controls in
the final color receipt additionally compare both full fundamental-index
connections on every adjacent pair.

[`color_verification.json`](color_verification.json) records the complete
counts and all mathematical input and output hashes.

## Reproduction

From the repository root:

```sh
python explore/five-d-cs-costello/order-six/census/enumerate.py
python explore/five-d-cs-costello/order-six/census/verify_census.py
python explore/five-d-cs-costello/order-six/census/calculate_colors.py
```

These commands rebuild temporary executables when needed, recalculate the
mathematics and compare the existing archives without modifying them. The
only dependencies beyond Python and a C++ compiler are NetworkX and the
original repository modules.

The complete sixth-order coefficient still requires the four-loop decorated
scalar periods and the bare six-loop scalar periods. The census and color
archives determine exactly which original terms remain; they do not replace
those integrations.
