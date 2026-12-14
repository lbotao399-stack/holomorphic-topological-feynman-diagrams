# Independent check of the four-loop square on one ghost

For the [two disjoint triples](../../explore/taxonomy/10d-order-four/lower/single/README.md)
I obtain the signed scalar
$$
 -\frac{319793767}{5431878144000}
 +\frac{4073}{83825280}\zeta(3)
 <-\frac{1439003}{4938071040000}.
$$
The bound uses five terms and the integral from five to infinity.
The coefficient of $\zeta(5)$ cancels in this family. The [replay](2026-12-13-lower-single.py)
uses dual spanning trees, a different choice of simplex variables and
direct grounded tests on 96 original lifts. The [receipt](2026-12-13-lower-single.json)
records the 32 contributing parents, 1,435,696 scalar terms and the signed totals.

## Operator and matrix labels

Only $Q_4 Q_0$ survives on one letter because a single positive-loop spoke
would be a bridge. The two bindings at $Q_0$ have equal value by antisymmetry
and the exterior sign of exchanging its letters. Their factor two cancels
the classical divisor. With the test colour last, removing the heads before
the tails contributes $(-1)^{21}$ relative to the ordered pair sign. This
cancels the minus of $Q_0$. All placements of the marked colour must be
counted. Dividing by the unrooted stabilizer counts each with the reciprocal
of its marked stabilizer. The same argument applies when one forgets the
eight distinguished subdivisions and then replaces them.

Replacing the three $H_i$ by diagonal matrix units is valid term by term
in the Lie tensor since the central summand commutes with everything.
At least five traces are needed by the disjoint supports. A spanning tree
joins the traces into a single word, and four remaining pairings allow
at most five words. Every occupied word therefore has one entire block.
Within a triple, switching its two retained labels reverses the exterior
sign and preserves the three-coordinate cofactor, which has four cycles.
This gives exactly the commutator of the two labels. At rank seven each
of the two choices in the source note gives
$\operatorname{tr}(E_{ij}[E_{ji},E_{ii}-E_{jj}])=2$.
The leading multiplier is thus four on the two traceless two-by-two
blocks. This argument applies without further rank factors at all $N\ge7$.

The change of basis from the five coordinate covectors contributes the
fourth power of the determinant. Singularity is allowed by polynomiality.
For a derivative on the input letter, the Leibniz sum over the two
currents entering it equals the total output momentum $-r_4$. Distribution
over both currents independently for every derivative therefore gives the
product claimed in the source, including the power $4^k$ for the unit test.
No claim follows for other colour patterns or smaller ranks.

## A dual tree calculation

Starting from the trivalent skeletons I distributed four further sites
over the nine chains by stars and bars. The proper induced subgraph
bounds and the stabilizers leave 50 parents. Graph isomorphisms directly
recover every divisor. For each parent the permutation of all thirty
flags was computed for each of $2^{10}$ cyclic choices. Keeping five
words with retained counts $0,0,0,2,2$ gives 356 choices after ordering
the two triples.

For such an embedding write the faces in order $0,1,2,B,C$. Every
four-edge complement of a spanning tree is a tree on the five dual
vertices. To insert the first four letters, the chosen four segments
must be such a tree, since their cycle vectors must be independent.
Each face other than $C$ supplies one letter. This is a bijection
between the four edges and the nonroot faces assigning to each face
an incident edge. It is unique by successively removing leaves, and
assigns to the face its edge toward the root. The other group uses
root $B$. Consequently the special letters occupy the first and last
edges of the dual path from $B$ to $C$ in the respective trees.

Use the oriented face rows $0,1,2,B$ as cycle basis. Each selected column,
multiplied by the local insertion sign, is the face of its letter minus
the next face toward the root, omitting the root coordinate. The
resulting determinant is one by triangularization from the leaves,
permuting rows and columns together. For the other root use rows
$0,1,2,C$. The change between these bases has determinant minus one
because the five face rows sum to zero. Thus the product of the two
signed minors is always minus one. A common change to the grounded
cycle basis leaves this product unchanged.

For each root sum the products of its tree lengths with the sign of
the order of the two retained sites after its special letter. Multiply
the two sums and include the remaining factors

- the original ten-vertex pair sign and the ten local cyclic signs,
- the permutation of the four retained labels in the two reference orders,
- $-2\cdot3!$ from the two determinants, the two possible orders of the
  triple faces and the simultaneous assignment of the three remaining words.

Two insertions sharing a segment have both orders available with equal
weight. The two ordered simplices give its squared length. The code
does not use either production colour determinant.

## Original signs and integration

For each contributing parent the replay constructs three full lifts,
including two coincident cotrees. For both the thirteen- and
twenty-one-edge graphs it solves the grounded conductance system with
a tree selected in reverse edge order. It computes the cofactor omitting
the last edge and checks the full signed ratio directly, using the
complete list of flags and directed insertions. All 96 nonzero tests
give the predicted minus sign before the common exterior permutation.

The polynomial step reuses the repository's current minor, checked
against grounded solves. The last piece of each chain is its total
minus the earlier pieces. Both the dual tree polynomial and the current
minor are expanded in these same variables. For a chain of length $l$
turn the first $l-1$ pieces into fractions of the total. If their
combined exponents in the two factors are $a_1,\ldots,a_{l-1}$, the
unit simplex contributes
$$
 \frac{\prod_j a_j!}{(l-1+\sum_j a_j)!}
$$
in addition to the total powers and the Jacobian of degree $l-1$.
This gives a degree-27 polynomial at pole nine on nine totals.
For prism terms I matched all six-vertex relabellings directly against
the archived scalar table. For the other terms I used the existing
tetrahedron and series-parallel scalar routines. The replay checks all
fifty signed rows against the production answers. It shares the scalar
period identities with the production calculation.

~~~sh
python -B 2026-12-13-lower-single.py | cmp - 2026-12-13-lower-single.json
~~~
