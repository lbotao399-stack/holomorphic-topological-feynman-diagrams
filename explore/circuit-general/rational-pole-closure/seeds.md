# Initial constants for genuine graph powers

The [initialized equation](initial.md) admits a choice with
particularly simple constants at **every** loop number. Use a
regular unimodular triangulation of the cotree polytope. Its
existence is the theorem of Backman and Liu
([Theorems 3.1 and 3.5](https://arxiv.org/pdf/2309.10229)).
Below are explicit integer heights with a direct proof for the
setting used here, following their splitting construction.

Let $v$ range over the **full** $E$-component cotree indicators in
the given order of edges, with indices $1$ through $E$. Put
$B=1+2^{E+3}(E+2)!$ and choose the height
$$
                 w(v)=\sum_{i<j} B^{E-1-i} 2^j v_i v_j.                \tag{1}
$$
At full dimension every lower cone then has determinant magnitude
one in the shortened coordinates $(1,v_1,\ldots,v_{E-1})$.

## Splitting in the order of coordinates

We give details to specify the heights and the ambient lattice.
Every edge of the tree polytope is a coordinate exchange.
Indeed for two trees, remove a noncommon edge of the first.
In the second tree the path between the ends crosses the cut by
an edge absent from the first. Exchanging these edges gives two
trees with unchanged sum of incidence vectors. Unless the original
pair differed only by that exchange the midpoint therefore lies
on another segment, precluding an edge. The assertion passes to
complements and faces. In particular every face direction space
is spanned by vectors $e_i-e_j$. Equivalently it imposes zero
coordinate sums on the blocks of a partition, using connected
components of those exchanges.

First use only the leading lifting $v_1\sum_{j>1}2^j v_j$.
Each cell is a convex hull of faces in the two slices $v_1=0,1$,
possibly just one. On a mixed cell the corresponding direction
spaces in the two slices have zero intersection. Indeed a
supporting affine function has the same linear part in the
remaining slots, so the difference $\sum_{j>1}2^j v_j$ of the
two liftings annihilates the intersection. A vector therein
satisfies both systems of block sums. Regard each remaining
coordinate as an edge joining its two block labels in a bipartite
multigraph. Nonzero intersection would require a cycle since
leaf removal forces the vector to vanish on a forest. Alternating
ones along a simple even cycle, including a pair of parallel
edges, give an element of the intersection which pairs nontrivially
with the distinct powers of two. This proves the claim.

Thus the mixed cells are joins. The union of integral exchange
bases in their two directions is saturated in the sum. To see
this take spanning forests within both sets of exchange blocks.
The combined list is independent, so the union is again a forest,
whose columns generate the full lattice of its span by leaf
removal. The additional edge joining the two slices has first
coordinate one, so this saturation holds in the join as well.
Consequently the join of unimodular simplices in the two faces
is unimodular. Any further lifting on a join induces the join
of the two lifted subdivisions, because affine functions on the
two parts extend together to the whole join.

Repeat with the next leading lifting on the remaining coordinates.
Each part is still a face of the original polytope. Previously
fixed coordinates contribute only affine functions in the part.
Induction, skipping fixed coordinates, gives a triangulation
unimodular in each cell's affine lattice. For the finite integer
choice in (1), all lower-hull tests have the same sign as in
the successive infinitesimal construction. Indeed test an affine
basis and an additional vertex by a determinant with a single
height column. Each coefficient in powers of $B$ is an integer
bounded in magnitude by $2^{E+1}(E+2)!$ by determinant expansion.
The highest nonzero power fixes the sign, including on a face
after choosing independent coordinate rows. More explicitly, if
a basis gives a lower cell then its affine support at leading
order is below every lifting, so the basis lies in one leading
cell. On that cell the same test continues with the subsequent
orders. Conversely a lower basis on a full leading cell extends
to a lower basis for the perturbed lifting since the inequalities
outside that cell are strict. This proves the refinement assertion
including ties. Finally the sum of cotree coordinates is constant,
so deleting one coordinate preserves the affine lattice.

## Consequences for scalar periods and the displacement equation

Assume the cone is full, $E>1$, and all full edge powers are
integral. For an integral pole take $D=1$ in the
[initial system](initial.md#2-the-initial-vector). All positive
arguments in a box in any active cone are one, since the optimal
representation is unique and the cones are unimodular. The
number of positive columns is at least two for an interior point.
The gamma constant term therefore belongs to
$$
                 \mathbb Q[\zeta(2),\ldots,\zeta(E-2)] .
$$
Here and below a list with upper limit below its first index is
empty. The total weight, assigning weight $j$ to $\zeta(j)$, is
at most $E-2$. Indeed any positive integer shifts use rational
Taylor coefficients and the linear Euler constant cancels.
The same ring gives every initial series coefficient, including
the coefficients of logarithms, by the rational recurrence.

At a strictly half-integral pole use $D=2$. All full powers
can be integral only for even loop count $n$. The positive box
coordinates are one or one half. The number $r$ of half columns
is odd. Each edge occurs in an even number of these columns
by doubling the powers. Thus $r\ge3$, since every cotree contains
$n>0$ edges. Write $k$ for the total number of positive columns.
The initial value is in
$$
 \pi^{(r-1)/2}\,\mathbb Q[\log 2,\zeta(2),\ldots,\zeta(E-k)]
$$
with weight at most $E-k$ after removing the displayed factor,
counting $\log 2$ with weight one. This uses the half-argument
duplication formula as in the [four-vertex computation](initial.md#6-exact-computation-on-the-tetrahedron).
For $r=3$ the three half columns together cover exactly $3n/2$
edges. If $E>3n/2$ then $k\ge4$, since every edge of an
interior point has positive power. For instance the six-loop
pole $15/2$ on fifteen edges only needs $\log2$ and zeta
values through order eleven, besides powers of $\pi$.
The index of nilpotence is at most twelve there.

In both cases these bounds apply to the initialization of all
coefficients required in the [displacement equation](displacement.md).
The constants used to initialize a system at zero need not
generate its values after continuation to one.
