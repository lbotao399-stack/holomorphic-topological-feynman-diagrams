# Independent check of the network multiplier

The [network theorem](../../explore/circuit-general/six-loop-three-dimensions/general/networks/README.md)
uses one prescribed two-terminal replacement. I checked the reduction
at arbitrary nesting depth and calculated original signed derivatives
on ten representative expressions. The base period ranks concern the
[marked chains](../../explore/circuit-general/six-loop-three-dimensions/general/networks/marked.json)
and are separate from this check.

## Reading the local factors

For a subtree of $E$ edges put $E-1=Hr+d-1$ with $1\le d\le H$.
Here $H$ is the number of directions and $r$ counts parallel nodes.
Indeed the admissibility inequalities on a node and its complement
force precisely this range for the excess of its edge count over $H$
times its cycle rank. Each parallel join adds one cycle. In particular
the node is parallel precisely when the quotient $r$ exceeds the sum
of the child quotients. The comparison with the original chain uses
only a weak lower bound of $d$ for a subset connecting the terminals,
so equality for a proper subset creates no obstruction.

After clearing the parent current differentials at a split, the first
component measures its conductance share times the incoming current.
Collecting all split and marked first components gives one factor of
the root current per split or mark. Every left occurrence below a split
also uses its left share and every right occurrence its complement.
It remains to verify the unmarked transverse determinant.

Order junctions by preorder. The differential of a series fraction
depends on its own junction source and those later in its subtree.
With these sources independent, the top form has one such column per
junction. In the coefficient with degree one at each junction, the
only matching of columns to sources is the identity, since a permutation
that never decreases the index must fix every index. This requires
square-free extraction. Specializing all junction strengths to one
common variable before extracting a total degree can retain repeated
sources.

For the resulting determinant work in the assigned transverse basis.
At a series join the two inherited coordinate sets are disjoint.
Their columns scale by the resistance shares with respective degrees
$a-1,b-1$, where $a,b$ are the child excesses. The junction fills the
only remaining parent coordinate. At a parallel join let $x$ be the
left conductance share. For any common coordinate the map from the
two child shifts to the total shift and left current difference is
$$
  (u,v)\longmapsto(u+v,x(u+v)-u).
$$
It has determinant one in that order. The $H-a$ right-only coordinates
supply $x$ and the $H-b$ left-only coordinates supply $-(1-x)$.
This leaves exactly the common coordinate set for the next step,
regardless of the number or type of joins below. Returning to the
physical basis multiplies the ratio by its determinant once per added
cycle. This recovers all split exponents and the basis power in (1).

## Direct signed computations

The [script](2026-12-13-network-factor.py) uses the complete five-vertex
graph with subdivision lengths $1111222333$ in lexicographic order.
For lengths $1,2,3$ the designated edges are respectively $01,12,23$.
It tests all six ordered parallel pairs of simple chains and four
expressions with further joins, reaching four added loops. The
[records](2026-12-13-network-factor.json) encode a leaf by a dot,
a series join by S and a parallel join by P, all in preorder. The
mark list gives the multiplicity on each leaf in that same order.

The comparison is before exterior integration. All exterior sources
other than the end-to-end unit dipole are transverse. The nine
unchanged chains retain ordinary fixed sources. In the replacement
the script extracts the square-free coefficient on the new junctions
and in the parent on the designated chain. This compares the local
identity at fixed exterior data, to which subsequent exterior source
extraction applies by linearity.

In both graphs list exterior segments first, then network leaves.
The current rows are the three directions consecutively on each chord
of the forward greedy tree. The coordinate columns are the logarithms
of the exterior resistances except the first, then the root first
current $z$, then all join fractions in preorder. The signs in the
receipt refer to these explicit charts. Changing the chart to a
different cycle or cofactor convention can introduce a fixed sign.

If $R$ is the exterior effective resistance, the root resistance is
$R(1-z)/z$. Its exterior derivatives are eliminated by the $z$ column.
For the full original incidence matrix $B$ grounded at vertex 4 and
diagonal conductance matrix $G$, set
$Y=GB(B^tGB)^{-1}$. At a grounded source column $s$, differentiating
the original grounded solution gives
$$
  d(Ys)=(YB^t-I)\operatorname{diag}(Ys)\,d\log t,
$$
where $t$ lists the individual resistances. This formula uses no
reduced current recursion. Each pure junction injection is balanced
at the grounded vertex. The computed series columns have the required
triangular dependence. For up to six junctions a separate alternating
sum over subsets of the sources checks the coefficient at the center
of the chart.

Each coordinate slice with predicted degrees $u,v$ at zero and one
is tested at $u+v+2$ interior rational points. The quadrature weights
solve the original monomial moment equations by matrix inversion.
The proof of separation above allows the full integral to be obtained
by multiplying the slice integrals and dividing out repeated central
values. The code compares this calculation with (1) and checks the
signed basis change. In particular for two parallel paths of two
segments, with multiplicities $(0,1,2,0)$ and determinant one, the
ratio in these charts is
$$
 \frac{(3)_4}{(9)_4}\int_0^1 x^2(1-x)^3\,dx
 =\frac1{33}\frac1{60}=\frac1{1980},
$$
where $(a)_j$ denotes the product of $j$ consecutive integers from $a$.

The three transverse determinants $1,5,-3$ give 30 comparisons, with
1,701 grounded derivative calculations. The ratio divided by the
basis determinant to the added loop power keeps its sign in each
expression. A separate calculation uses the quotient test on edge
counts and expands the beta integrals by binomial sums. It reproduces
all 20,754 entries counted in the three dimensional ranges of the
[factor census](../../explore/circuit-general/six-loop-three-dimensions/general/networks/factors.json)
and the five marked samples. These counts include different binary
expressions for the same underlying network.

~~~sh
python3 -B 2026-12-13-network-factor.py | cmp - 2026-12-13-network-factor.json
~~~
