# Six-loop contacts reducing to six vertices

Among the [4,420 original graphs](../census/README.md), exactly **53**
end at a simple six-vertex graph after series and parallel reduction.
All have four independent cycles left on the terminal graph. The
[enumeration](classify.py) obtains the 53 classes twice, by direct
reduction of the original census and independently by decorating
the simple graphs and comparing all isomorphisms.

| Terminal and marked edges | Graphs | Classes | Signed requests | After exchange |
|---|---|---:|---:|---:|
| $K_{3,3}$, one depth-two arm | 11–22 | 12 | 50 | 36 |
| Prism, depth-two arm on matching | 23–30 | 8 | 35 | 25 |
| Prism, depth-two arm on triangle | 31–54 | 24 | 143 | 103 |
| $K_{3,3}$, two depth-one arms | 59–61 | 3 | 5 | 2 |
| Prism, two triangular edges facing different rectangular faces | 286–288 | 3 | 9 | 4 |
| Prism, two triangular edges facing the same rectangular face | 383–385 | 3 | 5 | 2 |
| **Total** | | **53** | **247** | **172** |

The [receipt](classification.json) gives the directed arm layers,
ordinary subdivisions, original automorphism orders and the
[parallel exchanges](../bubbles/README.md). The exchange map preserves
this set. On the determining input it leaves 164 requests on 22 graphs
with one arm and eight on three graphs with two arms. These counts
describe the domain before any of the present integrals are entered.

## Completeness

After reduction, each remaining vertex has degree three. The simple
cubic graph on six vertices is the triangular prism or $K_{3,3}$,
since its complementary graph is a cycle of length six or two
disjoint triangles. Reverse the series and parallel moves on each
edge. In the original graph every cut of size two with at least two
vertices on each side has exactly two bivalent vertices on each side,
by the [two-sided bound](../k4/towers/classification.md).
The same argument there forces every nontrivial parallel network
on an edge to consist of nested layers. Every layer has two single
leads, a direct path and a continuing arm, except at the last pair,
which has path lengths $(1,3)$ or $(2,2)$. A connected terminal
edge with no parallel node is an ordinary path. Two loops have been
removed, so either there is one depth-two arm and two residual
subdivisions on ordinary paths or there are two depth-one arms.

Call an edge marked if its block has a bivalent vertex. The exact
restrictions on the marks are as follows.

* No vertex is incident to every marked edge.
* Each triangle contains a marked edge.

For necessity take the complement of a vertex incident to all marks,
or take a triangle with no marked edge. Include whole blocks on all
internal edges. Either forbidden situation gives boundary three and
no external slot.

For sufficiency consider the induced-set test on the original graph
and retain only the terminal vertices in the set. A terminal cut of
size at least four already gives four original boundary edges.
A terminal cut of size three isolates a vertex or separates two
triangles. Indeed a two-vertex shore has boundary at least four,
and a three-vertex shore needs all three internal edges to reach
boundary three. A violation at boundary three requires no bivalent
vertex inside and exactly one crossing per terminal cut edge. A
whole block on either side cannot be cut internally. The two stated
rules exclude this situation for shores of size five or three.
For a singleton shore every incident block must be cut at a bridge.
The only bridges in an arm are its outer leads. Without including
a source this leaves just one vertex. With no terminal inside,
each arm interior separately satisfies the induced-set bound,
since its initial square and every added pair of vertices with
two leads preserve that bound. With every terminal inside, omitting
any interior costs two boundary edges, and omitting three sources
requires at least two blocks. These last two arguments are detailed
in the [tetrahedral proof](../k4/towers/classification.md).

For each terminal the candidate count is
$9\cdot 2\binom92+4\binom92=792$ before the two tests.
There remain 612 decorations on $K_{3,3}$ and 342 on the prism.
The terminal groups of orders 72 and 12 give respectively 15 and 38
orbits. As an independent check each expanded graph matches precisely
one original census graph. The stabilizer of the decoration times two
for every $(2,2)$ pair agrees with the full original automorphism order
both in the archive and by direct enumeration.

## Labels and period domains

For graphs 11–54 the six terminals are $2,3,4,5,6,7$. The two layers
are $(2,8,1,7)$ then $(8,0,9,1)$ in the
[near, split, rejoin, far convention](../k4/original.md).
For all other rows the terminals are $1,2,3,6,7,8$. The first
layer is $(8,0,9,1)$. The other is $(6,4,5,3)$ on 59–61,
$(7,4,5,6)$ on 286–288 and $(7,4,5,2)$ on 383–385.

The current lift on each block is affine in its entering current
and polynomial in the local fractions. The [tree construction](../k4/currents.md)
applies with the nine terminal resistances. Its denominator is the
tree-complement polynomial $U$ of that terminal. The determinant
before reduction is $U$ times one factor $xR/(u(1-u))$ per layer,
in the original chart with entering resistance $R$, parallel fraction
$x$ and first-path share $u$. Thus for every finite current word the
terminal pole is half-integral and the terminal power on each edge is
integral plus half its arm depth. Indeed the original determinant
square root is the sole source of nonintegral powers. The Pfaffian,
current forms, Jacobian and finite words have only rational factors
with powers of this determinant and chart monomials in the denominator.

For termwise convergence first extract common powers of the local
simplex coordinates in the complete numerator, homogenizing separately
in each simplex. At a generic point of each face the residual polynomial
is nonzero unless the entire kernel vanishes. Thus each remaining
local exponent exceeds $-1$ by [absolute convergence](../../../ht-families/README.md).
Next collect equal terminal monomials. Scaling any proper subset of
terminal resistances to zero leaves a nonzero lowest homogeneous
part on an open cone. Absolute integrability forces the sum of the
scalar powers there to exceed the pole times the subset cycle rank.
Every surviving monomial therefore converges separately. For inserted
currents this also follows by adding tree complements, each of which
meets every subset in at least its cycle rank.

The simplex integral at a layer with $j$ layers remaining contributes
a rational multiple of $\pi$ precisely for odd $j$. The lead simplex
has at most one nonintegral exponent, and the two share exponents
are half-integral modulo integers with fractional parts $1/2$ and
$j/2$ modulo one. The path tail integrals are rational. Therefore

* On the 44 one-arm graphs the local factor is rational times $\pi$,
  all nine terminal powers are integers, and the
  [four-loop theorem](../../../circuit-general/three-point-periods/README.md)
  gives the exact geometric space bound
  $\mathbb Q\pi^3+\mathbb Q\pi^5$ at every current order.
* On the nine two-arm graphs the local factor is rational times $\pi^2$.
  Two terminal powers are strictly half-integral. Their positions
  create two mixed stars. The [mixed calculation](mixed.md) gives a
  separate finite reduction for this domain. The integer-power theorem
  alone gives no two-channel conclusion in this case.

Run the read-only comparison from this directory with Python, NetworkX,
NumPy and python-flint.

~~~sh
python -B classify.py
~~~
