# The first two operator orders in the square

In bare holomorphic Chern–Simons theory on $\mathbb C^5$ take an ordinary
finite-dimensional Lie algebra with a nondegenerate symmetric invariant
form. Work on odd ghost jets. Use the
[operator convention](../10d-order-three/README.md#rooted-graphs-and-signs)
with the common geometric loop factor removed. Operator order counts
the ghost letters differentiated. Holomorphic derivatives on a single
letter still count as one letter. Retain independent output momenta
and arbitrary finite input jets throughout.

**Claim.** At loop number $n\ge1$, the square
$\sum_{a+b=n}Q_a Q_b$ has operator order at most $n$.
Its order-$n$ part is exactly a sum of rooted interaction trees at
loop number $n-1$, with **one** vertex replaced by the six-slot
operator derived below. This part is rational for rational structure
constants, pairing and momenta. The [directed trace](README.md)
attains this bound in every loop order.

The proof extends the [six-dimensional tree Stokes calculation](../../six-d-Q3/direct-color/README.md)
to the case of arbitrary interaction cycles and arbitrary numbers
of hits. The new contribution comes from a collision away from the
insertion that carries a cycle.

## Orientation and the normal word

At loop order $a$ a tight graph has $5a+1$ edges and $4a+1$
interaction vertices besides the insertion. At $s$ spokes it has
$2a+1+s$ output ghosts. Indeed the remaining $5a+1-s$ edges take
two cubic slots each. The interactions form one connected graph.
In each component take its edges and spokes. Their loop numbers
add, and the necessary sparsity inequality $|I|\ge5b+1$ for a
nonempty edge set of loop number $b$ leaves room for just one
component. Consequently $s\le a+1$, with equality exactly for an
interaction tree.

Use [tail-positive incidence and projective orientation](../../../code/htk/CONVENTIONS.md).
For an ordered tree complement $c_1,\ldots,c_a$ the stripped form is
$$
 \omega=\sigma_T P(y)
        \,d^5y_{c_1}\wedge\cdots\wedge d^5y_{c_a},
$$
where $\sigma_T$ is the signed grounded tree minor, $y$ the currents
and $P$ the polynomial on the original spokes prescribed by the jets.
Thus its integral equals $(-1)^a K$ with the same marks. The cycle
equation contributes $(-1)^{5a}$ and the block permutation contributes
$(-1)^{10\binom a2}=1$.

For clarity, the heat sign extends uniformly to all $a$.
In the complementary-minor expansion of the exterior incidence row
product omit one coordinate $\mu=1,\ldots,5$ per edge other than
the heat edge $j$. For a deleted row on edge $e$, the number of
retained rows after it is $5-\mu+4(5a-e)+\mathbf1_{e<j}$,
with edges numbered from zero. Adding the contraction exponent
$\mu-1$ leaves just $\mathbf1_{e<j}$ modulo two. The complementary
basis contributes $\sigma_T$ from the five incidence copies.
The result is $(-1)^j\sigma_T$ times the minor of the cycle-current
rows omitting column $j$. Voltage differentiation gives
$(-1)^{5a}U^5$ times the cotree differential minor, where $U$ is
the cycle determinant. Homogeneity gives the factor $t_j$ of the
positive resistance at the mark. The remaining difference from
$\omega$ is geometric in $a$. The four-forms on the unmarked edges
and the paired odd edge derivatives are even. Gathering vertex
volumes past earlier odd cubic words contributes
$(-1)^{\binom{4a+1}2}=1$, and the same is true of gathering vertex
volumes with their antiholomorphic partners. All scalar Gaussian
powers are affine in $a$ in the exponent. Fixing the classical
operator and the one-loop normalization in the linked convention
therefore gives the displayed $\omega$ in every order.

At each vertex order the flags and use the alternating tensor
$f(X,Y,Z)=\langle X,[Y,Z]\rangle$. Pair the internal flags by the
inverse metric. Write $\chi$ for the sign of taking the concatenated
vertex triples first to the internal tail-head pairs and then to
the prescribed surviving outputs $S$ and the prescribed input
derivatives $D$, in that order. Spokes are oriented toward the
insertion. The normal operator has the extra multiplier
$$
 (-1)^{5a+1}\chi .
$$
Indeed removing each head before its tail gives a minus in an
adjacent pair. For a spoke the head is the differentiated input
letter. Moving this derivative across the current tail and then
removing the tail has the same minus relative to the printed
normal left derivative. Any prior letters before the tail are
crossed twice. At order zero this gives $Q_0 c=-[c,c]/2$.
The two identical classical output slots account for the factor
$1/2$. At positive order every ordinary vertex has at most one
output and its $3!$ assignments cancel the cubic factorial.

Use distinct labels for the two external lists. Divide by the
automorphism order of each labelled graph. Equivalently sum all
assignments to an unlabelled graph and divide by its full rooted
stabilizer, including permutations of identical free slots.
To recover a normal operator from the alternating labelled
coefficients divide by the two list factorials. This convention
also implements the classical factor just described.

## Joined graphs

Contributions with no hit cancel by exchanging the two odd normal
operators. For $k\ge1$ hits replace each paired outer derivative
and inner output with an edge oriented from the outer vertex to
the inner vertex. At $a+b=n$ the joined graph has $4n+2$ cubic
vertices and $5n+2$ edges including the surviving spokes. If the
total number of remaining input derivatives is $s$, then the
interaction graph has $n+1-s$ cycles. There are $2n+2+s$ outputs.
The greatest possible $s$ is $n+1$.

Sum the Stokes identity on every connected joined interaction shape
with these slots, including shapes with vanishing form. Use the
same $\omega$ at loop number $n$, now of degree $5n$ on dimension
$5n+1$. It is closed since all current differentials are spanned
by the cotree ones. The tree-flow average with weights
$\prod_{e\notin T}t_e$ extends smoothly to closed resistance-ratio
cubes. In each increasing resistance order, divide out the common
monomial of prefix loop numbers. A greedy forest reaches every
prefix minimum simultaneously, so the denominator has positive
constant term. This also justifies polynomial marks and iterations
of the face integrals. Equal-resistance faces cancel. The remaining
faces shrink nonempty proper sets of edges relative to their
complements, with both sets taken projectively.

If the inside loop number is $b$, the inside must contain exactly
$5b+1$ edges. Indeed a tree surviving on the face is a maximal forest
inside and an arbitrary spanning tree on the quotient. The two
choices are independent. The outside currents depend only on
outside times and on the sources summed over collapsed components.
The inside currents use the original sources **minus** the
divergences of the outside currents at the inside vertices. These
statements follow on routed trees and then by averaging. In a tree
adapted to the face the outside differentials require all $5(n-b)$
outside coordinates and the inside ones must saturate $5b$
inside coordinates. Multiple edge-bearing inside components
would leave a free relative scale. Missing an edge internal to the
collapsed vertices would leave a loop edge in the quotient with
zero current differential.

For a nonzero form every nonempty edge subset with $h$ cycles
must have at least $5h+1$ edges. Choose cycle rows starting with
those cycles. Their $5h$ voltage differentials are supported on
that subset and kill its common scaling direction. The full cycle
resistance matrix relates all these rows invertibly to the cotree
differentials. In particular a nonzero nested product necessarily
obeys the same bound by restriction of the smooth form. One may
include degenerate shapes and all resolutions of a collision with
zero contribution when the rank fails.

## Faces containing the insertion

Both tight factors have connected interactions by the component
argument. Every edge crossing between them becomes an outer
spoke hitting the inner output at the other end of that edge.
The subtraction of outside divergence adds exactly the incoming
outer spoke current to the inner source, hence substitutes the
correct momentum for each derivative hit. Conversely a pair of
operators with a choice of hits reconstructs this marked face.
This correspondence works with all vertex and flag labels and
commutes with relabelling. Summing inverse stabilizers counts
each occurrence, also for parallel choices or classical ends.

Put the inside vertices and edges first. The outward orientation
of the shrinking scale gives $(-1)^{5b+2}=(-1)^b$ relative to
the product of the two projective orientations. This follows by
moving the outside scale across the $5b+1$ inside coordinates
and taking the negative normal in the inside scale. The signed
tree minor gives the same sign because $b$ inside cotree edges
cross $4a+1$ outside tree edges. The grounded incidence minor
itself is block triangular. The two signs cancel.

The sign of a specified collection of derivative hits is the
permutation from $S_oD_oS_iD_i$ to the ordered contraction pairs
$(D_{o,j},S_{i,l})$ followed by the prescribed surviving word.
Here $o,i$ indicate outer and inner. This follows by moving odd
derivatives until each paired derivative and output are adjacent.
In the joined sign $\chi$ the same target order starts instead at
$S_iD_iS_oD_o$ after removing the internal pairs of each operator.
Exchanging the two odd blocks contributes exactly one minus,
independent of $k$. Including both normal multipliers gives
$(-1)^{5a+1+5b+1+1}=(-1)^{n+1}$ relative to $\chi\omega$
on the face. This calculation keeps every order of multiple hits.

## Faces away from the insertion

With $b=0$ one edge is collapsed. The three resolutions of its
four flags have the same remaining currents and signs when the
tail and head triples are $(A,B,e),(e,C,D)$ and their cyclic
permutations in $A,B,C$. The local sum is
$$
 \sum_{i,j}g^{ij}
 \big(f_{ABi}f_{jCD}+f_{BCi}f_{jAD}+f_{CAi}f_{jBD}\big)=0
$$
by Jacobi. Here $g^{ij}$ is the inverse pairing. This cancellation
holds before performing the common quotient integral.

For $b\ge1$ the inside has $4b+2$ ordinary vertices and $2b+4$
free flags. Choose the last inside vertex as anchor, and put
the collapsed vertex first in the outside list. The same
orientation calculation gives positive product orientation.
The inside has $4b+1$ grounded tree rows and the outside
$4(n-b)+1$. The anchor supplies the first outside vertex.
The inside signed color tensor is obtained by reordering its
odd triples to internal tail-head pairs and its ordered free
flags, then integrating the inside $\omega$. Feed these flags
their inward momenta. In the quotient treat this tensor as an
even block in place of an interaction, pair its incident flags,
and use the permutation to the usual internal pairs and external
word. If the collapsed vertex is instead moved past $h$ ordinary
vertices, include $(-1)^h$ for the change of the outside grounded
minor. The even block has no slot-permutation sign for this move.
Summing all outside insertions with signed forms and multiplying
by $(-1)^n$ gives the square, since the nested faces carried
$(-1)^{n+1}$ and the boundary sum is zero.

At $s=n+1$ the interaction graph has no cycle. All terms therefore
cancel. At $s=n$ there is exactly one interaction cycle. The only
surviving inside shape is a six-cycle. A connected tight unicyclic
graph has six edges, and the unique cycle already needs all six by
the subset bound. The quotient interactions form a tree.

### The six-slot tensor

Order the hexagon $0\to1\to\cdots\to5\to0$ with flags at each
vertex in order incoming, free, outgoing. Denote the inward
momenta by $\lambda_0,\ldots,\lambda_5$ with zero sum. Use anchor
5 and closing chord. Its signed tree minor is positive. With
$\sum t_j=1$ the closing current is
$-\sum_{i=0}^4t_i\sum_{j=0}^i\lambda_j$. The minus in each of five
rows cancels the orientation of omitting the last resistance.
The integral is $\det(\lambda_0,\ldots,\lambda_4)/120$.
The local permutation to internal pairs and free slots is odd
because the closing tail crosses seven remaining slots. The
other five pairs are adjacent. Contracting the six structure
tensors gives the trace of six adjoint actions. Reversal preserves
this trace by skew adjointness. Permuting the six flags contributes
the same sign to the determinant and to the slot permutation,
including changes of the omitted momentum. The cycle stabilizer
has order twelve. Thus for fixed ordered free colors $X_0,\ldots,X_5$
the tensor inserted in the outside tree is
$$
 -\frac{\det(\lambda_0,\ldots,\lambda_4)}{12\cdot120}
 \sum_{\pi\in S_6}
 \operatorname{tr}_{\rm ad}
 \big(\operatorname{ad}_{X_{\pi(0)}}\cdots
       \operatorname{ad}_{X_{\pi(5)}}\big).
$$
In particular the order-$n$ symbol factors through the symmetric
sixth adjoint trace.

Every tree joined to a common insertion is series-parallel. Peel a
terminal branch and combine its parallel connections to the insertion.
Iterate toward an arbitrarily chosen vertex. Series reductions allow
sources on every removed vertex. In the resulting positive simplex
coordinates all currents are polynomials with rational coefficients
at rational sources, by the [two elementary transfer rules](../../../code/htk/spred.py).
Thus the differential wedge, every jet polynomial and the six-slot
determinant integrate by factorials. This proves the stated rationality,
even when the original separate unicyclic contractions have nontrivial
scalar periods.
