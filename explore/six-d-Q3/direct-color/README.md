# Fifth-order Ward calculation in physical colors

The original six-dimensional operators obey
$$
 Q_0Q_5+Q_1Q_4+Q_2Q_3+Q_3Q_2+Q_4Q_1+Q_5Q_0=0
$$
as a differential operator on arbitrary polynomial holomorphic jets.
The calculation keeps all six differentiated input colors and eight
output colors independent. It works for every finite-dimensional metric
Lie algebra with a nondegenerate symmetric invariant pairing. In
particular it applies to the real compact forms
$\mathfrak{so}(5),\mathfrak{su}(3),\mathfrak{su}(2)$ and their
complexifications. No commutativity, common Cartan direction, soft
ghost or restriction of momenta is imposed.

We compute the **sum** by a closed differential form in original
resistance coordinates and exact color cancellation on its boundary.
This proof uses the individual [operator definitions](../README.md)
and [kernel conventions](../../../code/htk/CONVENTIONS.md). It requires
no quadratic heat theorem or assumption of nilpotency. The
[earlier polynomial test](../moving-colors/README.md) separately gives
values of the six loop splittings on a special functional.
The calculation here does not extract the rank of the 148 individual
composition columns.

## The normal-ordered symbol

Remove the common factor $i^2/(8\pi^3)^5$. An order $n$ vertex tree
has $2n+1$ cubic vertices, $n+1$ spokes into the insertion and $n+2$
outputs. Use its ordered structure tensors $f(X,Y,Z)=\langle[X,Y],Z\rangle$
and the inverse metric on joined color indices. Write $S$ for an output
and $D$ for an input derivative. Both are odd at the superfield level.
In the conventions of the [component operators](../../physics/6d-nilpotency/comp.py)
they read
$$
 S(\theta)=c+\theta_1g_1+\theta_2g_2+\theta_1\theta_2 b,\qquad
 D(\eta)=\eta_1\eta_2\partial_c+\eta_2\partial_{g_1}
          -\eta_1\partial_{g_2}+\partial_b .
$$
An operator has its $S$ slots first and then its left derivatives $D$,
with a single integration $d^2\theta$ per operator. At order zero take
one vertex with its two output slots ordered and divide by two.
Indeed $\frac12\int d^2\theta\, f_{ABC}S^BS^C D^A$ in an orthonormal
basis acts on $c,g_i,b$ by
$\frac12 fcc,fcg_i,fcb+fg_1g_2$, respectively. The cyclic change
from $(D,S,S)$ to $(S,S,D)$ has positive sign.

In a composition the terms with no derivative of the outer operator
hitting an inner output cancel between reversed orders. This follows
by supercommuting the two entire normal-ordered symbols, each of odd
parity. A hit supplies
$$
 D(\eta)S(\theta)=(\eta_1-\theta_1)(\eta_2-\theta_2)
$$
in the contracted term, with the color pairing understood. Two hits
give zero. Holomorphic derivatives do not differentiate these odd
variables. The one surviving hit identifies the odd coordinates and
joins two interaction trees by one edge. There are now twelve cubic
vertices, eleven internal edges, six external $D$ slots and eight
external $S$ slots. Spokes run from the $D$ vertices into a common
root. The joined current graph has seventeen edges and five loops.

Use fixed labels on each of the two lists of external slots. One can
work on the alternating symbol in these labels, dividing by $6!8!$
when recovering the normal-ordered operator. Permutations include the
entire color and jet label. Components are obtained by expanding the
displayed superfields. Proving zero for the symbol allows arbitrary
spectators in the original observable.

Give each output an independent three-component momentum, representing
the three holomorphic derivatives at that slot. At a vertex take the
sum of its output momenta as source, using zero if there are no outputs.
The generating monomial for any input jets is the corresponding
polynomial in the currents on the six labelled original spokes.
This is the displacement rule of the individual kernel. On a hit the
inner differentiated output is replaced by the current on the
consuming outer spoke. This is substitution of a polynomial in the
output momentum, coefficient by coefficient. We prove below that the
same substitution occurs on the relevant boundary of the joined graph.

## Closed form and all its faces

Let $B$ be the incidence matrix with root column deleted and tail
sign positive. At positive resistances $t_e$ take the unique currents
$y_e$ solving $B^{\mathsf T}y=\lambda$ and
$\operatorname{diag}(t)y=B\varphi$. For a spanning tree $T$ use the
ordered cotree $c_1,\ldots,c_5$ and put
$\sigma_T=\varepsilon_T\det B_T$, where $\varepsilon_T$ is the sign
of moving the tree edges to the front. On positive resistances modulo
common scaling take the 15-form
$$
 \omega=\sigma_T P(y_{\rm spokes})\,
       d^3y_{c_1}\wedge\cdots\wedge d^3y_{c_5},
 \qquad d^3y_e=dy_{e,1}\wedge dy_{e,2}\wedge dy_{e,3}.
$$
Here $P$ is any polynomial and $\lambda$ is fixed. The independent
edge currents are affine coordinates on $B^{\mathsf T}y=\lambda$.
Changing the tree changes the coordinate determinant in one direction
by the quotient of the two signed tree minors. Its cube is the same
sign, cancelled by $\sigma_T$. Thus the form is independent of $T$.
Since every $dy_e$ is a linear combination of the fifteen displayed
differentials, $d\omega=0$ identically.

For comparison, on a tight factor with $3n+1$ edges the same formula
with $n$ cotree currents is precisely the S2 top form. Indeed the
cycle equation supplies a sign $(-1)^{3n}$ and reordering from
coordinate-major to cycle-major supplies
$(-1)^{3\binom n2}$. Their product cancels the S2 conversion
$(-1)^{n(n+1)/2}$ from the repository kernel. This includes $n=0$,
where the empty wedge equals one.

### A compact domain for Stokes

Order the resistances increasingly, set the largest to one, and use
successive smaller-to-larger ratios in $[0,1]$. The currents extend
smoothly to each such closed cube. To see this, on each spanning tree
route the prescribed sources to the root, with zero current off the
tree. Average these tree flows with weights $\prod_{e\notin T}t_e$.
The result has the right divergence. To check its voltage law on
a cycle, multiply each edge flow by its resistance and group tree
terms by the two-component forest left after deleting that edge.
For each fixed forest the weight is common and the signed flux
across its cut sums to zero around the cycle. This proves the formula.
In ratio variables the denominator has a common monomial whose
exponent at each prefix is that prefix's loop number. Greedily adding
independent edges in increasing order realizes all minima at once.
After division the denominator has a positive constant term and all
other coefficients are nonnegative. The numerator is divisible by the
same monomial. This proves the claimed regularity, including at corners.

Apply Stokes and sum over the ordered cubes with the orientation
$\iota_{\sum t_e\partial_{t_e}}\prod_e dt_e$. Boundaries with an equal
pair of resistances cancel. A ratio going to zero shrinks a nonempty
proper edge set $A$ relative to the remaining edges. Combining all
orders within each group gives one product of positive projective
domains, each with its own scale removed. No further faces are needed.

At this boundary only trees restricting to maximal forests in $A$
survive the preceding weight formula. They consist of such a forest
and a tree of the contracted graph. The weights factor between these
choices. Consequently the outside currents are those of the contracted
graph with the sources added in each collapsed component. Inside each
component the sources are the original ones **minus the signed
divergences of the limiting outside currents there**. This follows
first for each individual routed tree, then for the average by linearity
and the independence of the two choices.

Let $b$ be the loop number of $A$ and $a=5-b$. Adapt the spanning
tree to this face. The outside $3a$ differentials are independent of
the inside shapes, and the inside block has $3b$ differentials.
Hence a nonzero restriction requires
$$
 |A|-1=3b,\qquad 17-|A|-1=3a.
$$
Indeed an excess of inside directions is killed by the inside degree,
and a deficit leaves too few outside directions for the outside wedge.
For equality the inside block is taken only in the inside directions
with outside currents fixed. Two distinct edge-bearing components
in $A$ give a null relative scale, so only one component is possible.
A missed internal edge of that component would give a self-loop in
the quotient and a zero current differential. Thus the collapsing
set is vertex-induced.

### The only two kinds of boundary

For any tight current graph and every nonempty edge subset $H$ of
loop number $h$, a necessary condition for nonzero top form is
$|H|\ge 3h+1$. For $h>0$ choose a cycle basis beginning with the $h$
cycles supported in $H$. Differentiate the cycle laws. The corresponding
$3h$ rows $\sum_e C_{re}y_{e,\mu}dt_e$ are supported in $H$ and kill
its common scaling direction. Their rank is at most $|H|-1$.
The full row family is related to the cotree differentials by an
invertible cycle resistance matrix in each coordinate. This proves
the condition. The same bound is necessary on the joined graph for
a nonzero 15-form.

A collapse away from the root lies in the interaction tree, so $b=0$
and it is a **single internal edge**. It creates a four-valent vertex.
For a collapse containing the root, deleting the root of the inside
graph leaves a forest. Every component must connect to the root.
Its edges together with its spokes satisfy the preceding bound
separately. Their loop numbers add, so the total $3b+1$ permits only
one component. The same argument applies to the quotient. The two
connected sides of the original interaction tree are therefore
separated by just one edge. This gives exactly a **nested operator**.
The crossing edge becomes an outer spoke. Orient it from the outer
side toward the inner side. Its divergence at the inner vertex is
negative, so its current adds to the inner source at that vertex,
as required by the derivative hit.

## Orientation and Wick signs

In a nested face put inner vertices and edges first. With
$t=(\delta u,v)$ in inside and outside projective coordinates,
the outward sign at $\delta=0$ is $(-1)^{3b+2}=(-1)^b$ relative
to inside followed by outside. Indeed moving the outside scale
past the $3b+1$ inside coordinates and using $-\partial_\delta$
gives this sign. The grounded tree minor is block triangular.
Moving the $b$ inside cotree edges past the $2a+1$ outside tree edges
gives another $(-1)^b$. Thus the boundary form is the product of
the two S2 kernels with **positive** relative sign. For a single
internal edge put it first, followed by the remaining edges, and put
its tail and head first among the vertices. The outward sign is
positive and the unit tree pivot at the tail is positive. This gives
the S2 kernel on the contracted tree with merged vertex first.
Keeping the merged vertex in position $p$, counting from zero, would
supply a common additional $(-1)^p$ from the quotient vertex order.

For each joined tree choose the local order of the three legs at every
vertex. Let $\chi$ be the permutation sign from these concatenated
triples to the internal tail-head pairs, then the prescribed output
list and derivative list. Multiply the color tensor and boundary
equation by $\chi$. This product is independent of auxiliary choices.

* Reversing an internal edge changes both $\chi$ and the current
  orientation sign.
* Reordering vertices changes both signs by the vertex permutation.
  Reordering edges changes both the current orientation and the domain
  orientation by the same sign. Reordering two-edge-end blocks is even.
* Changing a local order affects $\chi$ and the alternating structure
  tensor by the same sign.

For a single rooted operator this $\chi$ is its
[ordered Wick sign](../wick_weights.py). Appending one test letter
for each spoke and removing paired legs gives an additional
$(-1)^{\binom{n+1}2}$ from interleaving the test letters with
their mates, cancelled by the printed left derivatives.

For the nested case use subscripts $i,o$ for inner and outer lists.
If the outer derivative in position $j$ hits the inner output in
position $k$, count both from zero. The initial operator word is
$S_oD_oS_iD_i$. Move the adjacent contraction pair to the front in
order $D_{o,j},S_{i,k}$ and leave the other slots in order
$S_i,S_o,D_i,D_o$, omitting the two contracted slots. The sign is
$$
 (-1)^{a-j+k+(b+1)(2a+2)+a(b+1)}
 =(-1)^{ab+j+k}.
$$
For the joined Wick sign begin instead with the two individual Wick
words in inner-first order, after their internal pairs. From
$S_i D_i S_o D_o$ moving that same pair to the front and producing
the same residual word gives
$$
 \chi=\chi_i\chi_o
 (-1)^{(b+2)+(b+1)+(a+2)+j+k+(b+1)(a+2)}
 =-\chi_i\chi_o(-1)^{ab+j+k}.
$$
Any further ordering of the external labels has the same sign on
both sides. Thus all nested boundaries have one common minus sign
relative to the desired operator sum, including either classical end.

At a four-valent vertex name its four flags $A,B,C,D$. Resolve the
edge with tail triple $(A,B,e)$ and head triple $(e,C,D)$, then
cyclically permute $A,B,C$. The tail-head pair is consecutive and
the three residual flag orders have identical parity. The contracted
current form, sources, input polynomial and all remaining color
factors coincide. With $g^{ij}$ the inverse metric the local sum is
$$
 \sum_{i,j}g^{ij}\left(
 f_{ABi}f_{jCD}+f_{BCi}f_{jAD}+f_{CAi}f_{jBD}\right)=0.
$$
This is Jacobi paired with $D$. All pure collisions therefore cancel
before their common scalar integral is evaluated.

Summing the closed-form boundary identity over trees with fixed,
distinct external labels counts each nested term with its correct
weight. Equivalently, on a chosen pair of representatives take every
choice of hit and every labelling and divide by the two automorphism
orders. The action on labelled cuts is free. Cutting recovers both
factors with their distinguished slots and labellings. A labelled
trivalent tree has no nontrivial automorphism fixing all leaves.
At order zero the interchange of the two output flags supplies the
classical divisor two. These observations account for all symmetry
divisors, independently of whether some physical waves are later
chosen equal. Since the pure terms sum to zero, the nested sum vanishes.
This proves the Ward equation.

## Consequence at arbitrary loop order

The same calculation gives
$\sum_{a+b=n}Q_aQ_b=0$ for every $n\ge0$ for the ordered native
operators. At fixed order the connected one-hit graph has $2n+2$
cubic vertices, $2n+1$ internal edges, $n+1$ input spokes and $n+3$
output slots. The domain has dimension $3n+1$ and the cotree form
has degree $3n$. The ratio-cube argument is unchanged. The dimension
test for a nonzero boundary still gives $3b+1$ inside edges and
$3a+1$ outside edges. The inside and outside interaction forests each
have one component by the same subset inequality. In the two sign
calculations only $a,b$ and the local slot numbers occur. The two
external factorials become $(n+1)!(n+3)!$. For $n=0$ the form is a
constant on a one-dimensional domain and the same two kinds of faces
give the classical Jacobi identity. The argument is formal in the
loop parameter, with finitely many tree types at each coefficient.
The finite census below specifically checks $n=5$.

## Finite completeness calculation

[check.py](check.py) groups the fully labelled calculation by trees
with two kinds of leaves, input and output. It checks every bridge
choice, both signs above, and the multiplicities on each cubic and
quartic shape. Here is why the enumeration is exhaustive.

For a connected vertex subset $U$ of the interaction tree let $d(U)$
count its original spokes and put $w(U)=2d(U)-|U|$. Call the tree
admissible when $w(U)\le1$ on all such subsets. This is the edge
condition proved above. Indeed a connected subtree of $k$ vertices
with $d>0$ spokes has $k-1+d$ edges and $d-1$ loops. Omitting spokes
cannot worsen the condition. Distinct components away from the root
add their inequalities. A subset with no spokes is a forest.

A tight side has total weight one. Either side of an internal edge
has weight zero or one, since the two weights sum to one and neither
exceeds one. Conversely this edge test suffices by deleting the
disjoint branches outside $U$. Root at a marked vertex. A branch of
weight one either starts at a marked vertex with no child or one
child of weight zero, or at an unmarked vertex with two children of
weight one. A branch of weight zero starts at an unmarked vertex
with a weight-one child and at most one weight-zero child. These are
exactly the two recursions of [rooted_trees.py](../rooted_trees.py).
The marked root has at most two children of weight zero. Quotienting
by the choice of marked root leaves $1,1,2,5,15,49$ types in orders
zero through five.

A joined tree has total weight zero. For an internal edge take the
two largest weights $x,y$ of connected subsets on its two sides
containing their respective endpoints. These are computed by adding
the endpoint weight and each positive maximum of the remaining
branches. Their sum lies between zero and one because the two whole
sides sum to zero and the joined subset is connected.

* Collapsing this edge increases the weight of every subset containing
  both endpoints by one. Its merged tree is admissible exactly when
  $x+y=0$.
* A nested cut requires the inner weight one and outer weight minus
  one. The new outer spoke adds two at its endpoint, so the two
  maxima must be $1,-1$, respectively. These conditions also suffice.
  This cut contributes a pure edge face as well.
* Every admissible joined tree has a nested cut. Otherwise an
  endpoint maximum of $-1$ would force a $1$ on the opposite side,
  so all directed maxima would be nonnegative. By the recursion each
  would then equal the entire side weight. They would all have to be
  zero. An interaction-tree leaf has weight $1$ or $-1$, a contradiction.
  Thus gluing the listed operators covers every admissible tree.
  Conversely gluing preserves admissibility by the same bounds.
* All three resolutions of an admissible quartic tree are admissible.
  Suppose a violating subset contains just one new endpoint. Adding
  the other endpoint alone decreases its weight by at most one. Merging the pair then increases it by one, which would violate
  the bound on the quartic tree. Subsets containing both or neither
  endpoint already satisfy the bound.

For each root of a given colored tree, sort the encodings of the
child branches recursively, including the numbers of both kinds of
external slots at each vertex. The smallest encoding over all roots
identifies the unrooted tree. The rooted stabilizer multiplies the
child stabilizers by factorials of equal branches and equal external
slots. Multiplication by the number of roots with the same encoding
gives the full automorphism order.

| Inner order | Ordered pairs | Representative hit choices | Labelled nested faces |
|---:|---:|---:|---:|
| 0 | 49 | 588 | 4,670,265,600 |
| 1 | 15 | 225 | 1,741,824,000 |
| 2 | 10 | 160 | 1,219,276,800 |
| 3 | 10 | 150 | 1,143,072,000 |
| 4 | 15 | 180 | 1,393,459,200 |
| 5 | 49 | 343 | 2,724,321,600 |
| **Total** | **148** | **1,646** | **12,892,219,200** |

The 498 admissible cubic shapes account for 6,616,209,600 labelled
trees. Collapsing every eligible edge gives 503 quartic shapes with
6,389,409,600 labellings. Resolving their four flags in all three
ways recovers exactly the same 19,168,228,800 labelled incidences,
separately in each of 1,150 pairs of cubic and quartic shapes.

## Physical bases

The calculation checks the full four-index Jacobi tensor where it
occurs in **every** common scalar coefficient. This suffices for
arbitrary color tensors on the other legs by multilinearity. The
exterior trees merely feed four vectors into that tensor. No choice
of external test vectors or numerical evaluations of periods is
used to infer a tensor equality.

Write $E_{ij}$ for a matrix unit. For the orthogonal algebra use
$E_{ij}-E_{ji}$ for $i<j$ and metric $-\operatorname{tr}/2$ on a
product. For the special unitary algebras also include
$i(E_{jk}+E_{kj})$ for $j<k$ and the traceless imaginary diagonals
with entries $i$ repeated $j$ times, then $-ij$ and zeros.
Use metric $-2\operatorname{tr}$ on a product and halve all generators
in the two-dimensional defining representation. The script verifies
anti-Hermiticity, trace, the positive diagonal Gram matrix, dimension,
the expansion of every matrix commutator in the indicated basis, and
alternation of the trivalent tensor. It contracts with the actual
inverse metric.

| Algebra | Dimension | Ordered brackets | Jacobi entries | Entries with a nonzero summand | Residual |
|---|---:|---:|---:|---:|---:|
| $\mathfrak{so}(5)$ | 10 | 100 | 10,000 | 540 | 0 |
| $\mathfrak{su}(3)$ | 8 | 64 | 4,096 | 462 | 0 |
| $\mathfrak{su}(2)$ | 3 | 9 | 81 | 18 | 0 |

Reproduce the [exact receipt](checks.json) in this directory with
Python, SymPy and NetworkX.

~~~sh
python -B check.py | diff - checks.json
~~~
