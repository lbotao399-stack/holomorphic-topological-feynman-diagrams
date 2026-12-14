# Planar cubic phase and the sixth leading rank

For the original commutative five-dimensional theory the highest rank
powers of the odd cubics are determined by the even ones at **every**
order. In particular, in the normalization below,
$$
 \boxed{k_7^{\rm top}-k_6^{\rm top}
     =\frac{50851}{40824000}-\frac{130727}{1114767360}\pi^2.}
$$
The seventh-order identity leaves the sixth coefficient free.
An independent choice of all four momenta reduces the sixth leading
rank to **68 ordinary evaluations on 58 graphs and one mixed evaluation**.
The new formula includes the exact lower-order terms on these momenta
and the nine available planar bare kernels. It gives the strict bound
$|k_6^{\rm top}|<38/1000$. Neither this bound nor the phase fixes its value.

[Phase test](phase.json) · [Fourth-loop insertions](squares.json) · [Sixth-order table](detector.json) · [Bounds](volume.json) · [Rank test](obstruction.json)

## 1. The coefficient multiplying one cyclic word

Set $\mu=\epsilon\pi\nu$ and $b=a/(N\sqrt{\mu})$, so $b^2=-1/4$.
Divide an even cubic of order $n$ by $\mu^{n/2}$ and an odd cubic by
$a\mu^{(n-1)/2}$, stripping in each case the usual momentum determinant
power and the commutator or anticommutator trace. Denote the coefficient
of $N^n$ for even $n$, respectively $N^{n-1}$ for odd $n$, in the
remaining polynomial by $k_n^{\rm top}$. Thus $k_0^{\rm top}=k_1^{\rm top}=1$.
For a formal variable $z$ write
$$
 F(z)=\sum_{j\ge0}k_{2j}^{\rm top}z^{2j}
        + b\sum_{j\ge0}k_{2j+1}^{\rm top}z^{2j+1}.
$$

At formal order $n$ take the single-trace quartic coefficient of
$N^n$ after dividing by $\mu^{n/2}$. A graph with $\ell$ geometric
loops has vertex orders summing to $n-\ell$. The [rank bound](../tensor/even.md)
at those vertices leaves at least $\ell$ powers of rank to be supplied
by the contraction. On a positive-loop graph every edge is a nonbridge.
If the first scalar term in the inverse pairing is taken, deleting
that edge keeps the graph connected. After $r>0$ such cuts the
ribbon has at most $r$ components, hence at most
$2r+\ell-1-r$ boundary circles. Subtract one nonempty circle and the
$r$ inverse powers of rank. The maximum is now $\ell-2$. On the tree
the scalar correction makes two separate traces. Thus the desired
power uses no scalar term and only top powers at the vertices.
With no cuts, the empty circles contribute $\ell-2g$ powers for a
ribbon of genus $g$ with one nonempty circle. Exactly genus zero
contributes.

Choose any cyclic ordering at each trivalent vertex. If the incoming
momenta in that order are $k_1,k_2,k_3$, put
$\omega_v=[k_1,k_2]$, with brackets the two-by-two determinant.
Momentum conservation makes the choice of starting slot immaterial.
The reversed word has the opposite sign for an even interaction and
the same sign for an odd one. Its generating function is therefore
$-F(-z\omega_v)$ in terms of the original ordering. Equivalently use
the bare ribbon sign and $F(z\omega_v)$ computed in the chosen cyclic
order. This assertion includes vertices carrying an external slot.
In the contact formula holomorphic derivatives multiply the shifted
edge currents. Their mutual Gaussian contractions vanish, so the
same flows are used at every vertex.

For a planar ribbon with external word $w$ on one boundary,
$$
 \sum_v\omega_v=\sum_{i<j}[p_{w_i},p_{w_j}].
$$
To prove it, assign any balanced polygon the right-hand side, invariant
under cyclic permutation. At three slots it is the left-hand
determinant. Contract a spanning tree by gluing polygons on pairs of
opposite momenta. The cross contribution between the two lists is
the determinant of opposite total momenta, hence zero. The remaining
chords in the joined polygon are noncrossing by planarity. Every
chord has all external letters on one side, since all external
letters are on one final boundary. On its other side all internal
letters occur in opposite pairs. Removing the endpoints thus preserves
the polygon sum. Removing all chords proves the identity for every
conserved flow, without the voltage equations.

Consequently the common factor
$\exp(bz\sum_{i<j}[p_{w_i},p_{w_j}])$ pulls out of the full
single-word equation if $F(z)=\exp(bz)A(z)$.
In this argument $z$ counts the vertex powers and the graph also
carries $z^\ell$. The common factor has constant coefficient one.
All orders satisfy the [original local equation](../../../../notes/5d-cs-all-orders/sections/all_orders.tex).
Now $A(0)=1$, $A'(0)=0$. If all lower odd terms of $A$ vanish,
only the tree linear in its next odd term can enter that odd order,
since $\ell$ is even. The original determining differential is
$2^n-2\ne0$ for odd $n\ge3$. This proves by induction
$$
 A(z)=A(-z),\qquad
 \boxed{\ \sum_{j\ge0} k_{2j+1}^{\rm top}z^{2j+1}
     =\frac{\tanh(bz)}{b}\sum_{j\ge0} k_{2j}^{\rm top}z^{2j}\ }.
$$
The first multipliers are $1,1/12,1/120,17/20160$. Substituting
$k_2^{\rm top}=-3/20$ and
$k_4^{\rm top}=4216/212625-130727\pi^2/92897280$ gives the
seventh-order formula and checks the [fifth-order coefficient](../../order-five/README.md).
This uses a factorization of the original planar ribbon sum.
There is no identification with a different classical coupling.

The [checker](phase.py) reconstructs the planar rotations of the ten
trivalent core vertices and inserts the four marked vertices on every
eligible single boundary. It recovers exactly the leading words and signs
of the 4,420 original color records. On all 136 resulting ribbons it
adds an exterior vertex for the sources, solves conservation with nine
free flows and checks all 36 independent exterior products. Both
ordinary and reversed cyclic words are included.

## 2. A paired-source detector

Keep the four matrix units of the [original detector](../README.md)
in cyclic order. Take the four momenta in order to be
$$
 (1,0),\quad(-1,0),\quad(0,1),\quad(0,-1).
$$
In the [matching formula](../tensor/README.md) these give
$(x,y,z)=(0,1,-1)$ and $(U,V,W)=(4,0,0)$. Only the opposite-slot
matching two contributes to word $0123$. Its differential is $2$,
and the other three columns vanish. The sign and divisor are
independently recovered in [the detector code](detector.py) by
summing the ordered trees. This choice is valid because the
local equation holds on all balanced inputs.

At geometric loop number four the first two terms in the external
polygon sum cancel the remaining terms, or equivalently
$[p_0,p_1]+[p_2,p_3]=0$. Thus on every leading planar flow
$$
 \sum_{v<w}\omega_v\omega_w=-\tfrac12\sum_v\omega_v^2.
$$
The two physical weights $-3/20$ and $-1/4$ reduce to a single
multiplier $-1/40$ of the square sum. The [replay](squares.py) integrates
both terms separately on the new inputs using the original
[quadratic worker](../quadratic/README.md). Exactly graphs
0, 3, 12, 16, 23, 35 of the fifty have leading colors.
The relation passes on each, in both rational channels.
It is a check after restoring signs and automorphism factors.
The trees and the theta terms use the archived all-input polynomials
and reproduce the negative of the known rank-six differential
column after division by two.

At six loops each graph has at most three modes, indexed by the
partner $i$ of slot zero receiving its opposite momentum.
For $(i,j,k)$ a cyclic permutation of $(1,2,3)$ choose slot momenta
$0,i,j,k$ equal respectively to the four vectors displayed above.
The eight assignments in a mode differ by determinant-one or
determinant-minus-one changes of coordinates. The determinant acts
to the sixth power. Write $m_j$ for the coefficient of $N^6$ on
either oriented single word having $j$ opposite zero. Four permutations
are even with opposite slot $j$, and four odd with opposite slot $k$.
The signed sum is $4(m_j-m_k)$ before the automorphism divisor.
Two opposite momenta on one chain kill its two splitting columns.
The script also groups by the signed automorphisms on original
edges, checking the transported weights explicitly.

Let $K_i(p)$ be the geometric integral with source indices $p$ in
original slot order, in the [signed convention](../k4/original.md)
including the three factors $-1/2$ but before the common heat factor.
Let $I(\alpha)$ be the [mixed scalar integral](../six-core/two.md)
in the order of the nine edges of graph 383. Take the two arrays
from [detector.json](detector.json), namely
$[i,p,c]$ from the residual field and $[2\alpha,d]$ from the mixed rows.
They include the differential divisor and symmetry factors. Then
$$
\begin{aligned}
 k_6^{\rm top}={}&
 \frac{8602159457472377}{741451366656000000}
 -\frac{45836126184031}{41319521058816000}\pi^2
 -\frac{694295727959}{88148311592140800}\pi^4\\
 &+\frac1{\pi^3}\sum_{68\ {\rm rows}} c K_i(p)
  +\frac1\pi\sum_{405\ {\rm rows}} d I(\alpha).
\end{aligned}
$$
The nine solved planar terms use graphs 0, 4, 25, 35, 41, 2261, 2270,
4084 and 4316, with all-input data from the [ladders](../ladders/README.md),
[tetrahedra](../k4/README.md), [single arms](../six-core/single.md)
and [linked graphs](../links/repeated.md). The common polynomial row
$[a,b,\ldots]$ carries $[p_0,p_1]^{6-a-b}[p_3,p_2]^a[p_0,p_2]^b$
in its stored source order. The conversion is checked on all 24
old assignments of each of the eight nonladder terms. The mixed rows
are exactly the expansion of $K_{383}(0,2,3,1)/(2\pi^3)$.
The total of 68 ordinary assignments replaces 221 on the original
detector for this rank alone. This change does not remove a graph
from the census or evaluate a new six-loop period.

## 3. A uniform bound for the remaining sum

Use the planar face adjacent to all legs as exterior. The six
interior face boundaries give an integral cycle basis. For example
the complement of a primal spanning tree is a dual spanning tree,
and restricting those boundaries to its edges gives a reduced tree
incidence matrix of determinant $\pm1$. The current across each
edge is the difference of the coordinates assigned to the two
faces. On the exterior use a different value on each arc between
consecutive marked legs. The change when passing a mark is its
momentum, with global sign fixed by the orientation. This gives
conservation at every primal vertex. The voltage equations make
the six unknown interior face points harmonic with positive
conductances equal to the original resistances.

For every retained mode the cumulative exterior values visit three
vertices of a triangle of area $1/2$, with a repeated corner. The
[volume code](volume.py) constructs the arcs directly from the ribbon.
Map the three corners to $A=(0,0),B=(1,0),C=(0,1)$ in any order.
The absolute Jacobian on the twelve current coordinates is one.
Harmonicity puts each interior point $(x_i,y_i)$ in the triangle.
Use $r_i=x_i+y_i$ and $s_i=x_i/r_i$ away from null sets.
Then $r$ is harmonic with boundary values zero at $A$, one at $B,C$.
The quotient $s$ is harmonic with conductances $t_{ij}r_i r_j$,
since its equation is $r_i$ times the equation for $x$ minus $x_i$
times that for $r$. The arcs at $A$ disappear, while $C,B$ have
values zero and one respectively.

In any strict ordering of six values of a harmonic coordinate
every interior vertex needs both a smaller and a larger neighbor,
allowing the active boundary neighbors. Equalities are null for the
twelve-dimensional volume. If $a,b$ orderings pass these tests for
$r,s$ respectively, then the chord volume is at most
$$
 \frac{ab}{2^6(6!)^2}.
$$
Indeed the volume element is $\prod_i r_i\,dr_i\,ds_i$ and each
of the $6!$ orders in each coordinate has equal measure. We use
the smallest of the bounds from the three choices of $A$.
The [Gaussian-section estimate](../logarithmic/count.md)
bounds $|K_i|/\pi^3$ by this chord volume, including for graph 383.
Summing with absolute weights gives
$$
 \left|k_6^{\rm top}-
   \left(\text{three explicit terms in Section 2}\right)\right|
 \le \frac{1241837}{33177600}.
$$
Alternating rational bounds on the two inverse tangents in
$\pi=16\arctan(1/5)-4\arctan(1/239)$ put the three explicit terms
between $-114/10^6$ and $-113/10^6$. The resulting interval still
contains zero.

## 4. Limit of purely color-based tests

The [rank replay](obstruction.py) verifies that **all 23** graphs
in the sharp [tensor minor](../tensor/rank.json) are among the
ordinary unresolved graphs after the linked sectors. Their
alternated color and momentum densities at unit lengths span the
entire 23-dimensional space. The three differential columns
at $N^2,N^4,N^6$ belong to this space. Thus any linear evaluation
that annihilates every unresolved graph pointwise also annihilates
each of those columns. This remains true after any linear
combination of substitutions, extraction of Laurent coefficients
or evaluation on singular families regular after summation.

In particular using the supertrace on matrix superalgebras for
the bare vertices just substitutes the superdimension for each
empty circle and the graded cyclic words for the external traces.
The rank sign on each circle follows by closing the identity strand,
and crossings give the graded permutation signs. These operations
are linear on the formal trace polynomial. The bare commutator also
kills every central letter and every internal scalar correction.
Consequently adding a decoupled trace cannot supply such a
pointwise test either. The argument allows no conclusion about
relations that depend on actual integration, or identities using
different geometric data. The Moyal factor in Section 1 leaves
the even series unconstrained by **odd planar parity alone**.

## Reproduction

Run in this directory with the existing calculation dependencies and
one thread. The final command takes the stream from the
[repeated cuts](../links/repeated.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B phase.py | cmp - phase.json
python -B squares.py | cmp - squares.json
python -B detector.py | cmp - detector.json
python -B volume.py | cmp - volume.json
python -B obstruction.py /tmp/htf-repeated-pass.jsonl | cmp - obstruction.json
~~~
