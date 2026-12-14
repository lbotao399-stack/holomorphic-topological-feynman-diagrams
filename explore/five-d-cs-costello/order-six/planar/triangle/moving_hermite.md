# Moving a corner inside the Hermite expansion

Let $\mathcal D$ be any chosen set of the [triangle disks](README.md#disk-formula)
with an even number $h>0$ of interior vertices. Write $T[i]$ for the
oriented integral of disk $i$ with the first corner move, including
$\pi^{-h/2}$. We give a series for
$$
                 \frac{2^h h!}{h}\sum_{i\in\mathcal D} T[i].
$$
It holds disk by disk, with no offsets or cancellations required
between disks. In particular one can discard a disk by its
[geometric vanishing](support.md) **before** the expansion, and
can treat the [resolved cuts](../../cartan/height.md) separately.

For the 52 irreducible disks at $h=6$, the signed contribution of
all perfect matchings, including **every** positive odd multiplicity
on the three edges, is less than $13/5$ in this normalization.
Other supports remain. This targets the direct sum of unweighted
disk integrals, different from the [static Hermite mean](hermite.md).

## The series on a moving fibre

Use corners $A=(0,0), B=(\lambda,0), C=(0,1)$ with $0<\lambda<1$.
Take $\lambda$ first, followed by the positive projective edge
variables $t$. The integral in $\lambda$ contributes $1/h$ as
in the [moving position formula](envelope.md#the-moving-position-integral).
For fixed interior positions $Y$ use the equations
$$
       G_i=\sum_a t_{ia}(Y_a-Y_i)=0
$$
with the varying corner positions included in the sum. On their
regular locus this gives an $h$-dimensional fibre, oriented so the
fibre followed by the two position blocks gives the original order.
Where the position differential drops rank the original top form
vanishes. All full rank charts can be treated by ordinary changes
of variables, using an exhaustion and disjoint measurable pieces.

Use the [Hermite multiplicities](hermite.md#formula) $q_{ij}$
on interior edges, with all degrees $d_i$ odd, and put
$$
 m_i=\sum_a t_{ia},\qquad P_{ij}=t_{ij}/m_i,\qquad
 r_i=\prod_{j:q_{ij}>0} P_{ij}^{q_{ij}/2},\qquad
 a_q=(2/\pi)^{h/2}\frac{\prod_i(d_i-2)!!}{\prod_{ij}q_{ij}!}.
$$
Here $(-1)!!=1$ and the denominator counts edges once.
Average over independent uniform positions in the unit triangle
and sum over all $h!$ assignments to each disk. With $\sigma(T)$
the [disk orientation](tri.py), the answer is
$$
 \boxed{\displaystyle
 (-1)^{h/2}\,\mathbb E_Y
 \sum_T\sigma(T)\sum_q a_q
          \int_{\text{moving fibre}}dr_1\wedge\cdots\wedge dr_h .}       \tag{1}
$$

Indeed use the edge Gaussian field of the
[moving bound](envelope.md#the-multiplicity-in-1). Its density at
zero times the conditional alternating derivative is
$(4\pi)^{-h/2}\rho_h$. Hence the normalized form $\pi^{-h/2}\rho_h$
is obtained by differentiating the expectation of the product of
signs once in each row argument and alternating. The $h$ sign
derivatives supply $2^h$. To justify this locally, first add to
each row an independent fixed Gaussian of variance $\epsilon>0$,
as in the [Gaussian derivation](hermite.md#gaussian-derivation).
On every compact positive chart the grounded covariance at
$\epsilon=0$ is positive definite. Thus the density and the
conditional derivative moments extend continuously to zero
variance. The normalized covariance has off-diagonal entries
$-\sqrt{P_{ij}P_{ji}}$. The nonnegative matrix of their absolute
values with zero diagonal has spectral radius less than one.
Indeed its largest eigenvalue is below one by positive definiteness
of the normalized covariance, and bounding the quadratic form by
the one on absolute vectors bounds the negative eigenvalues too.
The Gaussian Taylor series and all needed derivatives therefore
converge locally through $\epsilon=0$. Its alternating derivative
gives the wedges in (1). Finally, $2^h$ converts position volume
to the uniform probability law and $h!$ comes from all labelings.

## Variation and tail

Let $k(T)$ count interior neighbors of $B$ which are not neighbors
of $A$. In [the absolute variation argument](laplace_tail.md#absolute-variation-without-counting-nonlinear-roots)
use the same row maxima on the full unit triangle. The actual rows
are feasible since all omitted neighbors, including $B$, belong to
that triangle. Slack can now vanish. The derivative estimate extends
to slack zero by continuity, since its term
$-A z_0\,d\log z_0$ means $-A\,dz_0$ with the row exponent $A$ of
that argument. Equivalently a slack coordinate identically zero on
a chart has zero differential. Regular changes of variables with
such a coordinate see no boundary values except on a null set.

Each choice of one ratio per row leads at fixed position and ratio
values to $3h$ homogeneous linear equations in $3h$ edge variables,
including the $G_i$. Denote their matrix by $L(\lambda)$. Clear
row denominators with $m_i$. The scalar equation of a row has
the same coefficient on every attached boundary edge because
the numerator, apart from a multiple of $m_i$, uses interior
edges only. Thus whenever both $A,B$ are attached to the same
interior vertex, subtract the $A$ column from the $B$ column to
extract a factor $\lambda$. The remaining determinant has degree
at most $k(T)$.

A regular solution has rank $3h-1$ at fixed $\lambda$, with the
lengths determined up to scale. In fact, fixing the first length
at one, the joint derivative has columns $L't$ followed by all
columns of $L$ except the first. Its determinant equals
$\partial_\lambda\det L$ at the root by multilinearity and
$Lt=0$. The mean rows in this test are the two position derivative
blocks multiplied by the positive definite grounded matrix,
as follows by implicit differentiation. The regular roots
are therefore simple. There are at most $k(T)$, also when
the determinant is identically zero, in which case there are none.
This replaces the single-preimage bound in the variation argument.

Consequently the absolute tail with some $q_{ij}\ge2^N$ is at most
$$
       \frac{\max_{T\in\mathcal D} k(T)\,B_h\,2^{-5N/2}}
                      {1-2^{-5/2}}
$$
for a nonempty set, with the same $B_h$ as in the
[Laplacian estimate](laplace_tail.md). Indeed all the integrated
row maxima and graph sums apply unchanged. This proves the
required absolute convergence, including after integration in $Y$.

## Signed root test on a matching

For a matching let $j(i)$ be the mate of $i$ and write
$p_i=P_{i,j(i)}$. The wedge in (1) now counts regular roots with
row measure $d(p_i^{q_{i,j(i)}/2})$. Use $L(\lambda)$ with row
triples
$$
       t_{i,j(i)}-p_i m_i,\quad G_i^x,\quad G_i^y .
$$
Regrouping the three separate row blocks costs
$(-1)^{3\binom h2}=(-1)^{h/2}$, cancelling the Hermite sign.
Thus a contributing solution counts with sign
$\sigma(T)\operatorname{sgn}\partial_\lambda\det L$.
At most $\lceil k(T)/2\rceil$ solutions count positively. Between
two simple roots with the same derivative sign there is another
zero, irrespective of feasibility at that zero.

At order two the two disks with $k=0$ contribute nothing. On
the other disk vertex 3 sees all corners and vertex 4 sees $B,C$.
For $i=3,4$ the residual points
$$
                     X_i=\frac{Y_i-p_i Y_{j(i)}}{1-p_i}
$$
must lie in the unit triangle. For generic interior residuals set
$s(X)=X^x/(1-X^y)$. Exactly one labeling has $s(X_3)<s(X_4)$.
It gives the unique root $\lambda=s(X_4)$, using the barycentric
weights of $X_3$ and the two weights on $BC$ of $X_4$, scaled
to agree on the common edge. The sign is negative. In edge order
$03,13,14,23,24,34$ take the gauge $t_{34}=1$, with radial sign $(-1)^5$. Moving the
$\lambda$ column past five columns costs a minus, and rearranging
the remaining columns to $03,13,23,14,24$ costs another minus.
The first local determinant has sign $-1$ from the scalar row
$-p_3$, and the second, on $14,24,\lambda$, equals
$p_4 t_{14}>0$.
The disk itself has $\sigma=-1$. Thus (1) is minus the
[two-position box mean](hermite.md#all-integrated-coefficients-at-two-positions)
$1/5$, giving $T_2(1)=-1/20$.

## A rooted tree at a positive derivative

We now use $h=6$ and only the irreducible disks. In the expansion
of $\partial_\lambda\det L$, choose the differentiated edge $rB$.
Assign three edge columns to each interior endpoint as in the
[alternating expansion](matching.md#an-alternating-determinant-and-its-surviving-forests).
The differentiated column is assigned to $r$. Multiply each
local determinant by $m_i$ and expand it as a sum over predecessors
$x$, with weight $t_{ix}$. For assigned neighbors $a,b,c$, write
$w=(x,a,b,c)$. The local alternating factor is
$$
  \sum_{\ell=0}^3(-1)^{1+\ell}
         {\bf1}_{w_\ell=j(i)}[w_0\cdots\widehat w_\ell\cdots w_3],
$$
where the bracket is the determinant of columns $(1,Y_j^x,Y_j^y)^t$.
This follows from $m_i p_i=t_{i,j(i)}$ and
$m_iY_i=\sum t_{ix}Y_x$. At the differentiated edge use column
$(0,1,0)^t$ and indicator zero.

A predecessor equal to an assigned neighbor gives zero, except
for the differentiated column at $r$. Every surviving predecessor
is therefore an interior vertex to which the predecessor edge was
assigned, or the actual $B$ at $r$. Cycles cancel by reversing
the cycle assignments and predecessors. For a cycle of length
$d$ this permutes $d$ columns cyclically and makes $d$ local
transpositions, giving sign $(-1)^{d-1}(-1)^d=-1$. The weight
product is unchanged. This is an involution by taking the cycle
with least vertex label. The remaining terms have a tree directed
toward $r$, whose predecessor must be $B$.

Thus the differentiated column can be replaced by $-A/\lambda$
in homogeneous coordinates, because its $B/\lambda$ part repeats
the predecessor. If $A$ is assigned to $r$ this term vanishes.
All other surviving terms after multiplying by $\lambda$ are
products of positive lengths and six triple determinants, with the
following signs included.

* Use the disk sign and the sign of concatenating the assigned
  column lists in interior order.
* Negate for the replacement of the differentiated column.
* Each local list contains the mate exactly once. Remove it with
  factor $(-1)^{1+\ell}$ for its zero-based position $\ell$.

The [generator](moving_hermite.py) retains a candidate only if
some such product can be positive. To verify the expansion
independently in the code, at $\lambda=1$ take
$t_e=1+((e+2)^3+7e\bmod 103)$, with the entire sum inside the
modulus and zero-based edge indices. Solve the grounded mean
equations and take the actual matching ratios. Compare the sum of
all signed weighted trees with
$\sigma(\prod_i m_i)\,\partial_\lambda\det L$ by directly replacing
each possible differentiated column. Scaling each position by
$\det M$ contributes the same $(\det M)^{12}$ to both sides.
All 200 disk-matching tests are nonzero and agree.

## Moving solutions that cannot coexist

The [sweep](envelope.md) uses the horizontal order of the labels
as seen from $C$. Number them $1,\ldots,6$ by increasing
$Y^x/(1-Y^y)$ and use $0,7,8$ for $A,B,C$ in this paragraph.
In that order a triple through $C$ has fixed orientation.
The moving bits $[i,j,B]$ for $1\le i<j\le6$ can only change
from negative to positive as $\lambda$ increases over the
admissible interval. Indeed at $\lambda=Y_j^x/(1-Y_j^y)$
the sign is negative and the determinant is affine. A face of
a positive solution must be positively oriented. For fixed
generic positions exclude threshold targets whose regular roots
occur on a crossing. This is a null set by change of variables
on the regular locus, since the crossing equation pulls back to
a nontrivial collinearity condition. Equivalently the crossing
triple is analytic in the original positive lengths. If it were
identically zero on an open set, the rooted expansion still works
by retaining only nonzero brackets, but a moving sweep would then
need a boundary convention. Here any three vertices have disjoint
paths to the three boundary labels by three-connectivity of the
spherical triangulation, so the limiting argument of the
[support rule](support.md#an-internal-scale-direction) excludes this.

Enumerate the endpoint sign states of the sweep. At each state
admit the candidates passing the faces and the positive-tree
test. In increasing mask order also retain all candidates of
any preceding state differing by changing a single moving
negative bit to positive. For each candidate record the union
of possible positive bits and the union of possible negative
bits over the states at which it was admitted. The actual motion
is included because for generic positions no two crossings are
simultaneous. This procedure allows extra paths. The position
order and the face and tree tests use the same labeling throughout.

Each solution requires $X_i$ as above in the strict interior of
the hull of the neighbors of $i$ except its mate. Every vertex
has degree at least four, as a degree-three vertex would give
a separating triangle. All residual coefficients are positive.
Use each of the 36 lines through two of the nine fixed positions,
including $B(1)$. Test whether all neighbors of the residual
hull lie in a single closed half-plane. In deciding the side
containing $B(\lambda)$ use the recorded bit unions. For lines
through $B(1)$ use $0<\lambda<1$ directly. Discard an asserted
side if a recorded possibility crosses the line. A supporting
line requires $X_i$ strictly on the indicated side. Opposite
requirements at the same label therefore exclude coexistence
at fixed positions and matching ratios.

There is an additional exclusion when $k(T)=1$. Take two disks
with identical boundary edges differing by a single interior
flip, with the same matching. Here a single changed interior
edge between irreducible disks suffices. Every three-cycle of
the spherical completion is facial, so deleting that edge
removes exactly two triangles from the common face list.
The remaining triangles form the same disk on both sides,
oriented by the common outer face. Its complementary quadrilateral
has just the two diagonal choices. At every common neighbor of $A,B$
replace the two lengths by
$t_A+(1-\lambda)t_B,\lambda t_B$. This preserves both equations
at the fixed endpoint $B(1)$ and has positive determinant.
At the only remaining neighbor of $B$ replace $\lambda$ by
$u=\lambda t_B$, keeping $t_B$ and using $u$ for the horizontal
term. Fix that distinguished $t_B=1$ as the same gauge on both
disks. All equations are now affine in the remaining variables.
Put the flipped column in the same position in both lists.
At two positive regular solutions the two derivative determinants
would have the same sign by Cramer's rule, since the differing
coordinates are positive and the right hand side and other columns
agree. The [flip orientation](join.md#single-edge-faces) gives
opposite disk signs. Thus both solutions cannot count positively.

## The bound on 52 disks

For each matching make $\lceil k(T)/2\rceil$ copies of every
remaining candidate. Partition them into classes of pairwise
incompatible copies by the [packing rule](hulls.md#three-incompatibilities),
taking the first available index on ties. Copies of the same
disk are compatible. Each class contributes at most one positive
root at fixed $Y,p$. Let $F_m$ be the number of classes for
matching $m$. Empty matchings have count zero.

Each root requires the full-triangle bound
$p_i\le b_{ij}=\min_a(Y_{i,a}/Y_{j,a})$ using the three
barycentric coordinates and $j=j(i)$. The [pair integral](matching.md#averaging-the-target-boxes)
therefore gives the signed matching upper bound
$$
 \mathbb E\sum_m F_m \prod_{ij\in m}
                  \frac2\pi\arcsin\sqrt{b_{ij}b_{ji}}
 \ \le\ \sqrt{15 J^3\,\mathbb E\sum_m F_m^2},
 \qquad J<61396825/10^9 .
$$
This sums the entire odd multiplicity series. The second
inequality uses Cauchy–Schwarz with all fifteen matchings.
The three pairs of each matching are independent **before**
sorting the positions. Sorting does not alter the sum of squared
box products over all matchings.

For each endpoint state $s$ write $V(s)=\sum_m F_m^2$. Let
$L(s)$ be the linear combination of the eleven
[area counts](ternary.md#exact-certificate) with coefficients
in the driver. The [checker](moving_hermite.cpp) tests all
330,948 states grouped into 55,239 corner orbits. It gives
$$
 1000\sum_{\text{six corner orders }s'}V(s')-6L(s)
        \le -11394680,\qquad
 \mathbb E L=1202457049/315 .
$$
The six endpoint laws agree by affine symmetry of the triangle.
This averages the six bounds over the whole position space,
without identifying the signed counts at a fixed set of positions.
It follows that
$$
 \mathbb E V\le\frac{604236349}{315000},\qquad
 \boxed{\displaystyle H_{\rm moving,52}<\frac{2580553}{10^6}} .
$$
Here $H_{\rm moving,52}$ denotes just the perfect-matching part of
(1) on these disks. The [receipt](moving_hermite.json) can be
reproduced with Python-FLINT, NumPy and a C++17 compiler.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B moving_hermite.py | cmp - moving_hermite.json
~~~
