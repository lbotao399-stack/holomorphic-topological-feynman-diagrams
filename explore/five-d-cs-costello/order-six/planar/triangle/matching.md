# All multiplicities on the fifteen perfect matchings

In the [Hermite expansion](hermite.md#formula) for $\mathbb E C_6$, let
$H$ be the sum over all supports which are perfect matchings of the
six interior labels. Each of the three edges may have **any positive
odd multiplicity**. We prove the signed upper bound
$$
                         H<\frac{17}{10}.
$$
This accounts for the whole contribution of supports of size three.
A sign determination by the [constant term](chambers.md#order-six)
would still need control of larger supports. In particular this bound
is one-sided and applies before division by $46080$.

## Counting matching roots

Fix generic interior positions $Y$ and a matching, and write $j(i)$
for the mate of $i$. Use the variables and positive offsets $D_i$
of the Hermite calculation, writing $p_i=s_{i,j(i)}^2$. At each
labelled triangulation containing the matched edges solve
$$
 t_{i,j(i)}-p_i(m_i+D_i)=0,\qquad
 \sum_a t_{ia}(Y_i-Y_a)=0,\qquad m_i=\sum_a t_{ia}.
                                                               \tag{1}
$$
These are 18 linear equations in 18 lengths. Keep only positive
solutions. For generic $p$ every solution is regular by the
[linear count](hermite.md#evaluating-a-term-by-linear-systems).
The target variables have continuous laws. There is at most one
solution per triangulation. The sign including the overall Hermite
minus is the **positive** determinant convention
$$
 \sigma(T)\ \operatorname{sgn}\det
 \left(\frac{\partial\big((f_i,g_i^x,g_i^y)_{i=1}^6\big)}
                   {\partial(t_e)_{e}}\right),
                                                               \tag{2}
$$
where $f_i$ is the scalar equation in (1) and $g_i$ the vector
equation. Indeed regrouping the three separate row blocks into
six triples costs $(-1)^{3\binom62}=-1$. We use internal edges in
the order of [diags](tri.py). All six factorial assignments are
included. The changes from relabelling the interior in (2) cancel
between $\sigma$ and the row order.

The signed sum over triangulations at fixed $Y,p$ is unchanged by
varying the positive offsets. Here are details of the degree argument.
Use the oriented cones of [the sign law](chambers.md#the-oriented-fibers)
with radial vector first. The map $t\mapsto (t_{i,j(i)}/(m_i+D_i))_i$
on these cones agrees on every flip, where the cone orientations
including $\sigma$ cancel. A flip deleting a matched edge maps to
a zero target coordinate, so that face is irrelevant for $p>0$.
The possible inactive faces also have zero target coordinates.

For almost every target the preimages stay in a bounded region as
$D$ varies on a compact positive path. Indeed an escaping sequence
would after normalization give a nonzero limiting stress on a subset
of active labels. A label is active when it meets a positive limiting
edge. By (1) these labels are unions of matched pairs. If there
are $a$ of them there are at most $3a$ positive edges by planarity
after adding the exterior sides. The mean rows on this edge set have
rank $2a$ by the same genericity as in the sign law. The normalized
limit thus has at most $a-1$ parameters. It would determine all $a$
active targets by the ratios $t_{i,j(i)}/m_i$, a null condition.
Only finitely many edge sets occur. This reasoning also works for
bounded paths tending to a nonnegative offset. Thus on compact
positive paths the oriented degree is invariant, by truncating the
cones away from zero and infinity. Equivalently one can use the
chains of their images along the path. Their only unpaired
boundaries miss $p$. The Jacobian of the ratio map has the sign
used in (2), with positive row denominators removed.

For each label $l$ take $D=e_l+\epsilon\mathbf1$ along a sequence
of positive $\epsilon$ tending to zero. We need regularity only at
the countably many sampled offsets and the original ones. For
fixed $Y,p$ the matrix in (1) is constant, so a contributing solution
is affine in $\epsilon$ and has stable positivity for small
$\epsilon$. Singular systems have no positive solutions at the sampled
offsets for almost every target. The limiting active set $A$ contains
$l$ and consists of matched pairs. Again the mean equations leave
at most $a=|A|$ degrees, now without normalizing. Unless there are
exactly $3a$ positive limiting edges the active ratios would again
give a null set of targets. Hence the active edges form a full
triangulation. The other labels are grouped in its triangular faces,
each such group a union of pairs since matched edges cannot cross
the active edges. In the full disk these groups are strict interiors
of separating triangles. The replay allows every complement of
disjoint such groups, including the whole label set.

## An alternating determinant and its surviving forests

Expand (2) in three-column minors in vertex order. Each edge is
assigned to one of its interior endpoints, three to each label.
Retain the sign of the concatenated column lists in edge order.
For edges assigned at $i$ write $a,b,c$ for their other endpoints.
Let $[abc]$ denote the determinant of the three columns
$(1,Y_a^x,Y_a^y)^{\mathsf T}$ and its two analogues. The local
minor multiplied by $m_i+D_i$ is
$$
  \sum_{x\ {\rm adjacent\ to}\ i} t_{ix}\,B_i(x,a,b,c)
    +D_i B_i(i,a,b,c),
$$
where
$$
 B_i(x,a,b,c)=
 -\mathbf1_{x=j(i)}[abc]
 +\mathbf1_{a=j(i)}[xbc]
 -\mathbf1_{b=j(i)}[xac]
 +\mathbf1_{c=j(i)}[xab].
$$
Indeed the first row before clearing is $\mathbf1_{a=j(i)}-p_i$
and its analogues. Use (1) for $p_i$ and
$\sum_x t_{ix}Y_x=m_iY_i$ for the other rows. The displayed
four-column expression is alternating. A summand with $x$ one of
the assigned neighbors vanishes. All other summands have just one
indicator equal to one if they survive.

Choose a term at each label. Call $x$ its predecessor, with the
$D_i$ choice giving a root. A nonroot uses an edge assigned to the
predecessor, so that vertex is interior. Any cycle of length $r>1$
cancels. Reverse the assignments on that cycle and also reverse
the predecessor cycle, retaining all other choices. Each cycle
vertex swaps the predecessor with the neighbor on its assigned
cycle edge, at cost $(-1)^r$ altogether. The column permutation
of those edges costs $(-1)^{r-1}$. The edge-weight product is
unchanged. Reversing the cycle containing the least cyclic label
makes this a fixed-point-free involution. Thus only rooted forests
remain.

Along the limiting solution above, the product of the six
denominators has leading order exactly $\epsilon^{6-a}$ since
each inactive label still has offset $\epsilon$. The determinant in
(2) is independent of $\epsilon$. Each inactive factor uses at least
one power of $\epsilon$. Consequently at least one forest with
the desired sign must use only active predecessors at active
labels and have **exactly one active root, $l$**. This necessary
condition includes cases with smaller scales in several triangular
faces. No assumption of a single connected nonzero scale is made.

The [Python code](matching.py) lists these candidates using only
the sign of $\sigma$, the edge permutation, the indicators above
and six triple signs. It uses all $6,670$ disk-matching choices
before assigning labels, and $79,966$ forest terms. The test for
each pivot keeps only the possibility of a positive term. One
such term need not make a disk positive.

## Packing opposite signs

Two candidate disks differing by a single diagonal flip cannot
both have a root of positive sign at the same $Y,p,D$. Their
common matched edges are retained. On the union of their edges the
linear system has one additional column. If both roots exist the
solution set is a line since either square matrix is invertible.
The segment between them has all common coordinates positive.
At its two ends the respective missing coordinates vanish with
opposite derivatives along the line. Put the differing edge first
in each square determinant and use identical orders on the common
edges. The signs of the two bare determinants are then equal,
since the kernel direction has opposite components in those
two columns. The [flip rule](join.md#single-edge-faces) gives
opposite $\sigma$ in these edge orders. This proves the assertion.
Here two straight-line triangulations differing by just one edge
are a flip pair, since the same quadrilateral remains after deletion.

For each matching, pivot and position order type form the list of
positive candidates. From its size subtract the number of disjoint
flip pairs selected by the [integer checker](matching.cpp). It
takes a vertex of least positive remaining degree and then a
neighbor of least remaining degree, breaking ties by the edge
bit mask. Only disjointness of the selected pairs is needed.
Take the minimum over the six pivots and denote it by $F_m$ for
matching $m$. The degree invariance proves this is an upper bound
on the signed count at almost every target. In particular the
minimum does not assume the *unsigned* counts are equal.

## Averaging the target boxes

Write $Y_{i,a}$ for the three positive barycentric coordinates
of $Y_i$. By (1) every solution satisfies
$$
 0<p_i\le b_{ij}=\min_a\frac{Y_{i,a}}{Y_{j,a}},\qquad j=j(i).
$$
Each exponent $q=2n+1$ on an edge gives target probability at
most $(b_{ij}b_{ji})^{q/2}$ on its two orientations. Its Hermite
coefficient is $(2/\pi)\binom{2n}n/(4^n(2n+1))$. The product of
the three factors summed over the odd multiplicities therefore
gives
$$
 H\le\mathbb E_Y\sum_m F_m\prod_{ij\in m}
            \frac2\pi\arcsin\sqrt{b_{ij}b_{ji}} .
$$
This uses the upper bound on the signed count inside the box
and zero count outside it. For any fixed matching the three
factors have independent identical laws. Calling their individual
second moment $J$, Cauchy–Schwarz gives
$$
                     H\le\sqrt{15 J^3\,\mathbb E\sum_m F_m^2}.
                                                               \tag{3}
$$

For two independent uniform positions the joint survival function
of $b_{ij},b_{ji}$ at $a,b\in(0,1)$ is
$((1-a)(1-b)/(1-ab))^2$. In fact subtract $a$ times the second
position from the first, $b$ times the first from the second and
divide by $1-a,1-b$ respectively. This takes the event bijectively
onto two full triangles, with inverse determinant as stated.
Integrating powers gives
$$
 M_k=\mathbb E (b_{ij}b_{ji})^k
 =4k^2\sum_{m=k}^\infty\frac{m-k+1}{[m(m+1)(m+2)]^2}.
$$
For $k\le36$ truncate at $256$ and add $1/(4\cdot256^4)$ inside
the sum by comparison to $m^{-5}$. For larger $k$ use the same
upper bound as for $M_{36}$. In the series for $J$ the coefficients
of $M_k$ are $2\cdot4^k/(\pi^2 k^2\binom{2k}k)$, summing to one.
This series follows by substituting the coefficients into
$(1-x^2)u''-xu'=2$ for $u=(\arcsin x)^2$, then taking $x$ to
one. The arithmetic uses the lower bound $\pi>314159/100000$ in
the difference from the constant tail estimate. It gives
$J<61396825/10^9$.

## Finite certificate

Use the order types, price functions and expected counts from
[the recursive splits](ternary.md#exact-certificate). Choose the
least mask under the six corner changes for the counting algorithm,
which can be done before packing since it only changes coordinate
and label conventions. In particular a reflection reverses the
two coordinate blocks with total sign $(-1)^6=1$ and the oriented
disk sign also stays the same. Each matching is transported with
its labels, so the sum of the squares of the weights in (3) stays
unchanged. The bound on $F_m$ is applied using this chosen order
even if the tie-breaking in a different order would give a
different packing.

Let $R$ be the sum of the six minimum compatible rank prices, $L$
the weighted area count and $V$ the weighted count of ternary
insertions, using [these prices](matching.txt). The checker verifies
on all $55,239$ orbits
$$
           600\sum_m F_m^2-R-6L-6V\le1212 .
$$
The mean **upper** bounds on $R/6,L,V$ respectively are
$$
 -178094909/180,\qquad -42877493423/3150,\qquad 513737744/35 .
$$
Thus $\mathbb E\sum_m F_m^2\le485757859/630000$. Substitution in
(3) proves the claimed bound. Reproduce the [receipt](matching.json)
using Python, Python-FLINT, NumPy and GNU C++17.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B matching.py | cmp - matching.json
~~~
