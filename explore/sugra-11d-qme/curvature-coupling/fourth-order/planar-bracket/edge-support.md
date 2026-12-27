# The Moyal momentum interval at every fixed loop order

For the [rank-one cubic](triality.md), $x$ is the determinant of two incoming momenta, $e$ is the classical Moyal parameter and $\sigma_2,\sigma_3$ are the symmetric line parameters. Take $a^2=\sigma_2/4\ne0$. At fixed $\sigma_2$ every coefficient of the [normalized interaction](all-orders.md) has the form
$$
 F_j(x)=[\sigma_3^{2j}]\,J(x)/e
 =\sum_{\substack{0\le l\le2j\\\mathrm{polynomial\ degrees}}}
 x^l\int_{-1}^{1}\exp(a x u)\,d\mu_{j,l}(u),                 \tag{1}
$$
with finite complex measures independent of $x$. On $ax$ imaginary the Fourier support in the variable $\operatorname{Im}(ax)$ is contained in $[-1,1]$. At $j=0$ the two endpoints give $\sinh(ax)/a$. Differentiated endpoint masses can occur at higher orders. When $\sigma_2=0$, homogeneity leaves just the power $x^{6j+1}$. These statements concern the resummation in area for fixed $j$. The [compact convergence estimate](convergence.md) separately controls the sum over $j$ at bounded momenta. The [complex profile](complex-profile.md) controls the full sum with $Vx^2$ bounded even at unbounded momenta.

In particular the following limit exists for every $j$,
$$
 \lim_{k\to\infty}
 \frac{4^k(2k+1)!}{k^{2j}}
 [\sigma_2^{k-3j}\sigma_3^{2j}x^{2k+1}]\,J(x)/e .          \tag{2}
$$
Only planar completions at **every** contact in the soft recursion can enter this limit. At the top contact the term differentiating the kernel drops out. The [two-loop value](large-degree.md) is $1/10$.

## Three currents and one tree vertex

Use the [three-input graph](soft_sites.md) with unit external area. At a trivalent vertex $v$ let $z_v$ be the area of its first two incoming flags, in any fixed order. For positive lengths $t$ the common weights of spanning trees $T$ are $\prod_{f\notin T} t_f$ divided by their sum $U$. Then
$$
 z_v=\frac1U\sum_{\substack{T\\\mathrm{spanning\ trees}}}
 \left(\prod_{f\notin T}t_f\right)z_v(T),
 \qquad
 \boxed{\displaystyle\sum_{\mathrm{vertices}\ v}|z_v|\le1.}      \tag{3}
$$

Indeed use an integral fundamental cycle matrix $C$, with edges in columns, $t$ also denoting the diagonal of lengths, and $G=CtC^{\mathsf T}$. Let $Y$ be any particular two-column flow with the required sources, $R$ the two signed edge readouts and $E$ their external offsets at $v$. The determinant
$$
 \det\begin{pmatrix}
 G&CtY\\
 RC^{\mathsf T}&E+RY
 \end{pmatrix}=U z_v
$$
uses the projected flow $Y-C^{\mathsf T}G^{-1}CtY$. A nonzero monomial from the top rows selects independent cycle columns, hence the complement of a spanning tree. Set its chord lengths to one and its tree lengths to zero. Then $U=1$ and all chord currents vanish. This proves the joint two-flag average. Add the three external leaves to a tree. The paths between them have exactly one branching vertex. Only there is $z_v(T)$ nonzero and it equals $1$ or $-1$. Taking absolute values proves (3).

## Which graphs reach equality?

Join the three external legs at a new root. For the [three-edge-connected cubic completions](soft_support.md#simultaneous-splitting-at-all-three-edge-cuts), equality in (3) at one positive point is equivalent to planarity and implies equality at every positive point.

For a plane embedding, take the cyclic flag orders of the sphere. In any tree the branching vertex sees the same cyclic order of the external legs, up to the common reversal relative to the root. Three disjoint paths between the branching vertex and root preserve that relation. This gives equality.

Conversely equality forces one sign at each vertex on all trees branching there, since every tree weight is positive. Choose the cyclic flag orders accordingly, including the opposite sign at the root. For two circulations $f,h$ on the completion consider
$$
 \sum_{\mathrm{vertices}\ v}
   (f_{v,0}h_{v,1}-f_{v,1}h_{v,0}),                          \tag{4}
$$
where $0,1,2$ are the local incoming flags in cyclic order. This vanishes on the pair of electrical currents for all lengths, by (3).

Those pairs fill an open set of the affine space with the two prescribed root currents. To see this, remove the root and differentiate the cycle equations. For currents $Y_1,Y_2$ the length derivative in the two cycle blocks, up to invertible left factors, has columns
$(Y_{1,f}C_{\cdot f},Y_{2,f}C_{\cdot f})$ at edge $f$.
A row relation gives a pair of circulations pointwise perpendicular to the current. Rotate the pair by a right angle. The result on each edge is a scalar times the current. At a trivalent junction conservation forces the three scalars equal, and at a mark with two independent internal currents both scalars vanish. Independence holds here because each vertex admits three edge-disjoint paths to the root by the cut bound. In a cubic graph the paths are internally disjoint and extend, on deleting the root, to a tree branching there. Its nonzero contribution cannot cancel. This proves full row rank.

Thus the polynomial (4) vanishes for all pairs with the prescribed root data. Changing the basis of the two currents gives arbitrary independent root data, and polynomiality removes this last restriction. In particular (4) vanishes on the entire cycle space.

Thicken the cyclic orders to an oriented surface and cap each face. For fixed $f$ choose on the three flags of each vertex the numbers $(-f_{v,1},f_{v,0},0)$. Their pairing with $h$ is the summand in (4). Since (4) annihilates every circulation, the differences along edges form a gradient. Shift the three numbers at each vertex by a common constant so the two ends of every edge agree. Denote the shifted numbers locally by $l_i$. Then
$$
 l_i+f_{v,i}=l_{i+1}-f_{v,i+1}
 \qquad(i\ \mathrm{cyclic\ modulo}\ 3).
$$
Since the two incoming values of $f$ on an edge are opposite, these corner values are constant along faces. Twice every edge value of $f$ is a difference of face constants. Thus the dimension of the cycle space is at most the number of faces minus one. Euler's formula for the closed oriented surface forces genus zero.

## Soft recursion and the leading term

Use the [cubic soft extraction](all-orders.md#recursion) at $(\tau x,x,2\tau x)$ and divide the cubic Taylor coefficient by $x^3$. The tree gives $F''(x)-a^2F(x)$ for $F=J/e$. In a $2r$-loop contact the kernel contributes $x^{2r}$ and starts at degree one in $\tau$. The soft area contributes $\tau x$ times a bounded current, since $F'(0)=1$. There is exactly one further derivative. If it falls on the kernel the remaining explicit power is $x^{2r-2}$. If it falls on another vertex the power is $x^{2r-1}$, multiplying one derivative of its multiplier. The coefficients of the bare kernel are integrable by [smoothness in the ordered length sectors](../../../../../subject/foundations/bv/BV.md). The current and its source derivatives are bounded by tree averages. These estimates hold before integrating, including under the extraction in $\tau$.

At coefficient $j$ the other vertices have total order $j-r$. Substitute (1) at lower orders. Derivatives do not increase its polynomial degree, and the new phase at zero soft momentum is
$$
 \sum_{\mathrm{nonsoft\ vertices}\ v} u_v z_v\in[-1,1]
$$
by (3). The resulting source for $F_j''-a^2 F_j$ has degree at most $2j-1$ in front of the exponentials. For $j>0$ both initial data vanish. Acting on a source $f$ with the inverse
$$
 x\int_0^1\frac{\sinh(a(1-t)x)}a\, f(tx)\,dt
$$
adds at most one degree and takes convex combinations of its phases with an endpoint. Finite total variation follows from the integrable bounds and the finite number of graphs at fixed $j$. This proves (1) by induction.

At degree $2k+1$ a term of polynomial degree $l$ yields a moment of $u^{2k+1-l}$ times $(2k+1)!/(2k+1-l)!$ after factorial scaling. Divide by $k^{2j}$ and use $4^ka^{2k}=\sigma_2^k$. Only $l=2j$ and the two endpoint atoms survive by dominated convergence. This proves (2). To reach an endpoint at an interior Green parameter requires a saturated phase in the source. For a planar completion all $z_v$ are nonzero at positive lengths, so every lower vertex must itself supply an endpoint at its highest degree. The kernel derivative loses one degree. The [cut bound](soft_support.md#the-two-bounds) further requires at most one independent commuting vertical direction for the vertex term.

| Loops at the contact | Three-input graphs | Planar completion | Planar with vertex term allowed |
|---:|---:|---:|---:|
| 2 | 2 | 1 | 1 |
| 4 | 34 | 10 | 5 |
| 6 | 2,148 | 162 | 47 |

The last column gives candidates before integration. It does not count nonzero integrated periods. For the finite-degree six-loop calculation the other nonzero integrands must still be included.

The [check](edge_support.py) compares (3) at unit lengths and consecutive integer lengths against an independent planarity test on every row. It also sums all 23 and 6,929 weighted trees at two and four loops. The [log](edge_support.log) lists the eligible indices in the order of the [soft census](soft_support.py).

~~~sh
python3 -IB edge_support.py | cmp - edge_support.log
~~~
