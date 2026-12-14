# Checking the fourth length by eight full cycle determinants

After [three incident lengths](../../explore/five-d-cs-costello/order-six/cartan/tripod.md)
the [fourth integration](../../explore/five-d-cs-costello/order-six/cartan/four_lengths.md)
uses a common rational parameter for all square roots in the
integrand. Here is an independent construction from the full
six-cycle metric. The calculation works with either the initial
common denominator or the lower physical pole order.

## Extracting the coefficients

Let $x_1,x_2,x_3$ be the incident lengths, $y$ any one of the
remaining twelve lengths and $U$ the full metric determinant.
It is affine separately in each length since each enters through
a rank-one matrix. At fixed $y$ evaluate $U$ on the eight corners
$x_i\in\{0,1\}$, writing $U_0$ here for the all-zero corner only.
Let $e_i$ denote the unit vectors and set
$$
 C=U_0,\quad D_i=U(e_i)-C,\quad
 B_i=\tfrac12\sum_jD_j-D_i,\quad
 A=U(e_1+e_2)-C-D_1-D_2 .
$$
All these functions are affine in $y$. By the three-arm energy
identity the expansion is
$$
 U=C+\sum_i D_i x_i+A\sum_{i<j}x_i x_j,\qquad
 a_i=B_i/A,\qquad AC=\sum_{i<j}B_i B_j .
$$
The [replay](2026-12-13-four-lengths.py) checks the other two
mixed coefficients, the full corner and the quadratic identity
at $y=0,1,3$. For the test residual lengths this certifies the
identities as polynomials in $y$.

Write $A=A_0+A_1y$ and $C=C_0+C_1y$. The graph with the center
deleted stays connected upon deletion of any further vertex.
It has no loops or bridges, so the edge $y$ lies in some spanning
tree and outside some spanning tree. Hence $A_0,A_1>0$.
The constant term in the three incident lengths corresponds to
contracting the incident star. The remaining edge belongs to a
cycle in the original graph, so after contraction it still belongs
to a cycle or becomes a loop. Thus $C_1>0$ and $C_0\ge0$.
The loop case gives $C_0=0$.

## The common parameter and all three derivatives

Put $a=A_0/A_1$, $c=C_0/C_1$, $u=\sqrt{y+a}$,
$v=\sqrt{y+c}$ and $z=u+v$. The identity $u^2-v^2=a-c$ yields
$$
 u=\tfrac12(z+(a-c)/z),\quad v=\tfrac12(z-(a-c)/z),\quad
 y=u^2-a,\qquad \frac{dy}{dz}=\frac{2uv}{z}.
$$
This includes the proportional case $a=c$. Both roots
$\sqrt A=\sqrt{A_1}u$ and $\sqrt C=\sqrt{C_1}v$ are rational
in $z$ over the field with the two slope roots. The slope
normalization matters since the overall prefactor also contains
an odd half-power of $A$.

The three angular terms have arguments $B_i/\sqrt{AC}$. The
identity $AC+B_i^2=(B_i+B_j)(B_i+B_k)$ shows that their
derivatives have no poles on the open physical interval. For
$h=\sqrt{A_1 C_1}$ and primes denoting differentiation in $y$,
$$
 \frac1h\frac d{dz}\arctan\frac{B_i}{\sqrt{AC}}
 =
 \frac{B_i' (dy/dz)uv-B_i\,d(uv)/dz}{AC+B_i^2}
 =
 \frac{2B_i'AC-B_i(A_1C+AC_1)}{2A_1C_1uv(AC+B_i^2)}
 \frac{dy}{dz}.
$$
The replay tests both formulas at two rational parameters with
positive $y$ for each choice. All checks are exact.

An arctangent with rational argument has a one-sided Taylor
expansion at each finite endpoint, using the reciprocal argument
when the argument has a pole. At infinity apply the same observation
in $1/z$. For a pole of order $m$ in a rational multiplier,
subtract the Taylor polynomial of the angle through degree $m-1$.
The remainder times the multiplier is bounded and the angle
remainder is an integral of a rational derivative. In the complete
sum, the negative Laurent powers must cancel wherever absolute
convergence holds. This identifies the endpoint cancellation before
any use of iterated primitives.

## Replay

~~~sh
python3 -B notes/reviews/2026-12-13-four-lengths.py | cmp - notes/reviews/2026-12-13-four-lengths.json
~~~

The [receipt](2026-12-13-four-lengths.json) uses fixed residual
lengths $T_e=e+1$ with zero-based edge indices. It covers all
$14\cdot10\cdot12=1680$ choices, totaling 40,320 full metric
determinants and 10,080 angular derivative tests. There are 42
zeros of $C$ at the origin and 94 choices with at least one
vanishing arm numerator slope. The proportional case does not
occur at these settings.

## A direct evaluation of the four-dimensional example

For the scalar control in the main calculation write
$s=\xi_2$, $t=\xi_3$ and $w=x_1+y$. Integrating a function of
the sum of two positive variables introduces the factor $w$.
The first integration is
$$
 \int_0^\infty \frac{w\,dw}
 {((s+t)w+s+t+st)^{5/2}}
 =\frac4{3(s+t)^2\sqrt{s+t+st}} .
$$
Set $p=s+t$ and $r=(s-t)/2$. The Jacobian is one,
$p\ge2$ and $|r|\le(p-2)/2$. The square root becomes
$\sqrt{p+p^2/4-r^2}$. Integration in $r$ gives
$$
 \frac83\int_2^\infty
 \arcsin\frac{p-2}{\sqrt{p(p+4)}}\,\frac{dp}{p^2}.
$$
Integrate by parts. Both boundary terms vanish, and the derivative
of the angle is $2(p+1)/(p(p+4)\sqrt{2p-1})$. With
$u=\sqrt{2p-1}$ the result is
$$
 \begin{aligned}
 &\frac{16}{3}\int_{\sqrt3}^\infty\left(
 \frac{3}{8(u^2+1)}+\frac1{(u^2+1)^2}-\frac3{8(u^2+9)}
 \right)\,du\\
 &\quad=\frac{16}{3}
 \left[\frac78\arctan u+\frac{u}{2(u^2+1)}
                -\frac18\arctan(u/3)\right]_{\sqrt3}^{\infty}
 =\frac{5\pi}9-\frac{2\sqrt3}3 .
 \end{aligned}
$$
This verification is independent of the tripod moment recurrence.
