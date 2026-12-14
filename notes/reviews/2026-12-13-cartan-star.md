# Both triangle orientations and all optimal grouped shifts

This checks the [Cartan reduction](../../explore/five-d-cs-costello/order-six/cartan/star.md)
starting from the [seven trivalent rows](../../explore/five-d-cs-costello/order-six/cartan/shift.md).
The two orientations have different slot permutations and measures. The checks
below concern the reduction and its cost. The three periods remain open.

## Inner triangle

Order the edges $b\to c,c\to a,a\to b$ and call their lengths
$t_a,t_b,t_c$. Put $T=\sum t_i$ and $\xi_i=t_i/T$. Use the
triangle cycle first and lift the remaining cycles by putting the
third triangle entry zero. Call their first two columns $A,B$.
For incoming currents $K_i$ write $P=K_a-K_c$ and $Q=K_b-K_c$.
The triangle voltage equation gives
$K_c=-\xi_aP-\xi_bQ$. Adding $T\xi_j\xi_k$ to each crossing
at the complementary vertex $i$ gives the outer resistances $u_i$.
For an external flag at $c$ take $u_c=+\infty$ in inequalities.
Hold the outer resistances fixed.

In an orthogonal frame frozen at the evaluation point, the inner
current differential is $-P\,d\xi_a-Q\,d\xi_b$ and its inserted
column is $-w$ for $w=\sum\xi_i w_i$. The outer current block has
no shape or $T$ dependence. The first curvature row contributes
$-dT\wedge(A\,d\xi_a+B\,d\xi_b)/2$ since only this term can
supply $dT$. Moving the second inner current row across five outer
ones gives a minus sign. Together these operations give the factor
$$
 \frac{dT\wedge d\xi_a\wedge d\xi_b}{2\sqrt T}
 (A_j[w,Q]-B_j[w,P])
$$
at the $j$-th signed five-loop Pfaffian minor. The positive radial
vector must cross three differentials to reach the outer volume,
giving the extra minus in the signed output. The triangle-first edge
permutation and the grounded incidence determinant supply the other
two orientation factors.

For the length integral $T<\min_i u_i\xi_i/(\xi_a\xi_b\xi_c)$.
Write $M_i$ for the integral of
$f(\xi)=\sqrt{\min_i u_i\xi_i}/\sqrt{\xi_a\xi_b\xi_c}$
on the part of the simplex where $i$ wins, in measure
$d\xi_a\,d\xi_b$. Put $M=\sum M_i$. On the positive cone use the
same homogeneous function $f$ of degree $-1$ with weight
$\exp(-\sum x_i)$. Integration by parts in $x_i$ gives
$$
 2\int \xi_i f(\xi)\,d\xi_a\,d\xi_b
  = \int e^{-\sum x_j}\partial_i(x_i f(x))\,d^3x
  = (M+M_i)/2 .
$$
Indeed the radial integrals with and without the factor $x_i$ are
$2$ and $1$. Internal faces cancel by continuity, and $x_i f$ tends
to zero at the coordinate face. This proves the required moments
even when a crossing is absent.

For an independent evaluation of $M_i$, integrate $x_i$ first from
zero to $\min(u_jx_j,u_kx_k)/u_i$. Put
$x_j=r\cos^2\theta,\ x_k=r\sin^2\theta$. The integral in $r$ gives
$$
 M_i=2\sqrt{u_i}\int_0^{\pi/2}\frac{m}{1+m}\,d\theta,\qquad
 m=\frac{\min(u_j\cos^2\theta,u_k\sin^2\theta)}{u_i}.
$$
Splitting at $\tan\theta=\sqrt{u_j/u_k}$ and integrating the
reciprocal by the tangent substitution yields
$$
 M_i=\sqrt{u_i}\left(\pi-
 2\sqrt{\frac{u_i}{u_i+u_k}}\arctan\sqrt{\frac{u_j(u_i+u_k)}{u_i u_k}}-
 2\sqrt{\frac{u_i}{u_i+u_j}}\arctan\sqrt{\frac{u_k(u_i+u_j)}{u_i u_j}}
 \right).
$$
If $c$ is marked this gives $M_c=0$ and
$M=\pi(\sqrt{u_a}+\sqrt{u_b}-\sqrt{u_a+u_b})$.

One can check the marked ratio directly by the parallel path
calculation. Put $u=\xi_c$, $q=\xi_a/(1-u)$ and $h=Tu(1-u)$.
Then $h$ runs to $\min(u_a/(1-q),u_b/q)$ independently of $u$.
The length and shape factor becomes
$$
 \frac{dh\wedge du\wedge dq}{2\sqrt h}
 \frac{1-u}{\sqrt{u(1-u)}} .
$$
The two series edges have equal transverse velocities in all
149 marked cases. The effective velocity has these transverse parts
with weight $1-u$ and the direct edge with weight $u$. Their
integrals in $u$ are $3\pi/8,\pi/8$, respectively. This verifies
the signed combination $c-3a$ in the original edge convention.

## Triangle through the root

Write $x,y$ for the external marks outside the five-loop region,
$z$ for the remaining mark, and $u,v$ for the endpoints in the
region of the edges $y\to u,v\to x$. The direct edge is $x\to y$.
Let $g_a,g_b$ be the two star arms of the region at $u,v$. Now
use the three lengths $t_a+g_a,t_b+g_b,t_c$ in $T,\xi$. For
$d=[p_x,p_y]$ conservation and voltage give
$$
 K_c=\xi_a p_y-\xi_b p_x,\quad
 q_u=p_y-K_c,\quad q_v=p_x+K_c,\quad
 [q_u,q_v]=-\xi_c d.
$$
The two $dK_c$ rows give $d\,d\xi_a\wedge d\xi_b$ after one
passes five rows. In the frozen shear let $G$ denote the inner
five-loop metric. If $Y_u,Y_v$ are the loop currents with unit
incoming sources at $u,v$ respectively and return at $z$, then
the off-diagonal metric differential is $G(dY_u-dY_v)$ by
differentiating the voltage equations. The inner current form
carries $[q_u,q_v]^5$. Express its inserted column in the two
source directions. The difference of its coefficients is
$[\dot Y,q_u+q_v]/[q_u,q_v]$. Wedge the off-diagonal differential
with this insertion, using $q_u+q_v=-p_z$ and
$G\dot Y=-\sum_e C_e t_e w_e$. This gives
$[q_u,q_v]^4\sum_e C_e t_e[w_e,p_z]$.
The signs from the current row move, first curvature row and radial
orientation therefore leave one minus overall.

Put $g=g_a+g_b$, the resistance of the quotient between $u,v$.
At fixed $T>g$, translating the two lower limits $g_a/T,g_b/T$
gives the shape integral of $\xi_c^4$ as $(1-g/T)^6/30$.
Thus the exact scalar factor follows by a binomial expansion,
$$
 \int_g^\infty\frac{(1-g/T)^6}{60 T^{3/2}}\,dT
 =\frac{1}{30\sqrt g}\sum_{r=0}^{6}\frac{(-1)^r\binom6r}{2r+1}
 =\frac{512}{45045\sqrt g}.
$$

## Executable checks

Run from the repository root.

~~~sh
python3 -B notes/reviews/2026-12-13-cartan-star.py | cmp - notes/reviews/2026-12-13-cartan-star.json
~~~

The [replay](2026-12-13-cartan-star.py) finds triangles directly in
the completed graphs. It verifies the complete output stream hash,
then tests the canonical transport by inserting a further velocity
at one rational point per graph, working modulo $1000000007$.
The unsheared six-loop side builds a reverse-order spanning tree,
solves the two harmonic systems, completes the current rows to a
square matrix and evaluates the curvature Pfaffian recursively on
the remaining directions. The five-loop side uses the signed
canonical output, including its order of exterior sources and all
edge reversals. After multiplication by the original square root of
the determinant, the two scalar factors before integration in the
original length chart are $1/(2T^2)$ and $t_c^4/(2T^7)$.
All 694 comparisons are nonzero and agree, with 279 negative and
259 positive canonical coefficients on inner triangles, 63 negative
and 93 positive on outer ones. The symbolic arguments above supply
the identities for general positive lengths.

Individualizing and refining the quotient vertices by neighbor
counts gives 62 distinct canonical graphs. The grouped rank
histograms in the [receipt](2026-12-13-cartan-star.json) give
$2+2\cdot57+3\cdot3=125$ and $42+2\cdot543+3\cdot13=1167$.
For optimality in the concatenated support matrices use the
[earlier exact elimination](2026-12-13-cartan-shift.py). A nonzero
shift in the sixth power would lose at least 135 units on matrices
without this power and can recover at most 17 elsewhere.
Combining both rank conditions for all groups in one search gives
26 distinct systems including the empty and inconsistent cases.
Allowing independent minors gives a saving of at most 47 with
three maximizing affine spaces. On each, the first two entries of
both shifts are fixed, so the remaining two minor equations are
linear. One system becomes inconsistent. The two surviving pairs
of shifts in order $0,3,5$ are exactly
$$
 \begin{aligned}
 &(-13/18,1,0),&&(-13/180,-1/10,101/35),\\
 &(-47/54,1/9,80/9),&&(-7/108,-1/18,5/9).
 \end{aligned}
$$
Hence $2\cdot661+17-47=1292$ is optimal for the specified
grouped matrices. Equality after further integration or cancellation
between summands is a separate question.
