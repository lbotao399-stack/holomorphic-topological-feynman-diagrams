# Spatial ladder periods through seven loops

Use the [four-edge routing](README.md#dimension-three-with-four-marked-edges)
and [signed volume convention](../../../notes/reviews/2026-12-13-dipole-support.md#a-closed-signed-density).
The six- and seven-loop bare kernels in three holomorphic dimensions are
$$
\begin{aligned}
 K_6={}&\frac{1444461228639589}{2169274855587840000}
 -\frac{8716740003749}{1506440871936000}\zeta(3)
 +\frac{41}{9081072000}\zeta(3)^2\\
 &-\frac{333043807}{64377815040}\zeta(5)
 +\frac{6092549}{527155200}\zeta(7),\\[4pt]
 K_7={}&-\frac{1175203800825062467171788521}{6102232535420692070400000000}
 -\frac{131147908539282685447}{37668102070498099200000}\zeta(3)
 +\frac{26265754337}{2661620290560000}\zeta(3)^2\\
 &-\frac{2057715060138803777}{459927986208768000}\zeta(5)
 +\frac{1564888285309}{225966130790400}\zeta(7)
 -\frac{70967551}{7886282342400}\zeta(3)\zeta(5)
 +\frac{567188446871}{117690693120}\zeta(9).
\end{aligned}
$$
Here $\zeta$ denotes the Riemann zeta function. The cancellations
are large. Rational enclosures give
$$
 -1231949987<10^{24}K_6<-1231949986,\qquad
 112780<10^{24}K_7<112781 .
$$
The same graph has unit edge dipoles in directions two and three.
Writing $x$ for either direct reading, the
[single-edge identity](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance)
also gives $K_n[x^m]=(3)_m K_n/(n+3)_m$ at every order.
Here $(u)_m$ denotes $\prod_{j=0}^{m-1}(u+j)$.

## Three scalar terms

Put $d=n-1$. Combine the resistances on each bivalent path by
their sum. Write $A_i,B_i$ for the $i$th resulting resistances on
the first and second paths, $C$ for that of the third path and
$r_i$ for the rungs. Changing the signs of cycle coordinates
$1,\ldots,d$ identifies the metric of the signed Jacobian with
the grounded Laplacian on two hubs and a string of $d$ vertices.
These **resistances** are its edge weights. The string is connected
to the two hubs by $A_i,B_i$ and the hubs are connected by $C$.
The metric determinant is $U$. The polynomial $N$ in the signed
Jacobian has the derivative representation
$$
 N=\tfrac12(\partial_{A_d}+\partial_{B_d}-\partial_C)U .
$$
Indeed the three cycle columns before the signs change are
$h_0+h_d,-h_d,-h_0$, so the right hand side is
$U((M^{-1})_{dd}+(M^{-1})_{0d})$.

For $d=1$ the three parallel paths have totals $A,B,C$. Integrating
the series shares gives $-A^3 B^2 C^2/[12(AB+BC+CA)^5]$ as
projective density. Taking reciprocal variables gives the Dirichlet
integral $-\Gamma(1)\Gamma(2)^2/(12\Gamma(5))=-1/288$.

Take $d\ge2$, $q=d+3$. A power $\alpha$ means a factor
$t^{\alpha-1}\,dt$ before radial contraction. The series integrations
give the overall factor $(-1)^d/[d(d+1)^2]$, denominator $U^{q+1}$
and numerator $N$ times powers
$$
 A_1:d+1,\quad A_d,B_d:d+2,\quad C:2,\quad
 r_i:d,\quad\text{all remaining spokes}:1 .
$$
For instance the first series segment integrates its marked power
$d-1$ on the interval of total resistance $A_1$, giving $A_1^d/d$.
The two last marked segments similarly yield the two factors
$1/(d+1)$.

Set one rung resistance to one and integrate by parts in the
three derivative variables. At zero all their powers exceed one.
At infinity $U$ is affine with positive slope and all powers are
at most $q-1$. For a term differentiating in $t$ this gives the
factor $(\alpha_t-1)/(2q)$, with a negative sign for $C$.
The denominator is now $U^q$ and the differentiated power is
lowered by one. Each resulting integral converges separately.
For each proper vertex set $J$ of size at least two in the
two-hub graph the code checks
$$
 \sum_{e\text{ inside }J}\alpha_e<q(|J|-1).
$$
This suffices by splitting arbitrary edge sets into connected
components, using positivity for a proper connected set spanning
all vertices. It is the spanning-tree convergence criterion for
$U$ in the conductance convention. All three terms have minimum
margin one at every tested loop order.

Expand $U^{-q}$ by the Gaussian integral in $2q$ dimensions.
Fix one hub at zero and the other at a unit vector $p$ by radial
scaling. Each free position carries measure $d^{2q}x/\pi^q$.
Every edge of power $\alpha$ contributes the distance to power
$-2\alpha$ and a factor $\Gamma(\alpha)$. This follows by
integrating each positive edge weight against its Gaussian.
Equivalently, at fixed edge ratios the Gaussian integral in the
remaining hub coordinate has radial measure $s^{q-1}ds/\Gamma(q)$
in its squared radius $s$. Scaling the other positions and then
the edge weights absorbs $s$ into the radial edge variable, giving
the additional divisor $\Gamma(q)$. The derivative multiplier
restores the lowered gamma factor. Consequently all three
position integrals have common multiplier
$$
 \frac{(-1)^d ((d-1)!)^d(d!)^2}{2q\Gamma(q)}
$$
and relative signs $+,+,-$ in the order $A_d,B_d,C$.

## Preserving both arms of the chain

Let $T(u,v,w;x)$ denote the
[triangle integral](../three-stars/triangles.md) with powers
$u,v,w$ at $0,p,x$. For $d\ge3$ integrate position $d$ first.
Its powers are $(d+1,d+2,d)$, $(d+2,d+1,d)$, $(d+2,d+2,d)$.
All sums are at least $2q$. The exact triangle evaluation gives
Laurent polynomials in $|x|^2,|x-p|^2$ with positive coefficients
within each term. In particular all these components are separately
integrable before collection. Include **both** unit arms at the
new endpoint $d-1$. The [receipt](ladder.json) lists the resulting
powers and coefficients, including the common multiplier without
the angular divisor $\Gamma(q)$.

For $d=2$ integrate position one as a triangle at position two.
For $d=3$ use that same triangle after the first elimination.
For $d=4$ multiply the triangles at positions one and three,
again at position two. These controls reproduce the independent
[forest expansion](../../../notes/reviews/2026-12-13-support-period.md).

For $d=5,6$ one must also integrate two consecutive positions.
A direct three-link convolution would omit a unit arm. Use the
[endpoint method](../bulk3-angular/path-end/README.md) with the
actual $q$ and connecting power $d$. Encode a function by
$$
 (u,v,w,a,b)\quad\longmapsto\quad
 |x|^{-2a}|x-p|^{-2b}T(u,v,w;x),
$$
with the first three entries all zero for a factor without a
triangle. The three completed arm powers at $0,p,\infty$ for
the leaf and the attached position are respectively
$$
 (u_i)=(u,v,2q-u-v-w),\qquad
 (a_i)=(a,b,2q-d-w-a-b).
$$
Permutations of these hubs act simultaneously on both triples
by reflection and inversion. In the absence of a triangle only
the second triple matters. At each hub use the local order
$s_i=a_i+\max(0,u_i+w-q)$ with a triangle and $s_i=a_i$ otherwise.

Replace an endpoint by a linear combination of endpoints whose
second triple either has exactly one zero or belongs to a factor
without a triangle. In the latter case its convolution is itself
a triangle. In the former case the vanishing arm can be placed
at a finite hub to give a genuine three-link convolution. Solve
for the coefficients by clearing the discriminant to power $q-2$
and matching every Laurent coefficient in the squared distances,
their two logarithms and the unit triangle. Modular pivot selection
only chooses a square submatrix. The solve and the final equality
of every coefficient use exact rationals.

| Loops | Replaced side | Local upper orders | Rows | Candidate columns | Pivots | Terms |
|---:|---|---|---:|---:|---:|---:|
| 6 | left | $(4,1,5)$ | 325 | 134 | 26 | 3 |
| 7 | left | $(5,1,5)$ | 435 | 220 | 34 | 3 |
| 7 | combined right | $(4,4,5)$ | 561 | 571 | 78 | 27 |

At six loops the two endpoints occupy positions two and three.
Their orders $s,t$ at each hub satisfy $s,t<q$ and
$s+t+d<2q$. At seven loops the endpoints occupy positions two
and four. Position three has completed powers $(1,1,4)$,
permuted with the other two triples. For its power $h$ at a
given hub the program checks
$$
 s,t<q,\qquad \max(s,t)+h+d<2q,\qquad
 s+t+h+2d<3q.
$$
These bounds give absolute convergence by dividing into radial
shells at each hub. Single vertices satisfy the first bounds,
two adjacent vertices satisfy the second, and three vertices
satisfy the last. At comparable radii either connecting
singularity is locally integrable because $d<q$. With the middle
position fixed these two integrations are independent. Finite
logarithmic factors do not affect the strict bounds.

At six loops integrate the replaced endpoint against position
three. At seven loops integrate the two replaced endpoints
against position three. If the two missing arms differ, use
a reflected convolution for one of them. For the five powers
$(a,b,c,u,v)$ of a [three-link convolution](../zigzag-angular/spectrum.md)
the restored factor is $\prod_{j\in(a,b,c)}\Gamma(q-j)/\Gamma(j)$,
counting repetitions. The last plane has coordinate $z$ with
real part the component parallel to $p$ and imaginary part given
up to sign by the perpendicular length. Its angular factor,
including the divisor $\Gamma(q)$, is
$$
 \frac{(-1)^{q-1}(z-\bar z)^{2q-2}}{(2q-2)!}\,
 \frac{d^2z}{\pi}.
$$

## Exact integration

The [program](ladder.py) sums before the
[plane integration](../zigzag-angular/integration.md).
All diagonal residues cancel. To check signs, Euler acceleration
of the alternating zeta series with 160 terms leaves a tail at
most $2^{-160}$ before division by $1-2^{1-s}$ for $\zeta(s)$.
Indeed the forward differences with alternating signs lie
between zero and one by the integral for $j^{-s}$.

| Loops | Plane rows | Ordinary poles | $\lfloor10^{24}K_n\rfloor$ |
|---:|---:|---:|---:|
| 3 | 117 | 12 | 13239845449842538040 |
| 4 | 167 | 11 | −15221513591481309 |
| 5 | 1,552 | 26 | 6561205950897 |
| 6 | 5,528 | 84 | −1231949987 |
| 7 | 30,119 | 241 | 112780 |

The [independent six-loop calculation](../../../notes/reviews/2026-12-13-source-support-six.md)
uses a different endpoint replacement and real Euler integration.
At seven loops a [reflected endpoint basis](../../../notes/reviews/2026-12-13-support-seven.md)
gives 35,453 rows and 249 ordinary poles with the same seven
coefficients using the same final integrator.
For a complete replay run

~~~sh
python3 -B ladder.py | cmp - ladder.json
~~~

The optional argument pair `--export DIRECTORY` saves the plane rows.
