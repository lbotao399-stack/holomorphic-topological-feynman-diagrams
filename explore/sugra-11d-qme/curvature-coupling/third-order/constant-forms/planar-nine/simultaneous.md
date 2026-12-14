# A common local primitive on all four planar families

The [strict independence](one.md) does not by itself give a
cohomology class. On the [planar and transverse inputs](minors.md)
the two independent responses are **both boundaries simultaneously
at all four form counts**. In particular each of the two contributions
has a single local primitive on the entire set of tests. Unlike the
[nine-form-only construction](README.md#explicit-primitives-at-the-two-loop-weight),
the primitives below satisfy the constant two-form equations
themselves on arbitrary conserving waves.

Work on the strict locus at zero density fluctuation. Use the
[constant two-form operators](../endpoint.md#operators) and the
[ordered minors](minors.md). We construct local nine-input symbols
$B_1,B_2$ of principal weight 25. Subscripts 1 and 2 below distinguish
the two primitives. For $g\ne0$ put
$$
 B_U=\frac{4B_1-2B_2}{63g^7},\qquad
 B_V=\frac{B_1-2B_2}{42g^7}.
$$
For every subset $S$ in that note, of size $k=0,1,2,3$, we obtain
$$
 \left.(Q_g B_U,Q_g B_V)\right|_S
 =(-1)^{k(k+1)/2}g^{-k} W_S R\,(U,V).                      \tag{1}
$$
Thus the sum of graph and mixed curvature terms on **all these inputs**
equals the restriction of
$$
 Q_g\left(
 -\frac{323g^5\hbar^2}{1366386278400\,\pi^{10}}B_V
 -\frac{3g^4\lambda^3}{80} B_U
 \right).
$$
This works for any relative normalization, including the calibrated
one. Even the combination inside the parentheses is polynomial in
$g$ after cancellation of the coupling powers. We do not establish
the identity on the separate one-form test, on arbitrary waves, or
in absolute local cohomology.

## Two seeds and ten actions

Use the ordered axes $0,\ldots,4$ with planar volume $e^0\wedge e^1$
and transverse volume $\omega=e^2\wedge e^3\wedge e^4$. For the
following two seeds label the four vector positions by $1,2,3,4$,
with arguments $(q_i,u_i)$, the next two form positions by $5,6$,
with arguments $(q_i,F_i)$, and the last three form positions by
$A,B,C$, with momenta $a,b,c$ and field strengths $F_A,F_B,F_C$.
The labels here impose no restrictions on the momenta. Each field
strength is its momentum wedged with its potential. Square brackets
read the coefficient of the ordered five-volume in a wedge product.
Use the common factor
$$
 T=a(u_1)b(u_2)c(u_3)q_6(u_4).
$$
The seeds $T_1,T_2$ are the alternating sum over the four vectors
and symmetric sum over the five forms of the following expressions,
without factorial denominators.
$$
\begin{aligned}
 &T[F_A b q_1 q_2][F_B c q_3 q_4][F_C a F_5][b a F_6 q_5],\\
 &T[F_A F_B q_1][b c q_2 F_5][c a q_3 F_6][F_C a q_4 q_5].
\end{aligned}                                               \tag{2}
$$
Extend by the graded permutation rule to other argument orders and
by zero to other type counts. Let $f_1,\ldots,f_{10}$ be the basis
$e^i\wedge e^j$, $i<j$, in lexicographic order. Define
$$
 B_l=D_{f_1}D_{f_2}\cdots D_{f_{10}} T_l,\qquad l=1,2.       \tag{3}
$$

These are polynomial translation-invariant symbols modulo total
derivatives. Each seed has 19 momentum powers on vectors and
potentials, hence principal weight $2\cdot19-2\cdot4-3\cdot5=15$.
Each action turning a vector coefficient into a form coefficient
gains one momentum and a factor $g$. The reverse action keeps
momentum degree unchanged. Both raise principal weight by one.
In the component with $m$ forms the number of gains is $(m+5)/2$,
ranging from three to seven. This gives weight 25 and the coupling
claim. Each seed contains at least one momentum on every vector
and two on every potential. The actions preserve these bounds and
field-strength dependence. In particular both $B_l$ vanish on
insertion of a constant two-form.

On conserving momenta the ten operators anticommute and square to
zero. The full product is invariant under special linear coordinate
changes because it transforms by the determinant on the ten
two-forms. It is killed by every $D_f$. Thus $B_l$ is invariant under
all constant two-forms. The [insertion identity](../README.md#reduction-to-finite-dimensional-tests)
now gives zero constant insertion for $Q_g B_l$ as well. Applying
the same identity again and using $Q_g^2=0$ gives the Ward equations
for $Q_g B_l$.

## Restricting the nine-input symbol

First use just three planar labels $A,B,C$ whose planar parts add to
zero, with transverse potentials $\alpha_A,\alpha_B,\alpha_C$.
Add six arbitrary transverse forms as in the [nine-form family](README.md#six-transverse-waves-and-four-planar-labels),
with the balance supplied by transverse shifts on the three planar
labels. Write $[a b]$ for the determinant of the two planar parts
and $W=\det_\omega(\alpha_A,\alpha_B,\alpha_C)$. We claim
$$
 (B_1,B_2)\big|_{\rm nine\ forms}
 =g^7 [a b]^7 W\,(3U-2V,\ 3U/2-4V).                       \tag{4}
$$
Here $U,V$ again polarize the cube of the second trace and square
of the third trace on the six transverse endomorphisms
$v_i\otimes q_i$, $\iota_{v_i}\omega=q_i\wedge c_i$.

There are 26 momenta plus nine potential covectors in this
component. Thus seven volume tensors require 21 transverse indices.
The nine potentials and the two momenta on each of the six transverse
waves use all 21. The transverse shifts on the planar labels drop out.
Planar invariance in the remaining fourteen powers gives $[a b]^7$.
Since this is alternating in the three planar labels, symmetry of the
forms forces their potentials to contribute $W$. The six transverse
jets then give a linear combination of $U,V$ by the
[trace argument](README.md#six-transverse-waves-and-four-planar-labels).
It suffices to evaluate the two tests with
$(a,b,c)=(e^0,e^1,-e^0-e^1)$ in the plane and with the three
coordinate potentials, omitting the transverse momentum corrections
after the degree count.

Here is the exact evaluation algorithm for (4). In a term of the
product rule assign each of the ten ordered operators to one of the
nine arguments, preserving order at each argument. Working on the
tests, apply smaller indices first. At $g=1$ each assigned operator
acts by
$$
 (p,\alpha)\longmapsto (p,(f\wedge p\wedge\alpha)^\sharp),
 \qquad (p,u)\longmapsto(p,-\iota_u f).
$$
All original tests are even, so the sign is minus for each pair of
indices $i<j$ assigned to positions $s_i<s_j$. In fact the earlier
action has flipped a preceding parity for the later one. We may put
the tests into the seed order first since the final nine-form symbol
is symmetric.

The three form positions $A,B,C$ in (2) have at least three
momentum powers apiece. Hence they must be the three planar labels.
The remaining form positions $5,6$ already have two powers and can
receive no actions. Each of the four vector positions must receive
exactly one action to turn a potential test into a vector. There are
six actions left, distributed in even numbers on the three planar
positions. If $d_s$ counts the actions at a position, then
$$
 \binom{10}{2}-\sum_s\binom{d_s}{2}\equiv45-3\equiv0\pmod2 .
$$
Thus the sign is equivalently the ordinary shuffle sign of the
increasing index lists concatenated in position order. Permuting
the three planar positions among themselves preserves this shuffle
sign because their list lengths are even.

The [integer calculation](simultaneous.py) groups the assignments
to the planar labels by the subset left over, keeping all transverse
coefficients of their three potentials. The planar components there
wedge to zero in (2). Multiply by the four single actions in $T$,
including the shuffle sign, and evaluate the four full determinants
in (2). The $3!6!$ choices of positions include all labels, even
when some momenta coincide. The [receipt](simultaneous.json) gives
the following values.

| $(U,V)$ | $B_1/g^7$ | $B_2/g^7$ |
|---:|---:|---:|
| $(-288,0)$ | $-864$ | $-432$ |
| $(0,72)$ | $-144$ | $-288$ |

This proves (4) over the rationals.

## Differential on ten inputs

Consider either $B=B_l$ and write its nine-form value (4) as
$[a b]^7 W A$, including $g^7$ inside $A$.
Use the ten-input family with vector $u_0$, three planar forms
and six transverse forms. Write $[ij]$ for the determinant of the
planar momenta at labels $i,j$. The Lie derivative contribution is
$$
 WA\sum_{\rm cyclic\,(j,k,l)}[0j][kl]^7 = WA L .
$$
Indeed $-\mathcal L_{u_0}$ gives the multiplier $[0j]$ on the
potential at planar label $j$ and zero on the transverse labels.
Each surviving term leaves three planar labels as in (4).

The other term fuses two forms to a vector
$g(F_i\wedge F_j)^\sharp$ inserted **before** $u_0$, as in the
[direct nine-form differential](README.md#explicit-primitives-at-the-two-loop-weight).
Two transverse forms wedge to zero. A planar and transverse pair
produces a planar vector proportional to the rotation
$(p_y,-p_x)$ of the new planar momentum. Such a vector paired with
$u_0$ gives zero in $B$. To see this, replace the new vector by a
potential $\alpha$ completing the two remaining planar potentials
to a transverse basis. Apply the Ward equation with
$f=\iota_b\omega$ for $b$ dual to $\alpha$. Only this replacement
can be hit. The other forms are killed and $\iota_{u_0} f=0$.
This reasoning extends to dependent potentials by multilinearity.
It also kills the planar part of a planar-pair fusion when the
transverse part is already transverse to the balancing shift.
For general shifts the following direct equation treats the fused
vector without separating it into two divergence-free tests.

Fuse planar labels $k,l$, leaving planar form $j$ in cyclic order.
Let $u$ be the full fused vector. Its transverse part $t$ satisfies
$$
 \alpha_j(t)=-g[kl]W
$$
by moving one planar covector across one potential.
Use an auxiliary transverse potential $\alpha_0$ on planar label 0
and choose $b$ with $\alpha_0(b)=1$, $\alpha_j(b)=0$.
Apply the Ward identity for $f=\iota_b\omega$ to the list beginning
$u,\alpha_0,\alpha_j$ followed by the six transverse forms.
Only its first two terms survive, giving
$$
 g B(u,u_0,\alpha_j,\ldots)=
 B(-\iota_{t}f,\alpha_0,\alpha_j,\ldots).
$$
The sign of the second term before moving it across is minus from
the preceding odd input. The transverse determinant on the right
is $-\alpha_j(t)$, and the planar factor is $[0j]^7$. Thus summing
these fusions contributes
$$
 WA\sum_{\rm cyclic\,(j,k,l)}[0j]^7[kl] = WA H.
$$
Since $L+H=7R$, the total is $7WRA$. The linear combinations in (1)
give $WRU$ and $WRV$ on nine forms. The Ward equations for their
differentials now give (1) on every remaining count by the
[minor transfer](minors.md#a-transfer-by-minors).

~~~sh
python3 -B simultaneous.py | cmp - simultaneous.json
~~~

The [independent calculation](../../../../../../notes/reviews/2026-12-13-simultaneous.md)
applies the ten generators successively with the preceding-slot signs,
without the shuffle tables, and checks the differential.
