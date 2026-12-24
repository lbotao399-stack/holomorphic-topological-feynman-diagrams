# Lowering the seventh-vector errors

Use the signs of [the simultaneous lifts](../four-spin/simultaneous-seven.md#the-two-evaluation-kernels).
Let $A$ replace one vector by the vector supplied by two pure metric
currents, with all derivatives of that replacement. On shifted
four-spinor sections use $\widetilde A(B',Y)=(AB',-AY)$.
Let $B,G$ denote respectively the two-to-zero and four-to-two
hexagons, and $\pi_j$ the projection to exactly $j$ cyclic
Lie-degree-two factors. On point equations below, unsubscripted
contacts in a formula involving just gauge differentials mean
$B_0,G_0$, with no extra vectors. The [old universal
operators](../four-spin/triple.md#universal-operators-on-the-paired-error)
are denoted by $J,Z$.

## The projected identity

Write $(P_7,E_7,D_7)$ for the residuals at determinants twelve,
eleven and ten, with $D_7$ the **positive** paired residual.
They have seven vectors and effective skew degrees $22,18,14$.
Suppress the gauge subscript on $d,d_S,\mathbb D$ in this subsection.
Then
$$
 dP_7=-B E_7,\qquad d_S E_7=-G D_7,\qquad \mathbb D D_7=0.
$$
Let $U_7$ be the ambient primitive and $I_7$ the corrected projection
of [the eleventh-current equation](../four-spin/twelve-joint.md),
including the pure differential and bulk terms in $P_7$:
$$
 d_S U_7=E_7+J_0D_7,\qquad
 I_7=\pi_{11}(P_7-BU_7)-Z_0D_7 .
$$

Consider new residuals $(P_h,E_h,D_h)$ at determinants thirteen,
twelve and eleven, with effective skew degrees
$31-h,27-h,23-h$. Assume they vanish through four. The required
equations at five are
$$
    dP_5=-B_0E_5,\qquad d_SE_5=-G_0D_5,\qquad \mathbb D D_5=0 .
$$
At six retain all one-site terms:
$$
\begin{aligned}
 dP_6+d_X P_5&=-B_0 E_6-B_1 E_5-AP_7,\\
 d_S E_6+d_X^S E_5&=-G_0D_6-G_1D_5-AE_7,\\
 \mathbb D D_6+d_X D_5&=-\widetilde A D_7 .
\end{aligned}                                                     \tag{1}
$$
Here $d_X$ acts by transport on the indicated coefficient.
Use the low meromorphic complex on paired inputs and the quotient
by Clifford half-degree minus relative spinor order at least seven
on two-spinor outputs. For the projected identity the first two
equalities at each count need only hold in the thirteen-current
projection and its ambient two-spinor quotient described below.

There are even operators $J',Z'$ for which one may take
$$
 d_S U_5=E_5+J'_0D_5,\qquad
 I_5=\pi_{13}(P_5-B_0U_5)-Z'_0D_5 .
$$
The identity is
$$
       \boxed{d_X I_5=-A I_7 .}                                  \tag{2}
$$
The [old projected comparison](../four-spin/triple.md#gauge-boundaries-and-the-point-image)
gives $I_7=d_X M_6$ on the matched lower solution, by
[the outgoing test](../four-spin/output-eight.md). Keep that primitive
on eleven closed two-forms with all six vector arguments. Then
$$
                    d_X(I_5-A M_6)=0 .                            \tag{3}
$$
Indeed on old vectors $\{d_X,A\}X=0$, and on other fields
the commutator is the prolonged variation by the negative
[two-current vector](../four-spin/output-maps.md#passing-to-point-actions).
Write $\iota_{Y_D}\Omega$ for its prescribed multiple of
$D\wedge D$, with $D$ the closed two-form. Then
$\iota_{Y_D}D=0$ by alternation on six slots, hence
$\mathcal L_{Y_D}D=0$. Thus $\{d_X,A\}M_6=0$, proving (3).
No primitive of an unprojected seventh error or change of the
matched lower bulk equation is used. If $M_6$ is changed by a
transport boundary, $A M_6$ also changes by a transport boundary.
An arbitrary closed change must be kept.

## The universal operators

Use the [ambient gauge calculation](../four-spin/triple.md#universal-operators-on-the-paired-error)
with threshold 21 in place of 17. For $a$ closed cycles, exterior
Clifford degree $2m$ and relative order $l$, remove $m-l\ge7$,
$L=2a+m+l<21$ and, at $L=21$, open Lie degrees at least three
and cyclic Lie degrees above two. The contact $\pi_{13}B$ kills
all exclusions since it adds at most five skew actions, and equality
at 21 requires every open path to pair with a single new action.
$A$ takes the old exclusions into the new ones, adding two metric
cycles and no relative order.

The [gauge count](inflow.py) gives the following bounds with only
skew letters counted. The last column lists the survivors of the
singleton contraction before imposing the last-level quotient.

| Gauge degree | Maximum $L$ in the excluded high grades of the next degree | $L\ge21$ |
|---:|---:|---|
| 20 | 17 | none |
| 21 | 17 | none |
| 22 | 19 | none |
| 23 | 19 | one triple and ten two-forms |

Indeed for $x,b,c$ singletons, triples, quintuples and $s,r$
two- and four-form currents the degree is $x+3b+5c+2s+4r$,
$m=x+b+c$, $a=s+r$. At $L=21$ the [whole last
level](../four-spin/nine-spin.md#the-whole-last-level) after
projection contracts by $x+l=21-2s>0$. Above 21 remove the high
grades by the exact sequence and apply the singleton contraction.
Thus the ambient gauge groups vanish in all four degrees.

Use $\partial$ for the graded differential on operators,
$\partial F=d_{\rm out}F-(-1)^{|F|}F d_{\rm in}$, now including
transport. Work on point coefficients with total translations free,
as in the [point action](../four-spin/output-maps.md#passing-to-point-actions).
On paired gauge cycles of effective skew degree 18 construct
$$
       \partial J'=G,\qquad \partial Z'=\pi_{13}BJ'.              \tag{4}
$$
For $J'$ the zero-, one- and two-vector steps use the vanishing
at $23,22,21$ respectively. For $Z'$ the only possible transport
obstruction has degree one. The gauge page consists of thirteen
metric currents in degree 26 alone. On the dual of a generator,
all spatial derivative slots are upper. The [rank-four
contraction](../marked-scaling.md#point-assertion) has base weight
at least $10\cdot2$ since the determinant gain is two. Restriction
is injective through degree two. Hence the equation for $Z'$ holds
through one explicit vector, with its outgoing test at two.
The construction uses the [low meromorphic
comparison](../four-spin/output-maps.md#a-low-meromorphic-comparison)
on the entire cycle space, with no evaluation-kernel restriction.

Extend $J'$ to all paired cochains $C$ of effective skew degree 17
by requiring
$$
     d_S J'C-J'd_X C=GC+J'\mathbb D_g C .
$$
The right side is closed for this operator differential since
$\mathbb D_g C$ is a cycle, $G$ anticommutes with the full
differential and $\mathbb D_g$ anticommutes with transport.
The zero- and one-vector steps use vanishing at 22 and 21.
It follows that $\pi_{13} B J'+Z'\mathbb D_g$ on these cochains
is closed through one explicit vector by (4) and $BG=0$.
Its zero-vector coefficient has gauge degree 26. Its one-vector
coefficient is zero by the lower bound 26 for thirteen factors.
It therefore gives an equivariant map into thirteen closed
two-forms. The degree-zero contraction with gain two gives
$$
             \pi_{13} B_0 J'_0 C=-Z'_0\mathbb D_g C .              \tag{5}
$$
Here and below use the [derivative filtration on input
generators](../four-spin/outgoing.md#a-source-test-with-the-unknown-lifts-eliminated)
before specializing them. The free translations on all paired
cochains follow by eliminating the total spinor momentum, and
on cycles by the [projective splitting](../four-spin/constrained.md#the-point-modules).

## One independent old vector

Mark one old vector of a degree-fourteen paired gauge cycle by a
separate odd divergence-free field $V$, allowing its value at the
point. Give it the linearized ghost differential
$$
 d_X V^i=-X^j\partial_j V^i-V^j\partial_j X^i .
$$
In this paragraph $A$ acts on $V$ alone, with $A V=Y_D$ the
two-current vector. Since $d_XY_D=-[X,Y_D]$ and $Y_D$ is gauge
closed, $\partial A=0$. In components,
$$
 \{d_X,A\}V^i=d_X Y_D^i+X^j\partial_jY_D^i-Y_D^j\partial_j X^i=0 .
$$
All explicit contact sites use $X$ and hence the cuts are disjoint,
$$
        BA=-AB,\qquad G\widetilde A=-AG,\qquad
                      \pi_{13}A=A\pi_{11}.
$$
For the last equality both new cycles have Lie degree two. All
operations include derivatives on the whole inserted currents and
commute with total translations. Extend the old operators on the
paired input with $V$ as a spectator. The input module remains
free over translations by the free first factor. A homogeneous
choice of generator leaves at most one upper vector index and
otherwise covariant derivative indices.

By (4) and the old identity $\partial J=G$, one has
$\partial(AJ-J'\widetilde A)=0$. Construct an even operator $N$ by
$$
               \partial N=AJ-J'\widetilde A .
$$
The steps through one new vector use the ambient vanishing at
22 and 21. In turn
$$
     \partial\big(Z'\widetilde A-AZ-\pi_{13}BN\big)=0 .
$$
Its zero-vector coefficient has gauge degree 26. As in (5) this
gives an equivariant map into thirteen closed two-forms. The
determinant gain is three. On the dual generators the single
old vector gives at most one lower slot. Thus the base weight is
at least $10(3-1)>0$. The degree-zero point argument gives
$$
             Z'_0\widetilde A-AZ_0=\pi_{13}B_0N_0 .                \tag{6}
$$
Summing over the old vector positions restores precisely the
lowering tree on the seventh entry, with no action on the explicit
sites of an operator. This use of one independent test avoids
mistaking the transport commutator on all the old fields for zero.

## Signs at six

Return to the gauge differentials of (1). The source of $U_5$ is
closed by the zero-vector part of (4), so degree 22 vanishing gives
$U_5$. This makes $I_5$ gauge closed by (4). Its value is independent
of the primitive, since a change in $U_5$ is a gauge cycle of degree
21, hence a boundary, and a pure gauge boundary from degree 25 has
zero projection. At six take
$$
 d_S U_6=E_6-AU_7+J'_0D_6+J'_1 D_5-N_0D_7-d_X^S U_5 .
$$
The subscript zero means no new explicit vector. In $N_0 D_7$
sum over the old vector positions. To check closure, one has
$$
\begin{aligned}
 d_S(E_6-AU_7)&=-d_X^S E_5-G_0D_6-G_1D_5+AJ_0D_7,\\
 d_S(J'_0D_6+J'_1D_5)&=G_0D_6+G_1D_5-J'_0\widetilde A D_7-d_X^S J'_0D_5,\\
 d_S N_0D_7&=AJ_0D_7-J'_0\widetilde A D_7 .
\end{aligned}
$$
The remaining terms cancel against $d_X^S d_S U_5$. Degree 21
vanishing now gives $U_6$. The one-vector identity
$d_X B_0+B_0d_X^S=-d B_1-B_1 d_S$ and the first line of (1) give
$$
\begin{aligned}
 d_X\pi_{13}(P_5-B_0U_5)
  &=\pi_{13}(-B_0 E_6-B_1 E_5-AP_7+B_0d_X^S U_5+B_1d_SU_5)\\
  &=-A\pi_{11}(P_7-B_0U_7)+\pi_{13}B_0(J'_0D_6-N_0D_7)\\
  &\qquad+\pi_{13}(B_0J'_1+B_1J'_0)D_5 .
\end{aligned}
$$
All projected pure boundaries here start in degree 25.
By (5) and (1), $\pi_{13}B_0J'_0D_6=Z'_0(d_XD_5+\widetilde A D_7)$.
By (4), $\pi_{13}(B_0J'_1+B_1J'_0)D_5=d_X Z'_0D_5-Z'_0d_X D_5$
since $Z'_1D_5$ has pure degree 25. Subtracting $d_X Z'_0D_5$
and using (6) proves (2). The [sign replay](inflow.log) includes
both one-vector compositions and the ambient counts. Equation (2)
alone gives no lift of the other colour components in (1).

~~~sh
python3 -IB inflow.py | cmp - inflow.log
~~~
