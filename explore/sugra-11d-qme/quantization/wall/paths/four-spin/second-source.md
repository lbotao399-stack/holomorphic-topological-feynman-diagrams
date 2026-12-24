# The two-spinor source for the tenth four-spinor contact

Take the [matched lifts](matching.md) $J_0,J_2,K_0$ at ten and
eleven. First subtract the [odd pure boundary](odd-ten.md) at ten
through seven vectors, using its full exceptional differential and
the two induced higher changes. This is allowed since the pure
first contact on the ninth coefficient has no odd trace through
eight by the [ordinary calculation](second-spin.md#actual-evaluation-of-the-lift).
Recompute the lifts on these actual coefficients. The odd primitive
changes the tenth two-spinor term by bracket substitution in
$m=7,l=0$. The induced pure change at eleven is odd. In the twelfth
source $T_2^{[0]}$ kills this bracket variation by the scalar
trace bound. A pure odd input cannot give an even trace because
a closed spin cycle on the two unmarked theta arms has at most
six actions. Use the full actual
coefficients in all evaluations.

Write $H=(P,Z,C)$ with the **ordinary** eighth row, and $L$ for
the corrected contact of the [second derivative](second-spin.md).
As there, $B$ is the full two-to-zero hexagon, $G$ the four-to-two
hexagon. Write $J=(J_0,J_2)$ with higher spinor counts zero. Use
the [Clifford quotient](../clifford.md) by $m-l\ge7$ on outputs,
with $2m$ the exterior degree and $l$ relative order. Choose any
full lift of $J_2$ that evaluates to the actual coefficient
in **every** grade. This is possible since every omitted
coefficient has a lift in the omitted filtration: take the
relative symbol in decreasing order, lift by the orthogonal
invariant theorem at its exterior degree and project to negative
transpose. The lower-order terms of the projection stay in that
filtration.

For $d_S$ the abelian-spinor differential and $\beta$ the bracket
substitution define the untruncated error and the two sources by
$$
\begin{aligned}
 E &= d_SJ_2+\beta J_0+T^{[2]}H,\\
 S &= \beta K_0+T^{[2]}J+T_2^{[2]}H,\\
 \Gamma &= G(\beta J_2)+L+T^{[2]}(0,E).
\end{aligned}                                                     \tag{1}
$$
Apply the last derivative to the **full** $E$, including its discarded
grades. The following identities hold through seven vectors:
$$
\begin{aligned}
 d_S S&=-\Gamma,\qquad d_S\Gamma=0,\qquad B\Gamma=0,\\
 \operatorname{ev}(S)&=-d_S H_{11}^{[2]}-G(H_{10}^{[4]}),\\
 \operatorname{ev}(\Gamma)&=
                 G\left(\beta H_{10}^{[2]}+(TH_9)^{[4]}\right)
                    =d_S G(H_{10}^{[4]}) .
\end{aligned}                                                     \tag{2}
$$
Here the $H_i$ are the actual exceptional wall defects. The
$B$ identity holds on formal pure traces.

## The error at eight

In the quotient $E$ is zero through seven by matching. At eight
it is the difference between the ordinary and the simultaneous
paired four-to-two contacts. Indeed the only change of the
eighth-row source is the extra local paired residue, with the
same lower coefficients and the same actual four-spinor
representative. On either complete four-to-two lift the further
hexagon $B$ is zero by [pair exchange](jacobi.md#an-arbitrary-four-spinor-input).
The omitted grades are killed by the trace against at most five
actions. Therefore
$$
                       (BE)_{h\le8}=0 .                          \tag{3}
$$

The actual tenth equation gives $\operatorname{ev}E=0$ through
seven in every grade, since $H_{10}^{[0]}$ there has no odd
component and $T^{[2]}H$ evaluates in all grades. At eight
$\operatorname{ev}E$ is minus the bracket substitution of the
remaining odd pure term, in $m=7,l=0$. The only way this can
enter $T^{[2]}(0,E)$ through seven is the
[tree lowering vector count](../../inserted.md#three-operations).
Its two new leaves are pure gauge currents. Replacing a spectator
vector by this product cannot raise the relative spinor order
or change the Clifford degree. Thus
$\operatorname{ev} T^{[2]}(0,E)=0$ through seven in the quotient.
A hexagon on a two-spinor input with two spinors external uses
open Clifford multiplication or a skew loop, so it preserves the
actual evaluation before cutting grades.

For the formal identity apply the [pure second derivative](../second-contact.md)
to $(0,E)$. It gives
$$
 B T^{[2]}(0,E)=
   -dT_2^{[0]}(0,E)-T_2^{[0]}(0,d_SE)-T^{[0]}(BE,0)=0 .
$$
The first two terms vanish since $E,d_SE$ through seven belong
to the discarded filtration, and only a nondecreasing theta can
consume them by the [parallel bound](four-arms.md#the-two-loop-cutoff).
The last term uses precisely (3), including the possible tree at
eight. This argument does not require $T^{[2]}(0,-)$ to preserve
the discarded filtration.

## Combining the derivatives

Use the [first derivative on spinors](jacobi.md#the-differentiated-identity)
before setting the pair differential to zero. The same Jacobi
calculation applies to any full $J_2$ since the two external
spinors of the Jacobi Hessian have relative order zero.
Consequently
$$
 d_ST^{[2]}J=-\beta T^{[0]}J
     -T^{[2]}(dJ_0,d_SJ_2+\beta J_0)-G(\beta J_2)
$$
in the quotient. Add the [corrected identity](second-spin.md)
and use $dJ_0=-T^{[0]}H$. The full second entries of the two
$T^{[2]}$ inputs add to $E$. The remaining pure source is
$-\beta(T^{[0]}J+T_2^{[0]}H)=\beta dK_0$ by matching after the
eleventh bulk changes. Since $d_S\beta=-\beta d$, this proves
$d_S S=-\Gamma$. Now $d_S^2=0$ gives closure. The other two
terms in $B\Gamma$ are zero by pair exchange and $BL=0$.

For evaluation of $S$, an omitted odd part of the eleventh pure
term has bracket variation $m=7,l=0$. A possible odd eighth-row
tenth pure term can enter only by the tree lowering vector count.
The new spinors then belong to a metric replacement. The spinor
momenta $r,r'$ enter it by $r\wedge r'=(r+r')\wedge r'$ and
their sum. Multiplication by the odd coefficient converts the
metric to degree sixteen, so $m=8,l\le1$ there. These terms
disappear in the quotient. The [actual eleventh identity](../../twelve.md#the-actual-identity-and-simultaneous-changes)
gives the middle line of (2). For $\Gamma$ use the
[bracket source comparison](jacobi.md#contraction-of-the-bracket-source),
the evaluated $L$ and the preceding error calculation. The
actual four-spinor component of the tenth equation and
$d_S G+Gd_S=0$ give the final equality.

In particular a lift $U$ of $G(H_{10}^{[4]})$ with $d_SU=\Gamma$
and $BU=0$ would give a closed two-spinor source $S+U$ with its
required actual evaluation. Equations (1)–(3) prove compatibility
of this system. The lift still requires a primitive with both constraints.
