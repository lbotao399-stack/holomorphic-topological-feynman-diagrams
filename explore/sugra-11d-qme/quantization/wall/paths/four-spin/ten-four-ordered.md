# The fifth ordered coefficient after the tangent change

Use the [independent coefficient differential](vector-flags.md#the-coefficient-differential)
through total count eight, modulo assignments at least eight.
Write $d_S=d_g+\nabla$, with $\nabla$ including the coefficient
differential, and $\mathbb D$ for its shifted version. Use the
[low meromorphic complex](output-maps.md#a-low-meromorphic-comparison).
Let $\operatorname{res}$ take the finite residue on the ordered
pairs, with even exterior degrees $2m_i$ and within-pair orders
$u_i$. Discard a term if $m_i-u_i\ge6$ on either pair. The
formal adjoints and exchange can be taken after integration.

In this quotient $d_S\operatorname{res}=\operatorname{res}\mathbb D$.
Indeed in $\operatorname{pp}Y$ the infinity residue has
$17-g_i+2u_i$ ends on one pair with $g_i\le6$. Even degree
therefore forces at least $12+2u_i$ ends there. The argument
uses signed Laurent orders and kills the contribution of any
low pole move already in the ordered quotient. It commutes
with the operator differential since residue acts on colour
alone. Put $\widehat H=\operatorname{res}(\mathcal P H,0)$
for an ordinary term with such a pole. This is a specified
ordered lift. Agreement of its contact with the ordinary one
on a small pair follows from the [finite-pair rule](finite-pair.md).

Let $\mathcal A,S,V_{\rm ct},P_{\rm ct}$ be the
[original independent sources](flag-sources.md#compatibility-of-the-last-ordinary-and-paired-rows).
Take the [four-vector term](ten-four-free.md) as a free
coefficient with
$$
   \nabla C_{\rm free}(4)=-L,\qquad
   L=\delta J_2(5)+A C'(6)[1]+\sigma Y'_5 .
$$
Here $A$ consumes the indicated old vector flag. This is a
consistent coefficient equation. The
[free closure calculation](ten-four-free.md#closure-before-the-spinor-evaluation)
uses the full first variation of $\nabla C'(6)$ in the tree,
including the action on the variation itself. Equivalently,
use $X+V$ before taking the zero-flag coefficient in the
anticommutator $\{d_X,A\}$. This supplies the Lie derivative
on every old mark, as in the [flag rule](vector-flags.md#independent-coefficients).
Thus $\nabla L=0$ before specialization.

Put
$$
  \mathcal L=(\mathcal P(U_4-J_2(5)^{(1)}),0),\qquad
  \mathcal A'=\mathcal A-\mathbb D\mathcal L,\qquad
  a_i=(\operatorname{res}\mathcal A')_i .
$$
Use the [zero-site tangent](ten-five-tangent.md) on the
independent operators. Every term of $\mathcal L$ has an
untouched small pair. At five, $d_g U_4=R_0Y'_5-\sigma Y'_5$
and $d_g J_2(5)^{(1)}=-\beta_D J_2(5)$, while the Jacobi
insertion on the single path vanishes. Thus
$$
       a_5=\widehat L,\qquad
       a_6=(\operatorname{res}\mathcal A)_6
                                  -\nabla\operatorname{res}\mathcal L .
$$
Write $F_i$ for the ordered coefficients after adding
$\operatorname{res}\mathcal L$ at five. Since
$F_4=\widehat{C_{\rm free}(4)}$, the fifth equation gives
$$
       d_g F_5=-a_5-\nabla F_4=0 .
$$
This is an equality on ordered cochains in the stated quotient.

Use the gauge kernel for the independent field $F_5$, and
write $D_7$ for the [constrained gauge error](constrained.md)
with positive sign in $\mathbb D\mathcal U=-\mathcal A+D_7$.
Take ordinary operator transport on this error. Impose
$$
 \begin{aligned}
   \nabla F_5&=-d_g F_6-a_6,\\
   \nabla F_6&=-d_g F_7-a_7+\operatorname{res} D_7,\\
   \nabla F_7&=-a_8,\qquad \nabla D_7=0 .
 \end{aligned}
$$
The last line uses the independent quotient. Its actual
specialization is needed only through seven. The first right
side is gauge closed since $d_ga_6=-\nabla a_5=0$.
The two square tests use $d_g a_{i+1}=-\nabla a_i$ for
$i=6,7$, with $d_g\operatorname{res}D_7=0$. Thus the gauge
kernel restriction is preserved. The ordered terms sum to $F$
with $d_S F=-\operatorname{res}\mathcal A'+\operatorname{res}D_7$
through eight. No eighth assignment is needed.

For the four-to-two and two-to-zero hexagons $G,B$ use
$G\mathbb D+d_S G=BG=0$ in the [outgoing triple](outgoing.md).
Replace the source $S-V_{\rm ct}$ by
$$
       S'=S-V_{\rm ct}-G\mathcal L .
$$
Keep $P_{\rm ct}$ fixed. The change of the full source triple
is the boundary $(0,-G\mathcal L,\mathbb D\mathcal L)$, so
$$
        dP_{\rm ct}+BS'=0,\qquad d_S S'+G\mathcal A'=0 .
$$
In $G\mathcal L$ use all placements through three new vectors.
On specialization $S'+G_{\rm pair} F$ is the original combined
two-spinor source through seven. With the [universal maps](triple.md#universal-operators-on-the-paired-error)
$J^{\rm op},Z^{\rm op}$, define
$$
  E_*=S'+G_{\rm pair}F+J^{\rm op}D_7,\qquad
  P_*=\pi_{11}P_{\rm ct}-Z^{\rm op}D_7 .
$$
Then $d_S E_*=0$ and $dP_*+\pi_{11} B E_*=0$ through eight.
Indeed $d_S G_{\rm pair}F=G\mathcal A'-GD_7$,
$d_S J^{\rm op}D_7=GD_7$ and
$d Z^{\rm op}D_7=\pi_{11} B J^{\rm op}D_7$.
The eighth test uses the one-vector components of both
universal maps. In particular a primitive with $d_S K=-E_*$
leaves the closed pure term $P_*+\pi_{11} B K$.
This keeps the negative seventh correction and all induced
sixth through eighth terms.
