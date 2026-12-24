# The derivative of the lower contacts

Keep the [actual lifts](source.md) at determinant thirteen.
The pure residual $P_{\rm new}$ includes its differential term
and the star of the interior defect. Denote by $E$ the twelfth
spinor residual [(3)](source.md#lift-of-the-spinor-source).
Let $P_{\rm old,7}$ denote the seventh component of the previous
pure residual in the [simultaneous equations](../four-spin/simultaneous-seven.md#the-two-evaluation-kernels),
including its bulk term. Those residuals are taken **after**
the earlier corrections through six. The only lowering on
$P_{\rm old,7}$ is the tree $A$ inserting two pure metric
currents. It acts only at six.

Here is an identity before finite-colour evaluation. It keeps
a possible correction $O$ from the odd pure eleventh coefficient,
as in [(3)](source.md#lift-of-the-spinor-source). On the fourth
and fifth ordered coefficients take the [tangent change](../four-spin/ten-four-ordered.md).
Write $F'_5$ for the fifth coefficient after this change. Write
$\mathcal J$ for the [ordered Jacobi Hessian](ordered.md#two-copies-of-the-spin-representation).
Then
$$
       \boxed{\quad dP_{\rm new}+BE=BO-\mathcal J(F'_5)
                                         \qquad (h\le5).\quad}      \tag{1}
$$
The last summand is supported at five and uses only a gauge
cycle in the quotient by $m_i-u_i\ge6$ in either of the
two pairs. Here $2m_i$ is the exterior degree and $u_i$ the
within-pair order at fixed pair sum. No ordered coefficient
of determinant eleven appears on the right. An explicit
formula for the sixth row is given below.

## All terms at six

On spin counts zero and two set
$$
  \delta(U,V)=(dU,d_S V+\beta U),\qquad
       P_i(U,V)=T_i^{[0]}(U,V),\qquad S_i(U,V)=T_i^{[2]}(U,V).
$$
The subscript $i$ is the relative determinant order. Use
formal scalar traces of dimension $128$ in $P_i$.
For $S_i$ take the full input indicated by its argument.
On the ordinary ninth $H$ use the ordinary scalar outputs
of the first two contacts from the [previous calculation](../four-spin/second-spin.md).
Use $S_2(J_{02}),S_3(H)$ from [the chosen lifts](source.md#lift-of-the-spinor-source).
Write $P_4(H)$ for a lift of the reflected fourth derivative
including its possible product of volume traces. Take $P_3(H)$
with ordinary pairings and $P_3(J_{02})$ with the four-spinor
input set to zero. The remaining pure contribution from the
four-spinor coefficient at ten is the ordered $C(F)$, where
$$
 F=\operatorname{res}\mathcal U,\qquad a=\operatorname{res}\mathcal A,\qquad
 \mathbb D\mathcal U=-\mathcal A+D_7 .
$$
Use the original [constrained equation](../four-spin/simultaneous-seven.md#the-two-evaluation-kernels)
here, **before** the fifth tangent change. In particular set
$$
 P_{\rm new}=d\widetilde H_{13}^{[0]}+P_1(L_{02})+P_2(K_{02})
           +P_3(J_{02})+C(F)+P_4(H)+\Phi(R_{13}) .
$$
This is a permissible pure lift in the [inhomogeneous
comparison](actual.md#the-inhomogeneous-error).

Use the following two ordinary composition sums, with the
full distributions of transport sites:
$$
\begin{aligned}
 \Omega_J={}&dP_3(J_{02})+P_3(\delta J_{02})\\
    &+P_1\big(P_2(J_{02}),S_2(J_{02})\big)
                 +P_2\big(P_1(J_{02}),S_1(J_{02})\big),\\
 \Omega_H={}&dP_4(H)+P_3\big(P_1(H),S_1(H)\big)\\
    &+P_2\big(P_2(H),S_2(H)\big)+P_1\big(P_3(H),S_3(H)\big).
\end{aligned}
$$
In particular neither sum contains $T_3^{[0]}$ on an
intermediate **four**-spinor term. The formula through six is
$$
 \boxed{\ dP_{\rm new}+BE+A P_{\rm old,7}
       =BO-P_2(0,V_{\rm ct})+C(a)-\mathcal J(F)
                                      +\Omega_J+\Omega_H .\ }      \tag{2}
$$
Here $V_{\rm ct}$ is the [subtracted contact](../four-spin/contact-match.md)
in the eleventh equation, with $G F-V_{\rm ct}$ the previous
combined source. In the thirteen-current projection $dP_4(H)$
itself drops out, since $P_4(H)$ first occurs with only
twenty-five skew slots at six, and projection commutes with
the differential. This does not drop it from the unprojected
comparison. The same projection need not kill the other terms
of $\Omega_H$.

To prove (2), the first and second pure identities are
$$
\begin{aligned}
 dP_1(L_{02})&=-P_1(\delta L_{02}),\\
 dP_2(K_{02})&=-P_2(\delta K_{02})
                   -P_1\big(P_1(K_{02}),S_1(K_{02})\big).
\end{aligned}
$$
Use the [pure first](../spin-contact.md) and [second
derivatives](../second-contact.md) before discarding any
grades of the two-spinor inputs. The ordered term satisfies
$$
 dC(F)=C(a)-B\Theta F-P_2(0,GF)-\mathcal J(F).
$$
Indeed $d_S F=-a+\operatorname{res}D_7+
\operatorname{res}_{\rm fin}\operatorname{pp}Y_{\mathcal U}$
with $Y_{\mathcal U}$ the rational component. The ordered
third derivative cannot lower $D_7$, and the [pole
identity](ordered.md#filtering-the-finite-residue) kills the
last term.

Insert these three formulas and the definitions of $\Omega_J$
and $\Omega_H$, adding $BE$ from (3) of the source calculation.
The terms with the spinor input of $P_1$ cancel except for $BO$,
since $BGQ=0$ by [exchange](../four-spin/jacobi.md#an-arbitrary-four-spinor-input).
The pure input of $P_1$ is the negative previous pure residual
through seven. Its star is zero here by the matched bulk solution.
Thus it gives precisely $-A P_{\rm old,7}$. The pure input
of $P_2$ vanishes through seven by matching at eleven. Its
spinor input with the minus sign removed is
$$
 d_S K^{[2]}_{02}+\beta K^{[0]}_{02}
                +S_1(J_{02})+S_2(H)+G F .
$$
By the previous equations this equals $V_{\rm ct}$ through six
modulo the old Clifford cutoff. The [theta
estimate](../four-spin/four-arms.md#the-two-loop-cutoff)
kills that cutoff and never lowers the seventh spinor error.
The remaining pair of inputs to $P_3$ vanishes by the matched
tenth pure equation through eight and the [all-grade tenth
spinor equation](../four-spin/high-ten.md) through seven.
The bulk star of $R_{13}$ is closed through six by the
interior solves. This proves (2). The [sign replay](source.py)
expands these cancellations with separate letters for every
composition.

## Cancellation through five

For the [tenth fifth and sixth rows](../four-spin/ten-six.md)
the variable-dimension differentiated identity gives, through
five,
$$
                   \Omega_J=-T_3^{[0]}(\beta J^{[2]}_{02}) .
$$
The operation on the right is the ordinary four-spinor contact.
Indeed the positive-order Hessians vanish by the [small-colour
test](../four-spin/third-contact.md#the-positive-order-defects).
The order-zero Jacobi defect needs four internal flags. It
can contribute only on the all-open three-loop graph, hence
only on $J^{[2]}_{02}$ at five. This coefficient has one
ordinary bracket. In the two-cubic core the two returns to the
Jacobi vertex have at most thirteen actions together, with the
bracket counted as one. The [plane sum](../four-spin/jacobi.md#contraction-with-the-jacobi-tensor)
kills a return with at most six. In the four-arm core the
opposite mark would need four spin flags. This proves the
identity, using the scalar evaluation of $S_2(J_{02})$ through
five from [the source calculation](source.md#lift-of-the-spinor-source).
The $P_3(\delta J_{02})$ in $\Omega_J$ omits the displayed
four-spinor input, which explains the sign.

Likewise through five one has
$$
                     \Omega_H=-T_3^{[0]}((TH)^{[4]}) .
$$
In the variable-dimension identity the fourth derivative
on $H$ itself has no support there. This remains true with
a second wall mark for a Hessian defect. The same bounds on
old vectors and spin flags apply at the first mark, since the
other wall mark cannot add bulk potentials or change the
parity of spin valence. They vanish for every placement by
the [loop list](source.md#actual-equations-and-support).
A lower bulk defect is unchanged by the colour extension
and is zero. The term $T_4^{[0]}(\delta H)$ is absent by the
same bounds, since the pure, two- and four-spinor inputs of
$\delta H$ start no earlier than those of $H$. Six-spinor
inputs cannot enter there. In the compositions only the term
displayed on the right is missing from $\Omega_H$.
In particular the first followed by the third contact includes
the six-to-four hexagon on $Y_5$, and the reverse composition
uses the full $S_3(H)$ through five. Its possible omitted
grades in the scalar calculation are killed by $B$.

Finally $a$ starts at five, where it is the signed lift of
$$
           \beta J^{[2]}_{02}(5)+A C_6+R_0 Y_5 ,
$$
including the low motion of the pole at infinity. Here $R_0$
is the six-to-four hexagon with no extra vectors. This follows
from the [fifth equation](../four-spin/ten-four-free.md#the-source-at-five)
before the tangent adjustment. The last two terms are exactly
$(TH)^{[4]}$ at five. Each ordinary term has a whole small
pair, so the [finite-root rule](ordered.md#filtering-the-finite-residue)
gives $C(a)=-\Omega_J-\Omega_H$ through five. The contact
$V_{\rm ct}$ starts at six. This reduces (2) to $BO-\mathcal J(F)$.

There is no ordered term below four. At four the [free
coefficient](../four-spin/eleven-free.md) has a whole
bracket pair in every term. The same is true with a bracket
or metric for the tangent change
$\mathcal L=(\mathcal P(U_4-J_2(5)^{(1)}),0)$ at five.
The [ordinary Jacobi test](ordered.md#the-jacobi-term-on-ordinary-pairings)
therefore kills both. This gives (1) with
$F'_5=F_5+\operatorname{res}\mathcal L$.
Its gauge differential is zero in the [separate
quotient](../four-spin/ten-four-ordered.md). Negative transpose
makes the exclusions $m_i-u_i\ge6$ the same as $m_i-u_i\ge7$
in centered momenta. The ordered Jacobi test on high pairs
thus makes (1) independent of representatives in that quotient.

## Role of the seventh residuals

In the direct pure equation (2) only $P_{\rm old,7}$ is lowered.
The $V_{\rm ct}$ subtraction is retained once. The previously
moved eighth-row tree already occurs once in the old equation
and must not be added a second time. If one constructs the
two further lifted consistency equations, an old seventh
spinor or paired residual can reach six only by the same tree
$A$, or its shifted version $(B',Y)\mapsto(AB',-AY)$.
The preceding determinant has the same spinor count in each
case. A lower count could contribute by a tree with metric
partners only on an earlier pure or two-spinor error, already
zero at those determinants. A loop cannot lower count at
relative order one. The [projected lowering identity](inflow.md)
uses precisely these three old terms, without solving for
unprojected seventh primitives. It assumes the remaining
formal identities. Neither (1) nor (2) alone proves those
hypotheses or shows that the ordered Jacobi term of the
adjusted fifth coefficient vanishes.
