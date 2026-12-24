# Two identities for the difference of the four-spinor contacts

Use the [ordinary source](ten-principal.md), with $T,T_2$
the two positive wall derivatives, $\delta$ the complete
order-zero derivative, $d_S$ the differential with abelian
spinors and $\beta$ the replacement of a skew input by
$Q=[\Psi,\Psi]/2$. For two-spinor outputs keep the quotient by
$m-l\ge7$, with $2m$ exterior degree and $l$ relative spinor order.
Let $G$ close two spinors of an ordinary four-spinor coefficient
using the scalar trace of dimension $128$. Write $B$ for the
two-to-zero hexagon.

## Inputs

Keep just the following part of the ninth insertion $H$,
one [row](high-mark.md#three-fourth-traces-and-the-mixed-quintuple-at-eight-and-seven-vectors)
at a time. The number $s$ counts the old metric currents $D$.
The two-spinor component $Z$ has seven vectors. The four-spinor
component $C$ has six or seven.
$$
\begin{array}{c|c|c|c}
 s&Z&C(6)&C(7)\\\hline
 5&B_3D^5&E_2D^5&Z^{(1)}\\
 4&B_5D^4&E_4D^4&Z^{(1)}\\
 3&B_3C_4D^3&E_2C_4D^3,\ B_3B_3D^3&Z^{(1)}
\end{array}
$$
Here $B_j,E_j$ are the [symmetric marks](six-reduced.md)
with one and two brackets, $C_4$ the fourth trace and $(1)$
the spin metric replacement in one $D$. Retain the full
differential operators on these slots. A row means the
corresponding summand of the matched solution, with
$d_SC=-\beta Z$ and $d_S Z=0$ through seven. These equations
separate on the free expressions. The metric replacement
and the variation on a metric slot have the same missing
old slot on both sides.

Allow the replacement $D\mapsto D+D_{\rm ext}$ in the table,
where $D_{\rm ext}$ is an independent closed two-form with
its ordinary transport. The spin metric replaces only an
actual $D$. Likewise allow $C_4\mapsto C_4+C_{4,\rm ext}$
with a second independent closed form. In particular the
bracket variation of the latter sum is still $4\partial B_3$.
The equations persist since the free transport equations hold
on arbitrary closed slots and the extra slots have no bracket
variation. In the term $B_3 B_3$ no fourth trace is replaced.
Polarize the extra fields if there are several slots.

Set
$$
   D_H=(TH)^{[4]},\qquad N=N_0(H)+N_1(H),\qquad Y_N=Y_0+Y_1 ,
$$
with the [two signed Hessians](ten-principal.md#the-differentiated-identity)
and their rational lifts. In this calculation $W$ is the
[order-one chiral correction](second-spin.md#the-signed-correction).
The following equations hold through seven vectors.
$$
 \begin{aligned}
      d_S D_H&=-N+U,\\
      d_SY_N&=-Y_{\mathcal J}((TH)^{[2]}),\\
      d_S W&=-G N,\qquad BW=0,\\
      \operatorname{ev}(G D_H+W)&=G_{\rm actual}(D_H).
 \end{aligned}                                                       \tag{1}
$$
Here every term in $U$ has a pair satisfying the
[small-pair bound](finite-pair.md). A tree in $D_H$ at an
eighth input omitted from this table also has this property
on the ordinary coefficients. In the second equation it is
enough to keep the indicated two-spinor contact through seven.

## Commuting with the square of the derivative

First leave any test fields fixed. On arbitrary wall insertions
write $N_{\rm full}$ and $M_{\rm full}$ for the negative
coefficients at orders one and two of the square of the wall
derivative. In particular
$$
 \begin{aligned}
 \mathcal J&=\delta^2,\qquad N_{\rm full}=-(\delta T+T\delta),\\
 M_{\rm full}&=-(\delta T_2+T^2+T_2\delta).
 \end{aligned}
$$
Thus $\mathcal J$ varies a spinor by the three-spinor Jacobi
expression, and the heat identity identifies $N_{\rm full}$
and $M_{\rm full}$ with the two orders of the signed Hessian
on the initial defects. On ordinary metric diagrams all these
operator identities follow first in large dimension as in
[the first-order calculation](ten-principal.md#the-differentiated-identity).
A derivative commutes with its square. Equating the two positive
orders gives
$$
 \begin{aligned}
 \delta N_{\rm full}-N_{\rm full}\delta
       &=T\mathcal J-\mathcal J T,\\
 \delta M_{\rm full}-M_{\rm full}\delta
       &=-T N_{\rm full}+N_{\rm full}T+T_2\mathcal J-\mathcal J T_2 .
 \end{aligned}                                                       \tag{2}
$$

On $H$, $\mathcal J H=0$ already by invariance of each spin
metric and $[Q,Q]=0$, including all whole derivatives, as in
[the six-spinor variation](six-contact.md#the-source-before-evaluation).
The pure components of the two Hessians vanish by the
[pure calculation](../second-contact.md#the-hessian-terms).
The two-spinor component of $N_{\rm full}H$ vanishes in every
grade. A Jacobi return has at most one old and four new
actions, so the [three plane sums](jacobi.md#contraction-with-the-jacobi-tensor)
suffice. This holds also at eight, needed by the outer tree.
On $TH$ the same output of $N_{\rm full}$ vanishes in the
quotient since the two external flags are undifferentiated
at the Jacobi tensor, whatever the old matrix.

The four-spinor part of $N_{\rm full}H$ is $N$. In
$N_{\rm full}\delta H$ this part is zero through seven on the
coupled equations. Indeed the two marks in the hexagon or
open bracket use no vector cut. A six-spinor term cannot
supply the output, since the initial Jacobi defect would
retain at least two more spinors and the open bracket cannot
consume enough. The first line of (2) therefore gives
$d_S N=-\mathcal J((TH)^{[2]})$. Take principal parts.
Their rational preimages give the second line of (1),
since the difference is a global section of at most eight
paths by the [two cut counts](ten-principal.md#closing-the-rational-equation).

On two spinors $M_{\rm full}H=W$ by the
[parallel return estimate](six-contact.md#the-order-zero-jacobi-hessian-on-two-spinors)
and the signed correction formula. The same test on $\delta H$
gives zero in this output. A four-spinor input in this test
can enter the order-zero Jacobi Hessian only with both marks
trivalent in an all-open theta. It cannot enter the other
two-spinor Hessians. A six-spinor input is excluded. The
two-spinor part uses the equation through seven, since $W$
cannot lower the vector count. There is no two-spinor output
of $\mathcal J T_2$ since $\mathcal J$ acts only on spinors.
Thus in the second line of (2) just $-GN$ remains. Also
$BW=0$ by the [degree bound on $W$](second-spin.md#support-of-the-correction).

For the first equation in (1) the remainder is
$-\beta (TH)^{[2]}-(T\delta H)^{[4]}$. A bracket supplies a
whole new pair. In $T\delta H$ the hexagon only sees the
six-to-four term $R(\beta C)$ on three ordinary pairs, leaving
a whole pair. Any omitted eighth equation enters only by a
tree, which leaves the pairs of $d_X C(7)$ or inserts a spin
metric. This proves the claimed bound.

To restore transport on the independent closed forms, apply
their variation by the product rule. The open hexagon, open
bracket and the two Hessians $N,W$ in their stated outputs
do not differentiate a test vector field, so varying the
independent fields commutes with their insertions with the
graded sign. In $N_{\rm full}\delta H$ and $M_{\rm full}\delta H$
the terms from transport of the tests cancel those on the
left in (2). In the order-zero Jacobi theta the transported
mark is still a product of the same planes and metrics,
so the same parallel estimate applies. A commutator with a
tree differentiating a transport vector retains the old pairs
or inserts a spin metric. It can be included in $U$.

For evaluation retain $T_2\delta H$ when the test fields are
fixed. The [second-contact comparison](second-spin.md#actual-evaluation-of-the-lift)
applies term by term other than $G D_H$ and $W$. In particular
a four-spinor term of $\delta H$ with the test transport still
missing has just the old pair types with a transport on the
test coefficient. The two-spinor term has a single skew action
or a metric. On a theta a closed pair has at most
$4+2+1=7$ actions. The pure bracket of an omitted odd term has
$m=7,l=0$. All trees preserve evaluation, and no second
four-spinor insertion occurs in this comparison. Subtracting
the scalar and actual identities proves the last line of (1)
also with the external forms.

## The independent six-vector test

For just the gauge comparison at six use a four-spinor test
$C_*$ made with two independent skew labels, as a product of
bilinears $\langle M,Q\rangle,\langle M',Q\rangle$ with
arbitrary derivatives on the whole factors. Use the invariant
skew pairing for these brackets. General tensor coefficients
on both skew slots follow by linearity. Give $M,M'$ their
adjoint gauge variation. Thus each bilinear and its total
derivatives are closed. With these labels and jets one has
(1) in gauge degree alone, with $W=0$.

Here are details on the extra gauge terms. First use (2) with
the tests held fixed. The variation of $C_*$ on its spinors
alone equals minus the variation of its coefficients. It
inserts one gauge field on an old matrix by commutator,
before taking any whole derivatives. In the Jacobi Hessian
on four output spinors both internal flags at $C_*$ are
spinors. Indeed they have to leave only two at that mark.
The commutator therefore passes unchanged as a spectator.
It cancels with variation of the tests on $N$ and on the
rational lift. In the second identity the term
$M_{\rm full}\delta C_*$ on two spinors is zero by the
trivalent test above, with a single commutator again one
skew action. Thus $G N=0$.

In $T\delta C_*$ a cut taking two spinor flags cancels with
the adjoint variation on $D_{C_*}$. A cut on the new gauge
letter leaves at least one old bilinear intact, with all
its whole derivatives. This is again in $U$. No undifferentiated
gauge term survives in the total equation by simultaneous
covariance. The actual comparison with the tests fixed
has the same theta bound on the commutator. These arguments
do not assume that the spinor bracket acts on the two test
fields in a representation of the exceptional algebra.

For the six-vector contribution of the table, the only
four-spinor terms of the first hexagon not already covered
by the small-pair bound must cut a spinor on each original
pair. They are included in this test. Restore $M,M'$ by the
polarized exterior words afterwards. For a common symmetric
mark $E_j$ transfer derivatives off the **entire** mark
before restoring the two slots. The remaining tensor is a
covariant element of the product of the two skew slots and
old first jets. For $B_3 B_3$ retain the two full jets of
the covariant bilinears. This substitution intertwines the
abelian-spinor gauge variation because each first jet
transforms in the adjoint representation. All signs and
coefficients are the initial ones.
