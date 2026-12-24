# Homogeneous paired sources from five through seven vectors

Use the ordered pairing $(12),(34)$ on four spinors at
determinant ten, with the [two separate relative orders](ten-grade.md).
Let $C_h$ have $h$ vectors, $20-h$ skew arguments and $50+h$
derivatives, for $h=5,6,7$. On pair $i$ write $2m_i$ for its
even exterior degree and $u_i$ for its momentum order with
the sum fixed. Take the quotient by the sum of the terms
with $m_i-u_i\ge6$ on **either** pair. Take the differential
$d_S$ of the abelian spinor extension, with $d_g$ the gauge
part and $\nabla$ the remaining point transport. Suppose
$$
       d_g C_5=0,\qquad
       \nabla C_5=-d_g C_6,\qquad \nabla C_6=-d_g C_7 .            \tag{1}
$$
Let $G_{\rm pair}$ be the four-to-two hexagon with the
[paired projection](nine-high.md#a-finite-quotient-before-the-paired-contact)
understood, and $B$ the two-to-zero hexagon. Then for
$C=C_5+C_6+C_7$ there is a degree-twenty-six two-spinor $J$
such that through seven vectors
$$
      d_S J=G_{\rm pair}(C),\qquad
                     \pi_{11} B J\in\operatorname{im}d .           \tag{2}
$$
In the first equation discard $f=m-l\ge7$, $L=2a+m+l<17$,
any cyclic Lie degree at least four and open Lie degree at
least three at $L=17$, as in the [eleventh pair](eleven-spin.md).
Here $a,m,l$ count cycles, paths and relative spinor order.
There is no further quotient on higher matrices or path counts.
The second equation is in the formal pure complex with its
ordinary differential $d$ and eleven cyclic factors of Lie
degree two. The result concerns homogeneous differences of
the paired data. Lower vector counts and the prescribed
inhomogeneous differential need separate treatment.

## A primitive with independent coefficients

The separate cutoffs before (1) are differential. An action
using a within-pair derivative can remove at most one exterior
pair. Without such a derivative the two actions combine to a
commutator, preserving their degree. Transport can restore
at most the lost order in the same momentum, by the sum and
difference calculation of the [two-order test](ten-grade.md#two-orders-at-infinity).
Integrating off the first spinor and taking the formal adjoints
preserve both upper order bounds. Equivalently use the sum
of the momenta on the second pair, together with one momentum
on each pair. Each of the two transpositions is then a
translation and reflection on just its own relative momentum,
with pair sums fixed. Pair exchange permutes the two cutoffs.

A discarded pair cannot be traced against five skew actions.
If it remains external the relative order is at most $u_i$,
since only its sum is changed by the new labels. Thus
$m-l\ge6$ and negative transpose raises the cutoff to seven.
In the centered momentum the sign of transpose is exactly
$(-1)^{m-l}$. Hence $G_{\rm pair}$ is well defined in the
target quotient.

Use independent fields with assigned counts $5,6,7$ as in the
[operator construction](nine-high.md#independent-operators).
Each is an ordered scalar-output operator on the skew arguments
and the three spinors remaining after integration by parts.
For $C_5$ impose the kernel of $d_g$. Take the coefficient
classes before projecting orderings, so that the eventual
formal adjoints also differentiate coefficient jets. The
positive gauge map acts on all operator arguments at the point
and intertwines transport. Take finite order bounds containing
the given coefficients and the indicated images. Impose (1)
on the independent fields with $\nabla C_7=0$. This differential
squares to zero by $d_g^2=0$ and naturality. Substituting the
actual coefficients commutes with it through seven since a
discrepancy first has eight vectors.

For $S=G_{\rm pair}(C)$ on the independent fields, including
all vector sites of the hexagon, the
[paired identities](jacobi.md#an-arbitrary-four-spinor-input)
give
$$
                         d_S S=0,\qquad BS=0 .
$$
The first holds modulo $f\ge7$ and the second holds on formal
pure traces. Their proofs use the integrated pairing with the
negative transposes and pair exchange. They apply with free
coefficient jets since the contraction differentiates only
the spinor flags. Keep the outgoing test through eight on the
independent fields.

The two-spinor quotient in (2) has zero cohomology in degree
twenty-seven on these fields through eight. Filter first by
assigned counts so the triangular extra differential drops
out, then by explicit vector count. At total vector count
$h\ge5$ the skew degree in degree twenty-eight is $q=26-h\le21$.
The high filtration $f\ge7$ in that degree has zero gauge
cohomology. Indeed at fixed order the
[gauge comparison](../README.md#the-open-paths) leaves $s$ metric
cycles and $x,b,c$ singleton, triple and quintuple paths,
respectively. Thus
$$
 \begin{aligned}
 q&=2s+x+3b+5c,\qquad m=x+b+c,\qquad x\le5,\\
 L&=2s+m+l\le q+x-b-3c-7\le q-4\le17 .
 \end{aligned}
$$
Here $b+c\ge2$ follows from $m\ge7$. At equality the open
Lie projection has removed the longer paths. This excludes
the high group, including the outgoing vector cutoff.

Consequently in degree twenty-seven one can remove a
high-filtration error. Without that cutoff apply the
[singleton contraction](eleven-spin.md#the-remaining-paths).
At $L=17$ only first-jet singletons would be possible and
they are contracted. At $L>17$ the remaining odd path count
at order zero requires
$$
                        q\ge L+2\ge21,
              \qquad q=25-h\le20 .
$$
This proves the vanishing. All comparisons can be taken on
negative transpose by projection. In particular $S=d_S J$ in
the indicated quotient on the independent fields. The proof
gives a primitive with no explicit vector-lowering step.

## Projected boundary

Every discarded term in $S-d_S J$ is killed by $\pi_{11}B$
by the scalar bound $2\,\#\mathrm{cycles}\le2a+m+5-v$ with
$v$ extra vectors. At $L=17$ equality forces every path to
be paired with a single skew letter. Hence the
[first derivative identity](../spin-contact.md) gives
$d\,\pi_{11}BJ=0$ through eight.

In the pure comparison integrate off the independent
coefficient jet. The [cyclic comparison](../../current.md#relative-colour-calculation)
leaves eleven closed two-forms in gauge degree twenty-two.
The remaining explicit vector degree for label $i$ is
$$
\begin{array}{c|rrr}
i&5&6&7\\\hline
29-22-i&2&1&0\\
30-22-i&3&2&1
\end{array}
$$
including the outgoing row. Filter first by the labels and
then by the argument jet orders in each operator. All remaining
operator indices are upper, dual to scalar-argument derivatives.
Their weight cancels those derivatives in the initial four-spinor
term. The two hexagons contribute ten further spatial derivatives.
The [rank-four scaling](../marked-scaling.md#point-assertion)
therefore leaves base weight $10(2+v'+u')\ge20$, with $v'$
vertical ghosts and $u'$ vertical upper indices. The complement
has codimension three, so the three point groups in degrees
two through zero vanish. Lift through the finite filtrations
and substitute the actual fields. This proves (2) without an
outgoing hypothesis on the actual $C_7$.

In particular if two full eleventh lifts have the same pure
classes in (1) of the [homogeneous calculation](eleven-spin.md)
and their remaining sources differ by $G_{\rm pair}(C)$,
one can absorb this difference by (2) before applying that
calculation. Both steps preserve the projected class. Terms
from a lower-vector preimage are not covered by (1).

Run `python3 -IB eleven-paired.py | cmp - eleven-paired.log`
for the two order cutoffs and gauge-page counts.

## Keeping the seventh error

More generally allow the right hand side of the last equation
of (1) to include the ordered residue of $D$, where $D$ has
assigned count seven and takes values in the gauge cycles of
the [constrained kernel](constrained.md). Thus
$d_SC=\operatorname{res}D$ through seven, with the paired
projection on applying $G$. The residue is natural in the
quotient of (1). Indeed a principal part of a low local term
has zero paired class there by the end count. One may project
to the even degrees on both pairs before this assertion, and
apply negative transposes and pair exchange after integration.
Use $G D$ for $G_{\rm pair}(\operatorname{res}D)$.

With $J,Z$ the universal operators in
[(2) of the triple calculation](triple.md#universal-operators-on-the-paired-error),
there is an ambient two-spinor cochain $U$ through seven with
$$
           d_S U=G_{\rm pair}(C)+JD,\qquad
            \pi_{11} BU+ZD\in\operatorname{im}d .                \tag{3}
$$
Here the $J$ of (2) above is replaced by $U$. The correction uses
only $J_0 D,Z_0 D$ on the actual seventh component.

To prove this, add the independent coefficient $D$ at assigned
count seven. Use the translation generators of its point
module as in the triple calculation. Integration by parts
and passage to ordered scalar-output operators give the linear
map $\operatorname{res}D$ into the quotient of (1), retaining
derivatives on the dual coefficients. It commutes with
transport and has gauge differential zero there. Declare
$$
 \nabla C_5=-d_gC_6,\qquad
 \nabla C_6=-d_gC_7+\operatorname{res}D,\qquad
 \nabla C_7=\nabla D=0.
$$
This differential squares to zero. The change from specialized
fields first affects the equation at eight. Use the universal
operators also at **one** explicit vector in the independent
calculation. Then through eight
$$
 \begin{aligned}
 d_S(G_{\rm pair}(C)+JD)&=-GD+GD=0,\\
 \pi_{11}B(G_{\rm pair}(C)+JD)&=d(ZD).
 \end{aligned}
$$
Solve for $U$ by the two-spinor vanishing above with assigned
counts $5,6,7,7$. Anticommutation gives
$d(\pi_{11}BU+ZD)=0$. For the new label the remaining explicit
degree on pure gauge cohomology is zero. Its dual translation
generators again have only upper derivative slots and the
two extra determinants. Hence the same rank-four contraction
proves (3), followed by specialization.

In particular for a change of the triple by
$(\Delta A,\Delta V,\Delta D_7)=(0,G_{\rm pair}(C),-D)$ the
change of its [corrected projection](triple.md#the-projected-triple)
after using $U$ is $-\pi_{11}BU-ZD$ modulo a pure boundary.
This fixes the sign of both operators. When the input contains
$-G_{\rm pair}(C)$, reverse all three signs together.
