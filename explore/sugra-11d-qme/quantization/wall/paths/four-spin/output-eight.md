# Closure of the corrected metric projection

Use the matched lower solution with the
[full tenth equation through seven](high-ten.md), the free
five-vector six-spinor representative with $Y'_6=0$, and
the [ordinary seventh representative](three-seven.md).
The [outgoing triple](outgoing.md) on this solution has
zero image in the eleven-metric projection. Consequently
the corrected projection at seven is transport closed and
hence transport exact by the [seventh-vector theorem](triple.md).
The argument uses no free six-spinor equation at eight.

Keep $H=(P,Z,C)$ with the ordinary four-spinor input through
eight and zero above. The pure and two-spinor inputs keep
all higher terms. Write $J=(J_0,J_2)$ for the tenth pair,
$K_0$ for the pure eleventh lift and
$$
        E^{10}=d_SJ_2+\beta J_0+(TH)^{[2]} .
$$
All terms here use their **full** grades. Use $A$ for the
vector-lowering tree, $G$ for four-to-two and $R$ for
six-to-four. As in the [contact comparison](output-contact.md)
write $D_H=(TH)^{[4]}$, $W$ for the signed chiral correction
and $V$ for the contact primitive. Write $\widetilde A$ and
$\widehat\beta$ for the shifted operations of the
[point calculation](output-maps.md). In particular the
ordinary spinor bracket has a rational Jacobi component
in $\widehat\beta$.

## The ninth equation on the paired input

Write $M=C'(8)$ for the reduced ordinary row and let
$\Delta=(B_\Delta,0)$ denote the extra eighth principal
part of [the matching](matching.md#where-the-extra-term-starts).
It has finite poles, is gauge closed and has no relative
spinor derivatives. One can take a low meromorphic paired
coefficient $C_9^*$ with nine vectors such that
$$
              d_X\Delta+\mathbb D_g C_9^*
                   =-(\mathcal P X_9,Y_{\mathcal J}(Z_9)),       \tag{1}
$$
where $X_9=(d_SC+\beta Z)_9=d_X M+\beta Z_9$.
Here $Z_9=Z'_9$ and $d_XP_8^{(2)}=0$ on the metric replacements.

Indeed start from the [shifted solution](matching.md#separating-the-eighth-row)
on $(M,C'_{\ge9})$. Undo the low Laurent moves on the
ordinary principal part of $M$ and on the source, keeping
the additional regular local correction. This is allowed in
the [low meromorphic complex](output-maps.md#a-low-meromorphic-comparison).
The two brackets of $M$ use only their sum momenta. In the
source $(\beta-\beta_D)Z'_9$ one new pair is a bracket.
Both poles are therefore low by the small-pair test.
The restored rational terms stay low. In fact the earlier
bound $p-j+u\le6$ is the mean of the two local grades,
and undoing each low move adds only low terms. At eight
the shifted preimage is exactly $(\mathcal P M,0)+\Delta$:
the original cone primitive starts at nine, and the regular
change at eight uses gauge-closed first jets with no spinor
derivatives, giving no rational differential there.

At nine the rational Jacobi tensor of the source is
$Y_{\mathcal J}(Z_9)$. This follows from the unique
[rational lift on the intact words](source-poles.md#killing-the-jacobi-principal-parts)
before restoring their at most three matrices. Removing
$\beta_D$ in the bracket source does not affect the
Jacobi insertion, since the metric replacement gives
$d_g^S Z_9^{(1)}=-\beta_D Z_9$. Add
$(\mathcal P Z_9^{(1)},0)$ to the nine-vector paired
preimage. One spin metric on this term gives the low-pole
bound. These operations prove (1).

Let $G_0\Delta$ use all Clifford grades of the finite
residue and set $e=E^{10}_8+G_0\Delta$. Then
$$
 \begin{aligned}
  E^{10}_{h\le7}&=0,\qquad d_g^S e=0,\qquad e\in\{m-l\ge7\},\\
  E^{10}_9&=-G_0 C_9^*-G_1\Delta\pmod{m-l\ge7}.                 \tag{2}
 \end{aligned}
$$
The first line follows from the [outgoing equation](high-ten.md#using-the-outgoing-equation)
on the ordinary eighth row and the finite paired correction.
For the second use [matching through nine](matching.md) and
the same two low Laurent moves, which have zero contraction
in this quotient. The metric replacement included in $C_9^*$
has its ordinary contact by the small-pair calculation.
Corrections to $J_2$ in the high filtration do not affect
the second line. We will use it only in the lowering tree.

## The actual sixth spinor count

Let $Y$ consist of all three metric replacements
$P^{(3)}+(Z')^{(2)}+(C')^{(1)}$ through eight together
with the ordinary $Y'$ through seven, extending $Y'_8$
by zero. Put
$$
       W_6=(\beta-\beta_D)C'(8)+d_XY'_7 .
$$
The subscript here is the number of spinors. The
[metric calculation](three-seven.md#the-outgoing-equation)
gives, before tracing,
$$
            d_S Y+\beta C=W_6\quad(h\le8),\qquad
                        d_g^S W_6=0 .                            \tag{3}
$$
The difference is supported at eight. The gauge equality
follows directly from the whole first-jet marks and the
variation formulas on $E_2,E_4,B_3,B_5,C_4$. Thus $W_6$
has the three-bracket form of the third point map with
nine skew letters. In (3) no claim is made that $W_6$
is zero on free tensors.

## The two ordinary derivative identities

Let $S=\beta K_0+T^{[2]}J+T_2^{[2]}H$. Through eight
the two identities needed in the
[source test](outgoing.md#a-source-test-with-the-unknown-lifts-eliminated)
are
$$
 \begin{aligned}
 d\big(T^{[0]}(K_0,0)+T_2^{[0]}J+T_3^{[0]}H\big)+BS
                      &=-T_2^{[0]}(0,E^{10}),\\
 d_SS &=-G\beta J_2-G D_H-W-T^{[2]}(0,E^{10}).
 \end{aligned}                                                       \tag{4}
$$
The pure equation holds in formal traces and the second in
the two-spinor quotient. For the first extend the
[third derivative identity](third-contact.md) by one vector.
The order-zero Jacobi Hessian on a pure output is necessarily
the all-open three-loop graph, since two spin cycles on the
quartic insertion would exhaust a mixed two-loop graph.
It cannot lower the vector number. Its inputs at eight still
use only a metric or one skew action per pair. The same
thirteen-action and parallel-arm bounds therefore kill
every such Hessian. The positive-order defects are the
same lower defects as in that identity. In $T_3^{[0]}\delta_0 H$
the four-spinor equation is used only through eight. The
full pure and two-spinor equations cover ten and nine
respectively by the [cutoffs](../../twelve.md#vector-counts-and-internal-spinors).
Combine this identity with the pure second and first
derivative equations. The pure $dK_0$ is needed through
nine and $dJ_0$ through nine, available by matching.
This leaves precisely the first right side of (4).

For the second line use the
[two-spinor second derivative](second-spin.md#the-signed-correction)
through eight. In $T_2^{[2]}\delta_0 H$ a four-spinor
input is consumed only by a theta and never lowered.
The same bound applies to the Jacobi theta. A higher
spinor input cannot occur. Thus the signed correction
is still $W$. Add the [first derivative on the tenth pair](second-source.md#combining-the-derivatives)
with full $J_2$. The $K_0,J_0$ equations have the required
one extra vector. This proves (4) and retains the tree on
$E^{10}_9$, even when its paired input at nine is not an
ordinary spinor tensor.

## Substitution in the outgoing triple

Use the extension of the tenth source
$$
       \mathcal A=\widehat\beta J_2+\mathcal H
              +(\mathcal P RY,0)+\widetilde A(\Delta+C_9^*) .
                                                                    \tag{5}
$$
Here $\mathcal H$ includes the polar and regular choices
in the [ordinary comparison](output-contact.md). On all
other terms the low Laurent moves can be omitted for the
ambient test. Indeed adding any such $\mathbb D(0,L)$
does not change $\mathbb D\mathcal A$, and its contact
is zero by low meromorphic comparison. Through seven
one recovers the constrained source by making these
moves with the original signs. The extra eighth tree
occurs only once. Its nine-vector continuation is needed
only at eight.

For the first component of (4) in the outgoing calculation
the subtraction $BV$ vanishes. In the second,
$G(\mathcal P RY,0)=0$ by the whole surviving pair and
exchange. Thus, denoting the outgoing triple by
$(P_{\rm out},F_{\rm out},K_{\rm out})$,
$$
 \begin{aligned}
  P_{\rm out}&=-[T_2^{[0]}(0,E^{10})]_8,\\
  F_{\rm out}&=[-T^{[2]}(0,E^{10})+G\widetilde A(\Delta+C_9^*)]_8 .
 \end{aligned}                                                       \tag{6}
$$
For $K_{\rm out}=-[\mathbb D\mathcal A]_8$ use (2) of the
ordinary comparison, $\mathbb D\widehat\beta=-\widehat\beta d_S$
and $\widehat\beta\beta=0$. Before adding the last term of
(5), the answer is
$$
 \widehat\beta E^{10}_8 +(\mathcal P R_0 W_6,0)
                     +\widetilde A(\mathcal P X_9,Y_{\mathcal J}(Z_9)).
$$
The last term cancels by (1), since
$$
 -[\mathbb D\widetilde A(\Delta+C_9^*)]_8
    =-\{\mathbb D,\widetilde A\}\Delta
      +\widetilde A(d_X\Delta+\mathbb D_g C_9^*).
$$
The rational part is essential for this cancellation.

Substitute (2) in (6). The second pure contact kills the
high filtration and does not lower vectors on this input.
Only $A$ sees $E^{10}_9$, and it kills the discarded
grades in the quotient. Its term on $G_0 C_9^*$ cancels
$G_0\widetilde A C_9^*$ by the disjoint cuts. Denote the
zero-vector part of the first loop by $T_{\ell,0}$,
and the zero-vector part of the second pure operation by
$T_{2,0}^{[0]}$. The result is
$$
 \begin{aligned}
  P_{\rm out}&=T_{2,0}^{[0]}(0,G_0\Delta),\\
  F_{\rm out}&=-T_{\ell,0}^{[2]}(0,e)
       +T_{\ell,0}^{[2]}(0,G_0\Delta)
       +A G_1\Delta+G_1\widetilde A\Delta,\\
  K_{\rm out}&=\widehat\beta e-\widehat\beta G_0\Delta
          -\{\mathbb D,\widetilde A\}\Delta+(\mathcal P R_0 W_6,0).
 \end{aligned}                                                       \tag{7}
$$
These are exactly the zero-change components of the
[three point maps](output-maps.md#the-maps) on $e,\Delta,W_6$.
All three point inputs are gauge closed. Their skew
degrees are $23-8=15,\ 18-8=10,\ 17-8=9$.
The point comparison and translation splitting therefore
give $I(P_{\rm out},F_{\rm out},K_{\rm out})=0$ also on
the integrated expression. The [one-vector homotopy](outgoing.md#the-one-vector-homotopy)
identifies this zero with the outgoing derivative of the
corrected metric coefficient.

Run `python3 -IB output-eight.py | cmp - output-eight.log` for
the signed operator compositions, one-vector homotopy, old
current bounds and the three skew counts.
