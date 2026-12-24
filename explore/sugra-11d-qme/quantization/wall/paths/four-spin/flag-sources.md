# The ninth sources on the vector coefficient fields

Use the [old vector flags](vector-flags.md) with $V$ the
auxiliary vector and $X$ the base ghost. Write $[r]$ on an
input for the coefficient of degree $r$ in $V$. Here $Z$ is
again the two-spinor part of the ninth input, and the vector
ghost in the heat operations is $X+V$. Denote by $A$ the
lowering tree with two metric currents, by $B,G,R$ the
two-to-zero, four-to-two and six-to-four hexagons and by a
subscript on a hexagon its number of vector sites. In particular
$A$ cuts a $V$ slot before $V=0$ is taken. The signed left
insertion is used throughout.

## Coefficients needed at determinant nine

Use the [reduced rows](high-mark.md) after the [lower
removals](mark-removal.md), the [six-spinor equations](six-transport.md)
and the [seventh row](three-seven.md). Write $P,Z,C,Y$ in
spinor counts zero, two, four and six. As in those calculations
primes omit spin metric replacements and $\delta=\beta-\beta_D$
varies all but the old metric inputs. Put $M=C'(8)$ after the
[local removal](matching.md#separating-the-eighth-row). Keep the
[extra eighth principal part](matching.md#where-the-extra-term-starts)
$\Delta$ separately. At assignment $i=h-r\le7$ the labels are
$$
\begin{array}{c|c|c}
 \text{input}&r&i\\\hline
 P_8&1,2&7,6\\
 Z'_7&0,1,2&7,6,5\\
 Z'_9&2&7\\
 C'(6)&0,1&6,5\\
 M,\Delta&1&7\\
 Y'_5&0&5\\
 Y'_7&0&7
\end{array}                                                       \tag{1}
$$
Include all old spin metric placements allowed by $r+j\le3$,
where $j$ counts spin pairs after the placement. There is no
metric placement on $\Delta$. In particular the assignment
is always at least **five**. The only candidates at $r=3$
are $P_8,P_{10}$, each with a nonmetric factor. They can
only reach the saturated pure rows and are omitted in (1)
by the [flag bound](vector-flags.md#the-flag-bound).
If needed before a variation, retain the unvaried equations
at the higher counts as in the [change of base](vector-flags.md#a-further-variation).

In the final operator complex through $t=8$ modulo assignment
at least eight use the free equations
$$
 d_XP_8=0,\qquad d_X Z'_7=-\delta P_8,\qquad
 d_X C'(6)=-\delta Z'_7,\qquad d_X Y'_5=-\delta C'(6),              \tag{2}
$$
polarized on the retained flags by (2)–(3) of the
[coefficient construction](vector-flags.md#the-coefficient-differential).
Here and below $d_X$ in a coefficient equation includes the
spectator differential. For the last rows $Z'_9[2],M[1]$,
$\Delta[1],Y'_7[0]$ use ordinary operator transport in this
quotient. Their gauge equations are zero on the indicated
representatives. For $\Delta$ this uses its
[first-jet description](high-ten.md#the-remaining-tree-on-the-paired-residue).
An additional term on their actual transport equations first
has assignment eight. In particular $M[1]$ has no
$\delta Z'_9[1]$ source left, and $Y'_7[0]$ has no
$\delta M[0]$ source left. No statement of transport closure
is being made on the corresponding actual seventh or eighth
input. In the same way $d_X Z'_7[0]$ has no $P_8[0]$ source
in this quotient, while both variations of $P_8$ in (1)
remain in (2).

All differentials in (2) are defined on the free old slots
before evaluation. On $P_8$ use the two- and four-form jets.
On the next rows use the whole bracket marks with their old
current jets, as in the [five-vector table](six-transport.md#the-orders-on-six-spinors).
The explicit variations are natural operators and square
to zero, by the odd product rule on disjoint slots and
$\partial^2=0$ on the single marked factors. The ordered
products use their original exchange signs. These identities
and (2) give a coefficient differential. Restoring the spin
metric terms then gives the ordinary pure, two-, four- and
six-spinor equations before tracing in every required
component. At $Z'_9[2]$ only the two-spinor row is required.
A four-spinor row there would exceed the flag bound.

## The induced equations at assignment four

For an order-ten coefficient at $h$ vectors and degree $r$
in $V$, the coefficient differential requires its source at
$h+1$ vectors and degree $r$ in $V$. At $i=4$ the ninth
contribution has no explicit $X$ site, since its assignment
is at least five. Before projecting the saturated pure
row, the entire list of ninth contributions on the right
of the **negative** source equations is
$$
\begin{array}{c|r|r|l}
 \text{order-ten input}&h&r&
        \text{contribution to its differential}\\\hline
 J_0&6&2&-A P_8[3]-B_0 Z'_7[2]\\
 J_2&5&1&-A Z'_7[2]-G_0 C'(6)[1]\\
 \mathcal U&4&0&-\mathcal P\big(A C'(6)[1]+R_0Y'_5[0]\big).
\end{array}                                                        \tag{3}
$$
In the last row $\mathcal P$ takes signed principal parts,
with zero rational component before a low pole move. A
pole move adds the prescribed shifted boundary. The row
lists the source of the paired equation, regardless of
whether its unknown $\mathcal U$ is eliminated.

Indeed the first derivative can cut one old vector or use
the open loop. At assignment five the initial counts $8,7,6,5$
respectively use three, two, one and zero old vector flags.
A loop removing one spin pair is necessary to retain the
budget, or a tree consuming one flag without raising the
spinor count. This gives exactly (3). In particular the
factor two in the first variation of $A Z'_7$ acts on
$Z'_7[2]$. The first variation of $G_0 C'(6)$ acts on
$C'(6)[1]$. These operations differentiate all old vector
jets, and the tree on $C'(6)$ is present even when its
nonvector coefficient is a product of two differentiated
whole bilinears. For the pure metric part of the first
line $A P_8[3]$ drops out. The seven-metric part of
$B_0Z'_7[2]$ is to be used with the twice-varied
[oriented change](seven-old.md#the-remaining-equation).
It is the changed pure equation which has zero metric
source at seven cycles.

At zero flags the two-spinor source at six is
$-A Z'_7[1]-G_0 C'(6)[0]$. For clarity, let $U_2$ be the
zero-site tangent primitive of $C'(6)$ and $\mathscr J$
its skew variation from the [six-vector equation](ten-six.md#the-gauge-equation-at-six).
The corresponding equations at five and six are
$$
 \begin{aligned}
    J_2(6)&=J_0(6)^{(1)}-U_2,\\
    d_XJ_2(5)&=-\delta J_0(6)-A Z'_7
                                     -\mathscr J\mathcal W .
 \end{aligned}                                                      \tag{4}
$$
They include the first variation of the **whole** right hand
side, with (3) before the tangent change. For example the
single triple on seven $D$ satisfies
$\nabla w=\partial a-(A\omega-\iota_{R_{(2)}}\eta)$ in the
[one-mark notation](seven-old.md#the-remaining-equation).
A flag on $\omega$ in this equation has already been
consumed. The next variation therefore uses the two-flag
coefficient of $\omega$.

No direct $T_2 H$ enters the order-eleven coefficient
differential at assignment at most four. The largest required
output count for that check is six in the pure row and five
in the two-spinor row. A second derivative can lower by at
most one and cannot lower on losing a spin pair. Likewise
$T_3 H$ has no pure output below six by the
[vector count](../../twelve.md#vector-counts-and-internal-spinors).
There are still indirect contributions through $J$ and
through the tree on the pure eleventh primitive. None of
these counts eliminates the tree on the nine-metric part.

## Compatibility of the last ordinary and paired rows

For the full tenth pair use the equation
$dJ_0=-T^{[0]}H$. On $J_2$ keep zero flags in all Clifford
grades and one flag modulo $m-l\ge7$. The corresponding
equation, with the required metric placements in $H$, is
$$
                d_SJ_2=-\beta J_0-(TH)^{[2]}-G\Delta .           \tag{5}
$$
Here $G$ on $\Delta$ uses the finite residue. At zero flags
the extra term vanishes. At one flag the only later uses of
$J_2[1]$ are the pure hexagon with the flag retained, or
the tree with that flag consumed and two external spinors.
The former kills the high grades and the latter preserves
them in the output quotient. A pure second contact on a
spinor input is a theta and cuts no vector. The shifted
bracket on $J_2$ uses zero flags. This explains the two
different grade ranges in (5).

The specialization of (5) holds through $t=7$. At one flag
this is the [matched eighth equation](output-eight.md#the-ninth-equation-on-the-paired-input),
with the high error discarded only on that flag. In particular
the first variation uses the correction $\Delta[1]$ as well
as $M[1]$. At $t=8$ in the independent quotient a correction
from an actual ninth-vector paired coefficient with one flag
would have assignment eight and is absent. The differential
of (5) vanishes by the first contact identity and (2).
The one-flag term from $Z'_9[2]$ uses the lowering tree,
which preserves the quotient. No hexagon on the three-path
mark can enter with two old flags. The full-grade Jacobi
test on all zero-flag inputs thus has at most one old skew
action and the four ordinary actions of the return.

Here is the check on the corrected outgoing equation when
using these coefficient operations. Work in the low
meromorphic complex of the [point maps](output-maps.md),
at $V=0$ **after** all differentiations. Let $D_H=(TH)^{[4]}$
on $H=(P,Z,C)$, $W$ the chiral correction, and
$\mathcal H,V_{\rm ct}$ the comparison and the two-spinor
subtraction of the [ordinary calculation](output-contact.md).
It gives
$$
 \begin{aligned}
    G\mathcal H-d_S V_{\rm ct}&=G D_H+W,\qquad BV_{\rm ct}=0,\\
    \mathbb D\mathcal H&=-\widehat\beta(TH)^{[2]}
                                  -(\mathcal P R(\beta C),0).
 \end{aligned}                                                       \tag{6}
$$
In applying that calculation the extra term on its last
line is absent. The possible four-spinor equation at nine
with one old flag is the equation on $M[1]$ and its metric
partners just discussed. There is no $Z'_9[1]$ in the
retained fields. Every tree on an old flag of the ordinary
four-spinor inputs keeps a small pair or supplies a spin
metric. Thus the regular pole and contact adjustments use
exactly the independent old-slot calculation at six and
seven, extended to eight by its
[loss bounds](output-contact.md#the-coupled-rows).
More explicitly, the Hessians with two marks and the
hexagons cut no old vector. On their zero-flag inputs the
ordinary $Z'_7,C'(6)$ and their metric partners obey (2).
Polarization of the old $D,C_4$ commutes with their
operator equations. The only changes from the omitted
zero-flag $P_8,M$ are absent terms in those estimates.
When reintroducing spectator fields in the estimates,
a tree on the transport of such a field is still a small
pair as in the [polarized calculation](contact-defect.md#commuting-with-the-square-of-the-derivative).
Consequently the gauge primitives at each stage can be
chosen linearly on the independent operators. Their induced
terms one count higher use the **full** coefficient differential.
On specialization this gives a permissible common choice
of the previous adjustments through seven.

Set
$$
 \mathcal A=\widehat\beta J_2+\mathcal H+
         (\mathcal P RY,0)+\widetilde A\Delta ,\qquad
 S=\beta K_0+T^{[2]}J+T_2^{[2]}H ,
$$
where $\widetilde A$ has the shifted sign on the rational
component. By (2), (5), (6) and the signed bracket identity
one gets $\mathbb D\mathcal A=0$ in the retained output.
For the last term, the commutator
$\{\mathbb D,\widetilde A\}$ does not consume an old vector
by the [vector calculation](output-maps.md#passing-to-point-actions).
It cannot use $\Delta[1]$ at zero flags, and $\Delta[0]$
has been omitted. The six-spinor term cancels the
$R(\beta C)$ term of (6), and $GRY=0$ by exchange.

Assume the pure eleventh coefficient equation has been
imposed as well, including the variation of its metric
entries. Write
$$
       P_{\rm ct}=T^{[0]}(K_0,0)+T_2^{[0]}J+T_3^{[0]}H .
$$
The two remaining outgoing tests read
$$
 \begin{aligned}
    dP_{\rm ct}+B(S-V_{\rm ct})&=0,\\
    d_S(S-V_{\rm ct})+G\mathcal A&=0
 \end{aligned}                                                       \tag{7}
$$
with the first line taken on the required metric projection
if saturated nonmetric inputs are omitted. In the
[ordinary derivative identities](output-eight.md#the-two-ordinary-derivative-identities)
the only extra input from (5) is $-G\Delta[1]$ at one flag.
It cannot enter the pure second contact. In the second line
of (7) it contributes $A G\Delta[1]$, canceled by
$G\widetilde A\Delta[1]$. Only the old flag is cut here.
A cut on a site supplied by $G$ would leave the original
flag present. The same disjoint-cut identity holds with
the additional explicit transport site at $t=8$.
This proves (7) before any substitution in the independent
labels. Thus the triple $(P_{\rm ct},S-V_{\rm ct},-\mathcal A)$
is closed for the [outgoing differential](outgoing.md).
These equations do not assert that the actual eighth-row
errors vanish.

## Point bound on the ninth labels

After resolving the lower assignments, suppose a closed
pure projection is left which is linear in the fields (1),
including spatial derivatives. For eleven metric factors
the sole gauge degree is twenty-two, so the positive point
vector degree at the coefficient is
$$
                    29-22-i=7-i\in\{0,1,2\}.
$$
For twelve factors it is $5-i$, which can be nonnegative
only at $i=5$. The outgoing tests are retained at each
assignment. The [generator filtration](vector-flags.md#filtrations)
leaves only the linear tensor action on the coefficient.
The nonvector tests and all jet indices contribute upper
indices on the dual. Each old vector test can supply just
one lower index. With $v$ vertical ghosts, $b$ vertical
upper indices and $c$ vertical lower indices, the
[rank-four contraction](../marked-scaling.md#point-assertion)
has base weight
$$
                       10(3+v+b-c)\ge10(3-r)>0 .
$$
The determinant gain three is the difference $12-9$ after
assigning the input indices. The complement of the rank-four
locus has codimension three, so the indicated point groups
vanish also on polynomial jets. Applying the finite
filtrations gives a primitive through the required vector
counts. This is a vanishing on the independent ninth labels.
It presupposes that any coupled contributions at lower
assignments have been removed with their induced terms.

Run `python3 -IB flag-sources.py | cmp - flag-sources.log` for
the retained labels, the unprojected assignment-four list and
the coefficients of the first and iterated variations.
