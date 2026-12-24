# The ordinary contact comparison at eight vectors

Use $H=(P,Z,C)$ on the ordinary ninth representatives, with
four-spinor coefficient zero above eight. Write $D_H=(TH)^{[4]}$,
$N=N_0+N_1$ for its two signed Hessians and $Y_N$ for their
rational lift. Use $W$ for the signed chiral correction and
$A$ for the tree replacing a vector by two pure metric currents.
Use $Z_9=Z'_9$, since the pure ninth row has no odd vector count.
Write $d_S$ for the abelian-spinor differential, $G$ for the
ordered or ordinary contact as in the [point maps](output-maps.md)
and $B$ for the next two-to-zero contact.

There is an extension of the [comparison through seven](contact-match.md)
to eight for $D_H$. In the low meromorphic complex take
$$
 \begin{aligned}
 \mathcal H&=(\mathcal P D_H,-Y_N)+\mathbb D(0,L),\\
 G\mathcal H-d_S V&=G D_H+W,\qquad BV=0,\qquad
                                      \operatorname{ev}V=0 .
 \end{aligned}                                                       \tag{1}
$$
The individual summands defining $\mathcal H$ may require
unrestricted poles. The assertion about low grades is on
their sum. Set $\delta_0=d_S+\beta$ on all spinor counts,
using $d$ on the pure input. Through eight put
$$
 X_9=(d_S C+\beta Z)_9,\qquad
 U=-\beta(TH)^{[2]}-R(\beta C)-A X_9 ,
$$
where $R$ is the six-to-four contact. Then
$$
 \begin{aligned}
 d_SD_H&=-N+U, & d_S W&=-G N,\\
 d_S Y_N&=-Y_{\mathcal J}((TH)^{[2]})+A Y_{\mathcal J}(Z_9),\\
 \mathbb D\mathcal H
   &=-\widehat\beta((TH)^{[2]})-(\mathcal P R(\beta C),0)
                      -\widetilde A(\mathcal P X_9,Y_{\mathcal J}(Z_9)).
 \end{aligned}                                                       \tag{2}
$$
The last line uses
$\widehat\beta X=(\mathcal P\beta X,Y_{\mathcal J}(X))$,
$\widetilde A(B',Y)=(A B',-A Y)$.
The four-spinor equation at nine has not been put to zero.

## The two Hessian equations

First omit the rows of $H$ above eight. The four-spinor
equation holds through eight on ordinary paths before taking
any trace by the [local choice](eight-four.md#a-local-choice-through-eight).
The pure and two-spinor equations hold there as well.
In the [two commutators](contact-defect.md#commuting-with-the-square-of-the-derivative)
$N_{\rm full}\delta_0 H$ on four spinors and
$M_{\rm full}\delta_0 H$ on two spinors give zero for the
same reasons through eight. The two marked hexagon and open
bracket in the former do not lower the vector count and cannot
use a six-spinor term. In the latter, a four-spinor input
could enter only with both marks trivalent in a theta,
which does not lower the vector count either. The remaining
two-spinor correction $W$ has the same property. In
$T N_{\rm full}H$ the two-spinor Hessian with an extra
vector vanishes since a spin metric or a single skew action
is tested against at most four ordinary actions. A six-spinor
input cannot give a two-spinor output of $T$ or $T_2$.

The Jacobi variation $\mathcal J H$ is zero on these rows
by invariance of each spin metric and $[Q,Q]=0$. The first
commutator therefore gives $d_S N=-\mathcal J((TH)^{[2]})$
for this truncated input. The rational identity follows
by the [at-most-eight-path argument](ten-principal.md#closing-the-rational-equation).
The second commutator gives $d_S W=-G N$, and the plane
bound gives $BW=0$. In $d_S D_H$ keep $T\delta_0 H$. Apart
from $R(\beta C)$ only $A d_X C(8)$ can enter from an omitted
equation. In fact $d_X P_8=0$, and $Z_8=P_8^{(1)}$ is also
transport closed. All these statements use the truncated
input.

Restore the higher rows. The first possible contribution to
$D_H$ is a tree on $Z_9$ inserting one new spin metric. This
is a small pair. $N,Y_N,W$ are unchanged, since their
defining marked operations do not lower the vector count.
The added term in $(TH)^{[2]}$ is $A Z_9$. Since the Jacobi
insertion is even and acts on spinor slots, it contributes
$A Y_{\mathcal J}(Z_9)$ to the correction on the right in
(2). Equivalently apply the first commutator retaining
$T\mathcal J H$ at input nine. In $T N_{\rm full}H$ a
possible higher return on the three triples has undifferentiated
external spinors and $m\ge7$, discarded even after $A$.
The pure and two-spinor equations hold through nine, so
the only added term in $(T\delta_0 H)^{[4]}$ is $A\beta Z_9$.
This gives (2), including its rational sign. In particular no
ordinary Jacobi cancellation on three exterior triples is
assumed.

Every summand of $U$ has a [small pair](finite-pair.md).
In $R(\beta C)$ one whole metric or bracket pair remains,
and $X_9$ is a sum of transports of ordinary pairs and
bracket substitutions. The local grades of both terms of
$d_SY_N$ are low by the avoiding-pair bound. After the
Laurent move of $\mathcal P D_H$ the polar part of
$-Y_N-d_S L$ is $-(\mathcal P U)_\infty$, hence low.
As in the [pole comparison](contact-match.md#moving-the-pole)
it remains to solve the regular high part by a gauge
primitive and to find $V$ for the contact difference.
The evaluation comparison for $G D_H+W$ uses the
[two-spinor derivative](second-spin.md#actual-evaluation-of-the-lift)
on the truncated input through eight. The two-loop closed
path still has at most seven actions, and the first loop
has at most six. A tree on the restored ninth row preserves
evaluation and has a small metric pair.

## An independent eighth row

Separate the reduced coefficient $M=C'(8)$ from the
[ordinary table](eight-four.md#a-local-choice-through-eight).
It is gauge closed before taking any trace. Its lowering
tree at seven is small. A non-small contribution to $D_H$
at eight must cut one spinor from each old pair. The same
two cuts are compulsory in $N_0$ and there is no $N_1$ on
this input. Thus the [independent gauge test](contact-defect.md#the-independent-six-vector-test)
at six applies unchanged to this row at eight. The two
matrices may be independent jets: integrate whole derivatives
off an $E_2$ or $E_4$ before substitution and keep each
whole bilinear jet on $B_3B_3$ or $B_3B_5$. A differentiated
quintuple is still a single skew matrix on its bracket pair.
Old closed currents are spectators in these cuts.

Explicitly the high local test after transverse contraction
has at most four ordinary letters and two independent matrices.
It cannot reach seven paths. Choose its regular gauge primitive
as in the [six-vector proof](contact-match.md#six-vectors).
The contact difference has at most $3+2+5=10$ labels and
therefore has an evaluation-kernel primitive with zero
contact by the [small-label test](few-labels.md). Restore the
two matrices and all spectator derivatives. This use of
the independent test avoids any minimum on the number of
old currents of $M$.

## The coupled rows

Use the [remaining three rows](high-mark.md) with $s=5,4,3$
old metric currents $D$, restoring $P_8$ and its two spin
metric replacements. Thus beyond the table through seven
the extra entries at eight are
$$
 \begin{array}{c|ccc}
 s&P_8& Z_8&C(8)-M\\\hline
 5&C_4D^5 & P_8^{(1)}&P_8^{(2)}\\
 4&0&0&0\\
 3&C_4^2D^3&P_8^{(1)}&P_8^{(2)} .
 \end{array}
$$
Here a row means its whole differential coefficient, with
all the old current jets. The two free equations
$d_X Z'_7=-(\beta-\beta_D)P_8$ and
$d_X C'(6)=-(\beta-\beta_D)Z'_7$ persist on
$D+D_{\rm ext},C_4+C_{4,\rm ext}$, with independent closed
forms inert under gauge and bracket substitutions. Replace
only actual metric slots. Thus the gauge, transport, evaluation
and exchange comparisons used above hold on these independent
forms as in the [spectator proof](contact-defect.md#commuting-with-the-square-of-the-derivative).
In a commutator with their transport a tree may cut the
transport vector. The result still has a whole old pair or
supplies a spin metric, and belongs to the small remainder.
The trivial case of no old spinor on a four-spinor tree
requires two new spin metrics.

Let $\ell$ count lost $D$ slots through a replacement or
a skew cut. Only the following losses are possible in
the local high terms or the difference of contacts.

* At six and seven keep the original [loss count](contact-match.md#keeping-the-uncut-currents-independent).
  Transport of the chosen regular additions and of $V$
  leaves the restored spectator powers intact.
* On $P_8$ at most two skew cuts are used. On $P_8^{(1)}$
  one metric has been replaced and a non-small term needs
  at least one spinor cut. Thus at most one further skew
  cut is possible. On $P_8^{(2)}$ both cuts must be spinor
  cuts. These counts include the Jacobi Hessian. The open
  bracket Hessian cuts at most one skew slot and $W$ cuts
  both spinors.

Hence at $s=3$ there are at least $\ell$ uncut fourth traces
when $\ell>0$. In the two-loss case they are both uncut.
At $s=4$ only the old rows occur, losing at most one metric.
The minimum number of spectator letters and the two active
bounds are
$$
 \begin{array}{c|c|c|c|c}
 s&\ell&\text{spectator letters}&22-8-\text{spectators}
                                       &26-8-\text{spectators}\\\hline
 5&0,1,2&10,8,6&4,6,8&8,10,12\\
 4&0,1&8,6&6,8&10,12\\
 3&0,1,2&6,8,10&8,6,4&12,10,8 .
 \end{array}
$$

Apply the top-degree subtraction of the seven-vector argument
in decreasing $D_{\rm ext}$ degree. At $s=3,\ell>0$ do the
same in decreasing $C_{4,\rm ext}$ degree at that step.
In particular at one loss remove two independent fourth
traces first if present, then one. Restoration commutes with
the gauge differential, evaluation and the two-to-zero
contact. The earlier regular choices are used with their
independent forms before restoration. Thus every high local
gauge cocycle has at most eight active letters. Root torsion
needs nineteen, and seven paths with at most five singletons
need at least nine. This supplies the regular addition to
$L$ at eight.

For the contact take at eight
$$
        \left[G\mathcal H-(G D_H+W)\right]_8-d_X V_7 .
$$
It is gauge closed by (2), the smallness of $U$, and the
equation through seven. It evaluates to zero. Its $B_0$
contact is zero by exchange and $BV=0$ on the old primitive.
After the same subtractions every remaining test has at
most twelve active letters. The
[short gauge calculation](short-gauge.md) supplies a
kernel primitive with zero contact on all placements.
Restoring the independent forms proves (1).
