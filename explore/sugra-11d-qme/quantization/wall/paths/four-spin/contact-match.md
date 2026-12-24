# Matching the ordinary source to the two-spinor contraction

Use the [ordinary lift](ten-principal.md#restoring-the-metric-terms)
at ten, including the metric replacements from nine. Keep the
[common lower solution](high-ten.md). Let $G$ be the four-to-two
hexagon with scalar trace $128$ on ordinary spin components, $B$
the two-to-zero hexagon, and $\Gamma$ the
[prescribed source](second-source.md). On two spinors discard
$m-l\ge7$ with exterior degree $2m$ and relative order $l$.

There is a choice of finite principal parts $B_A$, rational section
$Y_A$ and two-spinor **evaluation-kernel**
coefficient $V$ with the following properties through seven
vectors. Write $\mathcal P$ for the original principal parts,
$R$ for the six-to-four hexagon, and $C'(6)$ for the reduced
four-spinor coefficient with six vectors. Denote the affine
residue of finite principal parts by $\operatorname{Res}_{\rm fin}$,
including the [paired projections](source-poles.md#moving-the-pole-at-infinity).
The ordered contact $G_{\rm pair}$ uses the full Dirac trace.
$$
\begin{aligned}
 \mathbb D(B_A,Y_A)&=(-\mathcal P R((\beta-\beta_D)C'(6)),0),\\
 G_{\rm pair}\operatorname{Res}_{\rm fin}B_A-d_S V&=\Gamma,
                 & BV&=0,\qquad\operatorname{ev} V=0 .
\end{aligned}                                                       \tag{1}
$$
Here $d_S$ uses abelian spinors, $\beta$ substitutes the spinor
bracket and $\beta_D$ acts only on old metric currents. The
evaluation of the first component is the original ordinary
source. Each term of $Y_A$ has at least one of the
[two local grades](ten-grade.md#two-orders-at-infinity) at most
six. The displayed differential on the right uses its original
poles, including any pole at infinity.

Before the remaining six-spinor term is added,
use the polar part of $Y_A$ forced by the first line of (1).
It is low in the same grades with signed parameter orders.
It cancels when the opposite differential is included with finite
poles for the source. Alternatively move this last right-hand-side
pole as in the last section below, making the ordinary section
itself regular. No freedom to discard the right side is used.

The subtraction in (1) is part of the contraction. In particular
when a principal-part primitive has contracted differential
$G_{\rm pair}\operatorname{Res}_{\rm fin} B_A$, subtract $V$
from that contracted primitive. This gives the required differential
and keeps both its evaluation and its zero second contraction.
It need not follow that the uncorrected affine contraction is $\Gamma$.

## Moving the pole

Apply the [contact identities](contact-defect.md#inputs) to each
of the three rows of the ninth coefficient $H$ there. In that
notation $D_H=(TH)^{[4]}$ uses the first wall derivative $T$.
The Hessian $N$ has rational lift $Y_N$, and $W$ is the
[chiral correction](second-spin.md#the-signed-correction).
The remainder $U$ has a small pair on every term. Thus
$$
 \begin{aligned}
 d_S D_H&=-N+U,&
 d_SY_N&=-Y_{\mathcal J}((TH)^{[2]}),\\
 d_S W&=-G N,&
 \operatorname{ev}(G D_H+W)&=G_{\rm actual}(D_H).
 \end{aligned}                                                       \tag{2}
$$
Take for $L$ the negative Laurent polynomial of $\mathcal P D_H$
at infinity, extended rationally. We allow additions regular
there. Use the replacement
$$
 B_H=\mathcal P D_H-\operatorname{pp}L,\qquad
 Y_H=-Y_N-d_SL .
$$
It preserves evaluation and gives
$$
 d_SB_H=\mathcal P U+\operatorname{pp}Y_H,\qquad
 d_SY_H=Y_{\mathcal J}((TH)^{[2]}).
$$
At infinity the polar part of $Y_H$ is $-(\mathcal P U)_\infty$.
It is low by the [finite-pair calculation](finite-pair.md#the-two-parallel-roots).
The same is true of $d_SY_H$ by the avoiding-pair calculation on
the rational Jacobi tensor. In the quotient by the low terms
$Y_H$ is therefore a **regular local cocycle**. For its primitive
one needs only the finitely many Taylor coefficients seen in
the quotient. Extend those as a polynomial in the infinity frame
and add it to $L$. Use the pure second rotations throughout.

Whenever this makes $Y_H$ low, put
$$
 \Delta=G_{\rm pair}\operatorname{Res}_{\rm fin}B_H-(G D_H+W).
$$
Then
$$
                 \operatorname{ev}\Delta=d_S\Delta=B\Delta=0 .     \tag{3}
$$
Indeed $\operatorname{pp}L$ has zero total evaluated residue.
For the differential, the finite part of $\mathcal P U$ gives
exactly $G U$ by the four finite crossings and the half trace
at zero. The finite part of $\operatorname{pp}Y_H$ contributes
zero. The [end count](ten-grade.md#local-primitive-and-the-paired-residue)
applies also to its polar terms. For signed order $j$, end
counts $d_1,d_2$, and within-pair order $u_i$, the end count
on output $i$ is
$$
    17-d_{3-i}+j=17-g_i+2u_i .
$$
At $g_i=6$ this is odd. At $g_i\le5$ it exceeds ten and is at
least $12+2u_i$. Thus the pair cannot be traced, and if left
external its degree is discarded after negative transpose.
As $G$ and $G_{\rm pair}$ anticommute with $d_S$, both terms
compared in (3) have differential $-G U$ by (2). Pair exchange
and $BW=0$ give the last equality.

These arguments also separate out any ordinary terms with one
original pair of degree $d$ and transverse order $u$ satisfying
$d+2u\le5$. Their moved poles are low, the derivative of a low
pole stays low, and the contraction agrees term by term with $G$.
In particular there is no correction below six. There the only
possible contributions from $H$ are lowering trees with the old
pairs intact. The eighth ordinary row entering at seven has the
same property by the [choice through eight](eight-four.md#a-local-choice-through-eight).

## Six vectors

Only the cut on two **different** old spin pairs of $C(6)$
can require a correction here. Use the
[independent test](contact-defect.md#the-independent-six-vector-test)
with two skew matrices $M,M'$ on the two whole bilinears,
allowing their covariant jets. Freeze the remaining coefficients.
At this step only the gauge part $d_g^S$ of $d_S$ is used.
All other cuts on the original coefficient have a whole pair.
The Jacobi Hessian on $C(6)$ uses two spinor flags at the mark,
and the open bracket Hessian on it is absent. Thus in the high
local quotient both the polar move and the Hessian on these
test fields restore the terms needed at six.

For the ordinary contact let $k$ count old pairs, $d$ the number
of spinor flags cut there, $n$ the number of new external spinor
sites. Then $n=4-2k+d$. With $(k,d)=(2,2)$ this leaves three
ordinary skew actions. The Jacobi Hessian has four. In the local
equation for $Y_H$ there are therefore at most four ordinary
gauge jets and the two independent labels.

Filter first by the order on the two test fields. Their positive
gauge action drops that order. In the associated complex the
[single-axis calculation](source-grade.md#a-filtration-on-the-full-stalk)
at mean grade $p-j+u_1+u_2$ still removes both transverse
momenta, where $p=(d_1+d_2)/2$ counts nonempty paths. Indeed
splitting on a path with a distinguished matrix acts on its
ordinary runs, cut at the distinguished matrices. The free
ordinary first-jet singleton factors remain separate. The two
transverse Koszul contractions act on these factors alone and
preserve both grades. Equivalently take splitting, then the
first transverse creations before the remaining active one, at
fixed open spatial degree and fixed path count plus total
relative order. Each ordinary singleton removed restores the
corresponding momentum at the same parameter order. Neither
contraction removes a distinguished matrix. After this step
$u_1=u_2=0$ and $p-j\le6$ since $j\ge0$ and each path needs
a label. This proves zero gauge cohomology in the high quotient.
The finite filtrations lift the result to the covariant jets.

Choose the regular addition to $L$ at six by this gauge primitive.
It uses at most three ordinary letters and two tests. Equation
(3) for the probe now has at most $3+2+5=10$ labels. The
[small-label kernel](few-labels.md) gives
$$
             \Delta_6=d_g^S V_6,\qquad
             \operatorname{ev}V_6=0,\qquad B V_6=0 .
$$
In the last assertion all numbers of vector sites are allowed.
Each primitive has at most nine labels, hence $m\ge8$ if
nonzero. Choose the primitives linearly and equivariantly in
the independent coefficients, projecting to the indicated
symmetries in each finite jet degree. Restore the two skew
labels on the whole factors as in the independent test. This
preserves the gauge equations and both contact comparisons.
Keep the full transport $d_X$ of both additions at seven.


## Keeping the uncut currents independent

For each of the rows $s=5,4,3$ in the [table](contact-defect.md#inputs)
polarize $D\mapsto D+D_{\rm ext}$ on the old metric currents.
Here $D_{\rm ext}$ is a closed two-form with arbitrary jets,
transported in the vector differential and inert in the gauge
differential. For $s=3$ also polarize $C_4$ with a second
independent closed form. The six-vector additions are taken on
these coefficients, including all the restored whole derivatives.

At seven the part of $Y_H$ in the high quotient is gauge closed
because its part at six has been removed there. Only the following
terms can survive in the high quotient, or contribute to a
difference of contractions.

* On $C(6)$ a non-small hexagon cuts a spinor in each pair.
  The Jacobi Hessian cuts two spinors. No old current is cut.
  The same count of uncut currents holds on the transported
  six-vector corrections.
* On $Z_7$ an uncut spin pair is small. A cut on a spinor can
  take at most one additional skew letter, including in the
  Jacobi Hessian. There is no Jacobi Hessian with two skew
  cuts and no spinor cut on this input, by the edge species
  of the hexagon. The order-one open bracket Hessian cuts
  only a spinor here. The term $W$ cuts both spinors.
* On $C(7)=Z_7^{(1)}$ a metric current is already replaced.
  Two spinor cuts are needed. All remaining old currents are
  intact. On this input there is no open bracket Hessian.
  Trees of all types preserve an old small pair or supply one.

Consequently at most one old $D$ is lost, either by cutting
one skew letter or by replacing the slot by its spin metric.
Where it is lost at $s=3$, the fourth trace is still present
and uncut. In particular the term $B_3B_3D^3$ only enters the
first case. These assertions concern the high quotient and
the comparison error. No separation of the full differential
on individual cuts is required.

Here is the order of the polarization argument. At seven take
the coefficient of degree $s$ in $D_{\rm ext}$. It is the
uncut expression with **every** old $D$ independent. It is
gauge closed in the high quotient. Subtract this entire
expression evaluated on $D+D_{\rm ext}$ from that quotient.
The subtraction preserves gauge closure since $D$ is closed.
The coefficient of degree $s-1$ of the difference now contains
all the one-slot losses together, with every remaining old $D$
independent. It is separately closed. For $s=3$ take also
the coefficient linear in $C_{4,\rm ext}$ at this last step.
Restoring these independent forms by the actual currents
recovers the original high term. The argument works on
symmetric powers or their polarizations with the original
multiplicities.

At the local gauge position one starts with $22-7=15$ skew
letters, and after the contact with $26-7=19$. Each independent
$D$ removes two active letters, each independent $C_4$ four.
The resulting upper bounds are
$$
\begin{array}{c|rr|rr}
 s&\text{local, all}&\text{contact, all}&\text{local, one loss}&\text{contact, one loss}\\\hline
 5&5&9&7&11\\
 4&7&11&9&13\\
 3&9&13&7&11
\end{array}
$$
In the local column use the [gauge test](ten-grade.md#the-gauge-calculation).
Root torsion needs nineteen open letters. In the remaining part
at least seven paths with at most five singletons need at least
nine letters. At nine the pure second rotations require at
least two nonsingleton odd words, increasing that minimum to
eleven. Old closed cycles can only lower the available open
count by an even integer. Hence every local term in this
table has a gauge primitive. Extend it regularly as at six.
Take each such choice on the independent forms before restoring
them. This yields the desired $L$ through seven.

## The contact at seven

Use $\Delta$ from (3) after the preceding choices, and at
seven form
$$
                         \Delta_7-d_X V_6 .
$$
It is gauge closed since $d_g^S\Delta_7=-d_X\Delta_6$ and
$d_g^S d_X=-d_X d_g^S$. It evaluates to zero. Its contact
with no new vector site is zero by $B(\Delta-d_S V_6)=0$
and vanishing of the difference at six. These three equations
hold also on the independent closed forms. In applying the
contact identity to $d_S V_6$ the variation of the independent
forms passes through the spinor cuts by the graded product
rule.

Perform the same top-degree subtraction on these three
equations. The regular changes of $L$ on independent forms
were chosen with exactly these degrees. Restoring a form
commutes with the gauge differential, evaluation and the
two-spinor contact. Thus the contact column of the table
applies to each closed difference. The
[thirteen-letter calculation](short-gauge.md) gives an
evaluation-kernel primitive $V_7$ with zero contact, including
all vector sites. Restore the forms. With $V=V_6+V_7$ this
proves (3) with $\Delta=d_S V$ through seven.

## Adding the other terms

Use the small-pair calculation on $\beta J_2$ with its
[rational Jacobi insertion](finite-pair.md#arbitrary-tenth-bracket-and-the-old-metric-replacements)
and on all three metric replacements in the six-to-four
contact. Move their poles by the same Laurent prescription.
No further correction to the contraction is needed. The
latter contact has zero further contraction by exchange.
Add the ordinary eighth-row trees. The rational terms of the
result are low by the construction above. The differential
is the first line of (1) by the
[full principal-part identity](ten-principal.md#restoring-the-metric-terms),
since the changes by $\mathbb D(0,L)$ are boundaries.

Finally let $B_\Delta$ be the finite principal parts giving
the [extra eighth-row residue](matching.md#where-the-extra-term-starts)
$\Delta_8$. They have zero evaluation, undifferentiated spinors
and only first skew jets. The gauge differential vanishes by
covariance and splitting. Add $(A B_\Delta,0)$ at seven, with
$A$ the tree replacing one vector by two pure metric currents.
It has zero evaluation, is gauge closed and adds precisely
$$
          G_0(A\Delta_8)=-A G_0\Delta_8
$$
to the contraction by the [tree identity](high-ten.md#the-remaining-tree-on-the-paired-residue).
Here $G_0$ adds no vector site. This term is included once.
Adding all the terms gives the second line of (1).

For a version with regular rational section put
$K=\mathcal P R((\beta-\beta_D)C'(6))$ and take $L_K$ to be the
negative Laurent polynomial of $K$ at infinity in the same
frame. It is low by the whole-pair bound. As $d_S K=0$, the
section $d_S L_K$ is regular there. Replace $Y_A$ by
$Y_A-L_K$ and the right side of the first equation by
$$
                -(K-\operatorname{pp}L_K,-d_S L_K).
$$
This changes neither $B_A$ nor $V$. For the remaining
six-spinor contribution use the opposite change. This proves
the asserted regular version as well. A lift of that remaining
contribution with the opposite differential and the required
contact is still needed.

Run `python3 -IB contact-match.py | cmp - contact-match.log`
and `python3 -IB short-gauge.py | cmp - short-gauge.log` for the
signed compositions, cut counts, grades and small-label bounds.
