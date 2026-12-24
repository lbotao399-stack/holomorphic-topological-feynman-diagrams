# The second wall derivative with two external spinors

Use the [ninth insertion](matching.md#separating-the-eighth-row)
$H=(P,Z,C)$ with the full pure and two-spinor coefficients and
ordinary pairings for four spinors through eight vectors. At eight
use the free $M$ and the metric completions, before the local paired
kernel change. Put zero for all higher four-spinor rows and all
higher spinor counts in this insertion. Let $\delta,T,T_2$ denote
the [wall derivatives](../../twelve.md#the-actual-identity-and-simultaneous-changes)
of orders zero through two. Thus
$$
   (\delta H)^{[0,2,4]}=(dP,d_SZ+\beta P,d_SC+\beta Z).
$$
Brackets in superscripts specify output spinor counts. For
$T^{[2]}(U,V)$ use the input with only its displayed pure and
two-spinor parts. Let $G$ be the four-to-two hexagon and $B$ the
two-to-zero hexagon, including transport sites. In formal
contractions take the scalar spin trace of dimension $128$, also
when one path passes through several marked pairs.

We give a lift of the *contact* $G((TH_9)^{[4]})$, with $H_9$
the full actual insertion. It satisfies the following identities
through seven vectors. The two-spinor identities use the
[quotient](../clifford.md#the-filtration-by-symbol-order) by
$m-l\ge7$, where $2m$ is the exterior degree and $l$ the relative
spinor order. All inner operations use their full grades.
$$
\begin{aligned}
 L &= G((TH)^{[4]})+W,\\
 d_S T_2^{[2]}H+\beta T_2^{[0]}H+
       T^{[2]}(T^{[0]}H,T^{[2]}H)+L&=0,\\
 \operatorname{ev}L&=G((TH_9)^{[4]}),\qquad BL=0 .
\end{aligned}                                                     \tag{1}
$$
Here $\operatorname{ev}$ uses the actual sixteen-dimensional
colours. The last equality holds on formal pure traces. In the
middle line one must use the ordinary lift $T^{[2]}H$ also at
eight on the tree taking eight vectors to seven.

## The signed correction

Extend the lower solution to variable orthogonal dimension as
in the [pure second derivative](../second-contact.md#the-hessian-terms).
Write $D_i$ for its order-$i$ defect before specialization. Let
$\mathcal F_{\rm hex}$ denote the hexagon in the wall defect and
$A_0$ its initial wall input. Use an odd scalar $\eta$ and extract
its left coefficient. The correction at the scalar specialization
$(16,128)$ is
$$
 W=[\eta]\left(
       \mathcal F'_{\rm hex}(A_0+\eta Z)\,D_1^{[4]}
                                  \right)^{[2]} .                 \tag{2}
$$
The derivative in (2) marks the defect slot. It includes all
positions of both marks with the original heat multiplicity.
In particular $D_1$ here is the large-dimension expression
specialized **after** the two marked contractions.

Indeed substitute $A_0+\eta H$ in the full
[identity](../../heat.md#the-two-identities) with the other
background inputs fixed. Denote the full background by $A$.
The part varying the inner defect gives
$$
 [\eta]\,\mathcal F'(A)\mathcal F'(A)(\eta H)
                         =\mathcal F'(A)\mathcal F'(A)H
$$
since the two odd derivatives compose to an even operator.
The part varying the outer derivative gives (2) with a plus
sign and the analogous terms at other orders. This fixes the
sign without interchanging two odd marks.

At relative order two the order-zero defect is the four-spinor
Jacobi tensor. Its [Hessian](six-contact.md#the-order-zero-jacobi-hessian-on-two-spinors)
vanishes in the quotient. The order-two defect enters only
through the open bracket and needs just its pure and two-spinor
coefficients. Both vanish formally by the [small-colour
calculation](third-contact.md#the-positive-order-defects).
The same holds for the pure and two-spinor parts of $D_1$.
An order-one tree leaves all the spinors of $D_1^{[4]}$
external. A hexagon must contract two of them and leave two
external. Every edge of this hexagon is a spin edge. The second
mark therefore uses both spinors of $Z$ and no skew flag. This
gives exactly (2). Higher counts cannot contribute.

The remaining composition term $T_2^{[2]}\delta H$ vanishes.
The pure and two-spinor equations hold in all grades, and the
[free four-spinor equation](eight-four.md#a-local-choice-through-eight)
holds through seven before taking traces. An order-two operation
can consume a four-spinor coefficient down to two only on an
all-open theta, which never decreases the vector count. To see
this, on an open forest each connected component has at most
one path from the mark to any other vertex. Each spinor flag
cut at the mark needs a different external spinor in its branch.
A tree or a [mixed one-loop term](../second-contact.md#which-graphs-can-consume-spinors)
has this forest property. On a theta the mark has internal valence
at most three, excluding all six-spinor inputs. This proves the
middle line of (1) by [formal specialization](../spin-contact.md#why-the-identity-is-formal).

## Support of the correction

At the $Z$ mark a single triple or quintuple acts by one skew
matrix and a metric replacement by the identity. The internal
kernel between the two contracted spinor slots of $D_1^{[4]}$
therefore uses at most five skew matrices, including the four
ordinary sites. Keep these matrices independent. The two other
slots of $D_1^{[4]}$ are skew or vector. Thus at most seven
independent skew labels are used in this colour test.

In the unmarked order-one defect the colour on the gauge slots
is symmetric after extracting the alternating momentum determinant.
This follows from the [integrated circle currents](../../../../../type-i/gravity/#integrating-the-currents)
also for the large-dimensional extension. Scalar transport
insertions can only point to other scalar insertions after
integration, leaving the gauge matrices in uniform order. The
tree has the same symmetry by the polarized metric polynomial.
Consequently the internal spin kernel can be projected to its
symmetric part. Its exterior degrees are $0,4,8$ by transpose and
the bound of five actions.

On actual colours the full defect $D_1$ vanishes by the
[initial wheel](../../initial.md#order-one). To compare (2) with
this zero, a missing volume can only come from closing one of the
two spin paths of the defect against the internal kernel.
Crossings multiply along an open path. A metric tree cannot
supply the missing Clifford degree. In the wheel each spin path
has two plane actions at its spin-to-skew interfaces. There are
at most two further skew actions in total. The closed path
needs exterior degree at least eight, so both additional actions
must be on that path. The other path has just its two endpoint
actions and exterior degree at most four. Its product with the
omitted volume coefficient gives, on the remaining positive
spinors, [complementary degree](../clifford.md#the-colour-modules)
at least twelve.

Thus the evaluated scalar answer has no component with $m<6$.
This implies formal vanishing there since the [first relation](../spin-kernel.md#resolving-the-covariants)
needs $17-m$ labels, and only seven were used. This check is on
the colour contraction with independent matrices, before restoring
the old spectators in $Z$. It also excludes $m>7$ by the number
of free ends. The external spinors both belong to $D_1^{[4]}$.
Their momenta enter its alternating determinant and the total
momentum transferred at this mark. Holding their sum fixed gives
$l\le1$ by alternation. In particular the only possible
associated grade of $W$ in the quotient is $(m,l)=(6,1)$.
All of $W$ is killed by $B$, whose scalar trace has at most five
actions. The other term in $BL$ vanishes by
[pair exchange](jacobi.md#an-arbitrary-four-spinor-input)
on each ordinary pairing, including paths crossing both new loops.

## Actual evaluation of the lift

In $T_2^{[2]}H$ a closed spin trace is possible only in the
all-open theta. After resolving the marked pairings, such a
trace runs on two parallel arms. At an ordinary endpoint it has
one plane action. At a marked endpoint or interior site a joined
pair has either one skew action from $Q$ or a spin metric. In
the first case only the total momentum of the pair occurs. In
the second the exterior product of its momenta costs at most
one relative power, also after differentiating the whole metric.
The [parallel action bound](four-arms.md#the-relative-action)
therefore gives at most $4+2+1=7$ actions. A marked pair on a
different arm uses that arm's fixed currents. Crossings which
open the path leave ordinary Clifford multiplication. Hence
$T_2^{[2]}H$ evaluates correctly. Its pure counterpart is the
reflection average, and the bracket substitution of an omitted
odd part has $m=7,l=0$.

The first pure contact through eight sees at most one marked
action and five more on a spin circle, so it has no omitted
volume. The first two-spinor contact through eight evaluates
in every grade: with $P,Z$ there is no closed spin trace and
with $C$ the bound on a closed trace is again six. At a tree the
new spinors come from a metric. This proves agreement for the
two successive operations $T^{[2]}(T^{[0]}H,T^{[2]}H)$, since
the outer one again acts only on a pure and a two-spinor input.
The four-spinor term omitted from the first contact by dropping
six spinors of $H_9$ has zero further four-to-two hexagon by the
[same exchange](jacobi.md#an-arbitrary-four-spinor-input) on the
two contracted pairs, the remaining pair a spectator.

Apply the [actual differentiated identity](../../twelve.md#the-actual-identity-and-simultaneous-changes)
to $H_9$ and subtract the evaluated middle line of (1). All other
terms agree by the preceding checks. This proves the evaluation
of $L$ as a whole. It does not require injectivity of evaluation
on the two nested hexagons, or evaluation of an isolated
four-spinor pairing by a scalar trace.

Run `python3 -IB second-spin.py | cmp - second-spin.log` for the
Clifford support and vector-count checks.
