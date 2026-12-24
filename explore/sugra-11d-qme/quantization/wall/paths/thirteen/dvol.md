# Cancelling the two-volume contribution in the consistency equation

Use the [ordinary composition sums](variation.md#all-terms-at-six)
$\Omega_H,\Omega_J$ on the ninth insertion $H$ and tenth pair
$J_{02}$. Take the sixth adjustments in [the independent two-label
calculation](../four-spin/contact-match.md#six-vectors).
Write $a=a_H+a_J$ for the finite residue of the previous paired
source through six. Here $a_J$ is the lifted bracket
$\beta J^{[2]}_{02}$, and $a_H$ is the remainder, including
the six-to-four hexagon on $Y$. The separate eighth-row tree
does not enter before seven. Write $C(-)$ for the ordered
pure third derivative, and use $C_6$ without an argument for
the old row at nine. The [direct fourth derivative](source.md#the-pure-fourth-derivative)
has a possible product of two chiral volumes on $C_6$.

There are choices of the lifts through six for which
$$
    \boxed{\quad \Omega_H+C(a_H)=B\Delta_{3,1},\qquad
                  \Omega_J+C(a_J)=B\Delta_{2,1}.\quad}            \tag{1}
$$
Here $\Delta_{i,1}$ measures the difference of the full chiral
two-spinor output from its scalar-trace calculation in $T_i$,
**only on a cut with one further old skew slot** besides the
spin flags. The operations to keep are detailed below. Both
differences are supported at six. In particular there is no
uncomputed four-loop integral in (1). This does not assert
vanishing of the direct four-loop term.

For the [formal derivative](variation.md) the result through
six is consequently
$$
\begin{aligned}
 dP_{\rm new}+BE+A P_{\rm old,7}
   &=BO-\mathcal J(F)+B\Delta_{3,1}+B\Delta_{2,1}
                                      -P_2(0,V_{\rm ct}) .       \tag{2}
\end{aligned}
$$
The last three terms reduce to kernels on **eighteen** independent
skew labels before restoring the old spectators. In (2) $F$ is
the original ordered coefficient before its fifth tangent change.
All first or second contacts at a nonzero input count include
the derivatives on the whole inserted expressions.

## Which traces can differ

Use the scalar trace $128$ for a closed spin path and ordinary
Clifford products on open paths. On a two-spinor output write
$\Delta$ for a lift of the actual answer minus this calculation
in the [output quotient](../clifford.md#the-filtration-by-symbol-order).
A lift can be made on independent skew labels using the
orthogonal invariant theorem on the two spinors. Keep all
relative symbols before projecting the output. For instance
on one missing volume this amounts to acting by the volume
element on the remaining word on positive chirality and
contracting the two alternating sixteen-tensors by the metric.
An untouched external bracket or spin metric then gives
$m=7,l=0$ or $m=8,l\le1$ respectively and can be discarded.
Interior calculations in lower contacts are in full grades.

In $T_3^{[2]}H$ through six a correction visible to $B$ can
occur only at three all-open loops on $C_6$, with at least
three old spin flags cut. Here are the checks using the
[loop list](source.md#actual-equations-and-support).

* At one mixed loop there is no spin cycle. At two mixed
  loops there is at most one. Any simple spin cycle has at
  most two vertices with extra internal attachments. In
  fact each outside component must meet it at two or more
  distinct vertices. Deleting a single wall vertex cannot
  disconnect the graph, and only one independent cycle
  remains. Thus there are two parallel portions of the spin
  cycle. With an old whole pair on it there are at most
  $4+2+1=7$ actions by the [relative action estimate](../four-spin/four-arms.md#the-relative-action).
  This includes a spin metric with one relative derivative
  instead of the last action. The estimate still holds with
  bulk edges off the cycle: the two open portions have the
  same voltage, moving a site between them changes no other
  current, and the real time rows do not involve these open
  times. If the mark itself is an attachment, count its old
  matrix in place of an ordinary endpoint. For a cycle not
  containing the mark the bound is six.
* The order-two wall vertex in a single open loop with $C_6$
  leaves two old spinors external. A closed trace can only
  leave a whole old bracket. A crossing is an open word.
  On $Y_5,Y_6$ at three loops four spin flags are cut and
  two old ones remain. As in the [fifth calculation](source.md#lift-of-the-spinor-source),
  separate returns have at most six actions each. A volume
  on a joined return leaves a whole old bracket or metric.
* With just two spin flags cut on $C_6$ the same external
  bracket argument applies. A disjoint spin cycle in a
  three-loop graph containing the return to the mark needs
  two trivalent attachment vertices. Since the two circuits
  use all four units of excess valence, the disjoint one
  has exactly two and has no volume. With three or four
  spin flags cut, at most one further skew flag can be cut.
  In the latter case of one further skew flag the mark is
  quartic with three spin flags. There are two ordinary
  cubic endpoints and one spin-to-skew transition on the
  remaining open path. A closed volume must visit both
  ordinary cubic endpoints, since a return through only
  one has at most six actions. This is the term denoted
  by $\Delta_{3,1}$. Include its transpose and every
  assignment of the old pairs.

For $T_2^{[2]}J_{02}$ there can be a volume only on the
theta through the old spin pair. A cycle avoiding that pair
has the ordinary bound of six. The fifth input has one
[whole bracket](../four-spin/ten-four-free.md), and at six
the [metric replacement and tangent formula](../four-spin/ten-six.md#the-gauge-equation-at-six)
give
$$
         J^{[2]}_{02}(6)=J^{[0]}_{02}(6)^{(1)}-U_2(C_6).
$$
The metric has the same bound of seven as the bracket. In
the tangent primitive the skew-to-skew derivative keeps a
whole bracket, so only the mixed derivative of the bracket
gradient can matter. In this derivative take the two old
adjoint labels of $C_6$ and at most four ordinary skew
actions, the fifth site being the off-diagonal action on a
new spinor. This gives at most six independent labels.
The [mixed block](../four-spin/two-mark.md#two-spinor-term-of-the-primitive)
is taken with its actual coefficient and sign in $J^{[2]}_{02}$.
If an additional old skew slot is cut the mark is trivalent.
Both external spinors occur on the third arm for a closed
marked trace. This is the contribution $\Delta_{2,1}$.
At a bivalent mark there is no additional skew cut.

## Scalar fourth identity

Use superscript $\mathrm{sc}$ on the ordinary expressions
with scalar traces throughout, also on $P_4(H)$.
The formal heat identity gives
$$
 \Omega_H^{\mathrm{sc}}+
       T_3^{[0],\mathrm{sc}}\big((TH)^{[4]}\big)
                        =-N_0-N_1                               \tag{3}
$$
through six. The two terms on the right are the order-zero
Jacobi Hessian and the Hessian against the order-one spinor
defect at four and three loops respectively, with both marks
and the [left auxiliary sign](../four-spin/second-spin.md#the-signed-correction).
Both use **only** $C_6$, cutting precisely its four spin flags.
The term $T_4^{[0],\mathrm{sc}}(\delta H)$ is zero by the
ordinary ninth equations on the counts in the pure loop list.

To check the Hessians use the same list with the second
wall mark present. A positive-order defect reduces the
remaining order. Its pure and two-spinor coefficients
when needed vanish by the [low-order test](../four-spin/third-contact.md#the-positive-order-defects).
In detail at order one the remaining derivative has order
three, and a defect with four spin flags requires three loops.
All are then open and the only possible mark is $C_6$.
At order two or higher the remaining derivative loses at
most one vector or cannot take the indicated spin flags,
so none of $P_8,Z_7,C_6$ can contribute. The bulk defects
are the original lower zeros.

The order-zero defect needs at least three loops. On $Z_7$
the three-loop graph is mixed with at most fifteen open
edges. After the four spin flags of the Jacobi vertex,
the two returns use at most thirteen skew actions altogether,
including the single old action. A return with at most six
is killed by the [plane sum](../four-spin/jacobi.md#contraction-with-the-jacobi-tensor).
A separate circuit would require at least three spin cycles
and hence exhaust the mixed graph. On $C_6$ two spin
quartics likewise require at least three independent spin
cycles and cannot occur at three mixed loops. In the open
four-loop graph a cut of one further skew slot on $C_6$
leaves only one ordinary trivalent vertex. Of the four
paths to the Jacobi vertex three then go directly between
the marks after suppressing the bivalent sites. Indeed
returns at one mark require returns at the other, each
with an ordinary attachment. Two of the three direct
paths meet on an original bracket pair. Their skew return
has at most $4+1$ actions and the Jacobi contraction is
zero. This proves the asserted support of (3).

## The independent two-label test

Use the [old probe](../four-spin/contact-defect.md#the-independent-six-vector-test)
with two independent skew matrices $M,M'$ on the old
bilinears $\langle M,Q\rangle,\langle M',Q\rangle$,
$Q=[\Psi,\Psi]/2$. Keep arbitrary derivatives on the whole
factors and arbitrary colourless coefficients. Write $U$ for
the probe and allow its separate test momenta. Work at zero
additional vector arguments. The following four differences
are taken on this probe.

1. Let $V(U)$ be the product-of-volumes correction to
   $P_4^{\mathrm{sc}}(U)$ from the [two-return graph](source.md#the-pure-fourth-derivative).
   Take its gauge differential including the adjoint variation
   of the test labels.
2. Let $\Delta_{3,0}(U)$ be the correction to $S_3(U)$ with
   no old skew slot cut. Take $B\Delta_{3,0}(U)$.
3. Take $C(a_H(U))-T_3^{[0],\mathrm{sc}}((TU)^{[4]})$
   with the [six-vector pole prescription](../four-spin/contact-match.md#six-vectors)
   on this very probe.
4. Retain the two scalar Hessians of (3).

The formal equality is
$$
 d_g^{\rm cov}V(U)+B\Delta_{3,0}(U)
 + C(a_H(U))-T_3^{[0],\mathrm{sc}}((TU)^{[4]})-N_0(U)-N_1(U)=0 .   \tag{4}
$$
Here $d_g^{\rm cov}$ means the gauge differential also on the
two test labels. First verify (4) after evaluation. Apply the
actual differentiated identity to $U$ with its test labels
held fixed. Subtract the scalar identity on the same argument,
keeping the extra term with the variation of $U$ in each.
All lower pure and pair contractions agree except for the
differences displayed. In particular the first spinor output
on $U$ has at most six actions on a closed component, and the
second at most seven by the parallel estimate. In a pure
third derivative on a single spin pair a second disjoint
cycle has at most six actions. An odd intermediate pure
output cannot supply an even pure answer of the next first
or second derivative. The ordered third contact in item 3
evaluates to the actual pure answer by [the ordered extension](ordered.md).
The actual Hessians vanish on the lower solution. The
difference of the two identities therefore has the minus
signs in (4).

For the extra input variation only the four-spinor part
matters. Vector transport adds an old vector that cannot
be lost while cutting four spin flags in this derivative.
The gauge variation on the old spinors alone is the negative
variation on $M,M'$ by covariance of the two brackets.
The new gauge letter might itself be cut at the mark. This
requires five internal flags, on which there is no double
volume. Otherwise that variation passes through the odd
derivative with a minus sign, giving the **positive**
adjoint variation of $V$ in item 1. This explains the
covariant differential in (4) without imposing a new
exceptional-algebra action on the probes.

Before restoring the old labels each term of (4) uses at
most **sixteen** skew matrices, including $M,M'$:

| Term | Count |
|---|---:|
| $V$ before and after variation | $2+13,\ 2+14$ |
| $B\Delta_{3,0}$ | $2+9+5$ |
| Third derivative of the crossed residue | $2+3+11$ |
| Jacobi Hessian | $2+14$ |
| First-order defect Hessian | $2+2+12$ |

The two-pole adjustment at six uses at most three ordinary
labels in addition to $M,M'$. The unprojected metric
matchings on at most thirty-two endpoints are independent
in dimension sixteen: assign distinct orthogonal basis
labels to the pairs of any one matching to extract its
coefficient. This remains injective after skew symmetry
and all slot projections, and coefficientwise on the
spatial symbols. Thus the evaluated (4) is a formal
identity. No quotient by a higher trace kernel was used.

Restore the two labels as in the old probe. On one symmetric
mark transfer derivatives off that mark first. On two
separate marks keep their complete differentiated bilinears.
The resulting tensor in the two skew slots transforms by
the adjoint actions because the first jets do. Thus the
covariant differential in (4) restores the gauge differential
of $V$ on the actual expression. For the third contact the
only difference from the ordinary contraction is the
two-spinor cut on **different** old pairs. All other terms
have an untouched small pair and agree by the [finite-root
rule](ordered.md#filtering-the-finite-residue). This includes
the six-to-four terms and every lowering tree. The two-label
probe therefore restores each term of (4). Combining (3)
and (4) leaves precisely $B\Delta_{3,1}$ as claimed.

## The tenth pair

The same scalar third identity on $J_{02}$ has no Hessian
on pure output through six. For the order-zero Jacobi
Hessian each of the two returns uses two parallel arms at
one of the two cubic endpoints. At least one return contains
no part of the marked spin pair. Its only endpoint is an
ordinary cubic and the relative bound is five actions.
If the mark is on the other arm or endpoint all its
derivatives use fixed currents in this estimate. The
four-parallel-arm case needs four marked spin flags, and
the positive-order defects vanish as before. This gives
$$
      \Omega_J^{\mathrm{sc}}
       +T_3^{[0],\mathrm{sc}}(\beta J^{[2]}_{02})=0 .
$$
The bracket is a whole small pair, so the last term is
$C(a_J)$ by the finite-root rule.

To compare the actual identity on the mixed tangent block
first keep its at most six skew labels as independent tests,
acting only on the old spinors. The only possible difference
is $B$ on the chiral correction in the second spinor output.
Indeed the pure third derivative of the input and of its
variation agree by reflection, including any new cut on
the variation. The first derivative from a spin pair to
a spin pair has no closed spin cycle, and the possible
odd intermediate pure terms again give no even correction.
Thus this $B$ on the correction evaluates to zero. It uses
at most $6+5+5=16$ skew labels, hence is formally zero.
Restoring the labels leaves just the additional skew cut
$B\Delta_{2,1}$. This proves the second equality of (1).

## The extra cut

One can test a single extra skew cut before restoring the
old currents. Add one factor $\langle N,A\rangle$ with $N$
an independent adjoint test and $A$ the skew gauge argument,
allowing arbitrary derivatives. Subtract the calculation
with this factor a passive scalar, subsequently specialized.
That subtraction leaves precisely the extra cut in the
chiral difference. To check this after evaluation repeat
the actual and scalar comparisons with all tests held
fixed. The uncut contribution to a differential of the
passive factor cancels the uncut input variation by the
odd product rule. In the fourth derivative a cut on the
extra letter in the variation again needs five flags
and gives no double volume. The scalar Jacobi Hessian on
five flags vanishes by the three direct paths. A skew
cut in the four-spinor first contact leaves a whole
old bracket and has no further third-contact difference.
In the tenth comparison a bracket on the new skew slot
is itself a whole pair. The remaining terms are the same
as on the uncut probes. Hence each $B\Delta_{i,1}$ is in
the pure evaluation kernel on these independent labels.
The numbers of active labels are at most
$$
           2+1+10+5=18,\qquad 6+1+6+5=18
$$
respectively. A variation on a single one of the six
active skew letters in the tenth calculation can instead
use five spectator labels and that letter dynamically.
It then uses only $5+6+5=16$ labels and vanishes formally.

Finally $V_{\rm ct}$ at six has at most nine active labels
including the two old tests and is in the [two-spinor
kernel](../four-spin/few-labels.md). The pure theta on it
kills the omitted spin grades. Without an extra cut there
are $9+7=16$ active labels. A cut on a dynamical letter
among these nine uses at most $8+8=16$. Both are zero by
evaluation and independence. A skew cut from a restored
old spectator instead needs the extra test, hence at most
$9+1+8=18$ independent labels. This gives the last assertion
of (2). The three eighteen-label kernels are not set to
zero by this count.

The [replay](dvol.py) enumerates the trivalent core
possibilities, identifies the remaining skew cuts and
checks the labelled dimensions.

~~~sh
python3 -IB dvol.py | cmp - dvol.log
~~~
