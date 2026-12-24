# A closed lift of the bracket source

Use [the reduced input](all-source.md#the-input-after-metric-completion).
At determinant nine, $C_{\ge6}$ has four spinors, $h$ vector fields
and $18-h$ skew fields. The right side in
$d_S C_{\ge6}=-A$ has $19-h$ skew fields. We construct a closed lift
of $A$ to the [shifted derived sections](bundle.md#the-bundle-of-formal-coefficients).
All comparisons below are made with momentum conservation imposed.
Derivatives on old currents are kept.

## Principal parts

Write $d=d_S$ for the gauge and vector differential in the appropriate
frame. Use the rational-section resolution of the bundle on the
projective line, including its canonical twist. Write $\operatorname{pp}$
for taking the finite set of principal parts. In shifted degree $k$
a cochain consists of principal parts $B$ of gauge plus vector
degree $k$ and a rational section $Y$ of degree $k+1$. Use
$$
     \mathbb D(B,Y)=(dB-\operatorname{pp}Y,-dY).
$$
This is the two-term resolution by rational sections and their principal
parts, since a section with zero principal parts is regular and every
local principal part has a rational lift. Evaluation is the sum of the
residues of the evaluated $B$ in the constant bundle. The residue
theorem gives the chain map. Use the
[paired Clifford model](six-residue.md#residue-at-the-paired-root)
with simultaneous reflection. Normalize the vacuum by the prescribed
spin metric.

At the root of a chosen pairing use the frame $g(t)=g(0)\exp(t e)$,
where $e$ is the upper elementary matrix of the first rotation.
In the paired evaluation the raising $T$ multiplies by the empty
mixed pair. A formal diagram on the two pairs is a sum of $T^a U$
where $U$ has only nonempty paths and possible cycles. There are no
empty paths with equal species because their two ends alternate.
Use the principal part
$$
                T^a U\ \longmapsto\ a!\,U\,\frac{dt}{t^{a+1}} .
$$
Its residue after multiplication by $\exp(tT)$ is exactly the paired
diagram. In particular an empty bridge produced by cutting an end
letter requires a higher pole.

This map intertwines the differential before evaluation. For a skew
action $\Gamma$ the coefficient of $t^b/b!$ in its inverse-frame
action is the $b$-fold commutator with $-T$ acting on $\Gamma$.
Commuting $\Gamma$ through $T^a$ gives the same terms with
$\binom{a}{b}$, since $a!/b!=\binom{a}{b}(a-b)!$. The commutators
acting on $U$ use only creation of a nonempty path, one-end substitution
and double contraction. The translations on the spinor momenta
are unchanged. The comparison with splitting and vector transport
is immediate since neither acts on the empty factor. Equivalently
these identities can be verified with independent metric diagrams
in large dimension before specialization. No empty closed loop
occurs in the commutators with a skew generator.

## Killing the Jacobi principal parts

Take $B_A$ by this rule on the ordered pair of the old spinor matrix
and the new bracket $Q=[\Psi,\Psi]/2$, then project to the
[signed permutation component](descent.md#lifting-the-transport-equation-on-the-gauge-page).
The projection uses the sign of the underlying permutation. On the
positive block it gives the prescribed alternation including the
original polarization coefficients. Even flips leave only four equal
chiralities. Simultaneous reflection fixes the negative block in the
paired model.

The vector differential of $B_A$ is zero. Indeed on the free point
representatives $d_XZ'=-\beta_4P$. The variation $\delta$ commutes
with spatial differentiation and anticommutes with vector transport.
Thus the only double substitutions to check are on the same or two
different fourth traces. In a single trace use
$$
        \delta C_4=4\partial[Q,F,F,F]_4,\qquad
        \delta^2 C_4=6\partial^2[Q,Q,F,F]_4=0 ,
$$
where $F=\partial A_{\rm skew}$ is the first jet of the skew ghost.
In the first formula the bracket has the two flags of the new pair.
For the second variation symmetrize the two bracket entries, as
induced by alternating the four flags. On distinct traces the two
orders cancel by the odd derivation rule. Pair exchange fixes the
root and preserves this computation on principal parts. In fact it
interchanges the two creation species, sends the empty mixed pair
to its negative and sends $t$ to $-t$. The two signs on a pole of
order $a+1$ and on $T^a$ coincide. This verifies the cancellation
before using any cross-pair identity. The vector equation is
separate in each outgoing vector count.

The gauge derivative $J=d_g^{\rm spin} B_A$ has **no derivatives on
the spinors**. A varied fourth trace is an exterior derivative of a
whole invariant pairing. On the explicit letters of an exterior
word the gauge derivative replaces the varied first jet by its
commutator with $Q$. Summing the positions gives the commutator
of the intact word with $Q$. The sum on the exterior Clifford
product is its simultaneous skew variation. Thus $J$ is the insertion
of the metric Jacobi tensor on three of the four spinors, with the
old matrix on the last. This also follows by taking the square
of the full gauge derivation before imposing the spinor Jacobi
identity, as in the [crossed calculation](six-residue.md#two-classes-of-representatives).
In this calculation one can retain each intact old triple or quintuple
as an independent skew matrix. Its entries are the symmetrized
products of first jets only. There are at most three such matrices.

With these independent labels the evaluated sum of residues of $J$
vanishes by the actual exceptional Jacobi identity. This implies a
unique rational lift
$$
                         \operatorname{pp}Y_A=J
$$
in the bundle using just these labels. Indeed the
[two remaining rows](bundle.md#the-two-surviving-rows) have no
row-one term at at most three pairs of labels, since that row
requires at least nine. Evaluation on the remaining sheaf
cohomology in degree one is injective by the same first-relation
calculation. Equivalently all line factors here have negative degree
and the first primitive relations are beyond the label count.
Construct the lift before substituting the intact words and tensor
with the old current jets. The lift has at most three open paths
and no spinor derivatives. Gauge splitting is zero on its explicit
first jets and the current factors are closed, so $d_g^{\rm spin}Y_A=0$.
Also $\operatorname{pp}(d_XY_A)=d_X J=0$. Vector transport preserves
the at-most-three-path subbundle, on which there are no global
sections by the negative line degrees. Thus $d_XY_A=0$. This proves
$$
              \mathbb D(B_A,Y_A)=0,\qquad
              \operatorname{ev}(B_A,Y_A)=A .
$$
The zero-section argument here applies to the indicated subbundle
with spectators. It needs no global vanishing theorem for the
entire gauge cohomology sheaf.

## A simultaneous preimage

Use the cone differential
$$
        (V,\mathcal U)\longmapsto
         (dV+\operatorname{ev}\mathcal U,-\mathbb D\mathcal U)
$$
with the actual coefficient unshifted. The pair
$(C_{\ge6},(B_A,Y_A))$ is a cocycle of degree eighteen. The
[cone calculation](seven.md) makes it a boundary. More explicitly
at the first remaining vector degree $h\ge6$ take gauge cohomology.
The next equation gives a transport cocycle in the cone gauge
group. Its degree-$h$ transport class vanishes by the passive
estimates and the finite vector Taylor filtration. Lift a primitive
by a gauge cocycle at $h-1$ and remove the residual gauge boundary
at $h$. Iteration gives a primitive $(V,\mathcal U)$ starting at five.

One can further take $\mathcal U$ starting at six. At five it is a
gauge cocycle of effective degree thirteen, and its transport is
gauge exact by the six-vector equation since $A$ starts at seven
with the same property on the lift. The
[degree-thirteen calculation](source-types.md#sections-and-currents)
gives zero fifth transport cohomology already on the **derived**
gauge group. Indeed both $H^1(\mathcal H^{13})$ and
$H^0(\mathcal H^{14})$ are absent on the second list there.
Subtract the derived differential of a gauge-closed primitive
at four, then of a gauge primitive at five, making the simultaneous
cone-boundary change on $V$. This leaves the cone equation intact.
Thus $dV$ has no coefficient below six. Apply this actual boundary
with the [two subsequent wall changes](../../eleven.md#a-closed-pair-in-all-grades-at-nine).
Writing $\mathcal U=(B_U,Y_U)$ gives
$$
       \operatorname{ev}\mathcal U=C_{\ge6}-dV,\qquad
       \mathbb D\mathcal U=-(B_A,Y_A).
$$

## Moving the pole at infinity

Fix the pairing $(12),(34)$ in the [two frames](six-residue.md#residue-at-the-paired-root).
For either principal part at infinity take its negative-power
Laurent polynomial there as a rational section $W$, and add
$\mathbb D(0,W)$. When changing the source in this way, also
subtract $(0,W)$ from $\mathcal U$. These changes preserve the last
equation and both evaluations. The principal parts at infinity are
now zero and both rational sections are regular there.
Use the same letters for the results.

In the frame at infinity every coefficient of $Y_A$ now has at most
five paths and depends on spinor momenta only through the pair sums.
Indeed this property holds with three paths on the original $Y_A$.
A source pole transported to this root has the same underlying
partition into two pairs, and at most four nonempty paths by the
cut count below. Frame changes can only contract paths besides the
two species rotation. Gauge differentiation of the chosen Laurent
polynomial adds at most one path, and transport preserves the pair
sums. The projection onto pure second rotations used in the
[local calculation](source-grade.md) can be maintained throughout,
since these rotations preserve both frames. In particular
$dY_U=Y_A$ is a homogeneous equation modulo the local low grades.

For principal parts supported at finite points write
$$
       R(B)=\sum_{\substack{x\ne\infty\\\text{poles}}}
                 \operatorname{Res}_{x}\exp(zT) B_x
$$
in the affine frame, with the canonical differential included in
$B_x$. This evaluates to the required paired coefficient. The
formal exponential can be used coefficientwise. Only finitely
many terms can contribute after a fixed number of operations:
each raising contributes one exterior end on each pair and each
spin action can remove at most two. Project the result to even
degree on each pair and to the two within-pair exchanges and
pair exchange as in the [paired identity](jacobi.md#an-arbitrary-four-spinor-input).
These projections preserve the evaluation and commute with the
paired differential. The local proof makes the contact of
$R(\operatorname{pp}Y_U)$ zero in the quotient. Thus
$$
            d_S G_{\rm pair}(R(B_U))=G_{\rm pair}(R(B_A)) .
$$

## Comparing the source contractions

Both the paired contraction on the right and the
[original bracket contraction](jacobi.md#contraction-of-the-bracket-source)
evaluate correctly. To promote equality to the formal quotient,
keep the following matrix blocks independent. In the pole construction
for $B_A$ and its transfer off infinity no additional ordinary
vector labels are required.

* Cutting one explicit letter of a triple or quintuple leaves at most
  two matrix segments and at most two intact old words. Allow the
  nonempty segments as general matrices. Together with at most five
  skew actions in the circle there are at most nine pairs of vector
  labels. The spinor derivative is only that of $\partial Q$, hence
  on the remaining pair $l\le1$. Total momenta on that pair do not
  raise $l$. In the quotient this requires $m\le6$ by negative
  transpose.
* Varying a fourth trace leaves the intact new triple and only one
  old word by the [seven-vector removal](all-source.md#the-input-after-metric-completion).
  Take derivatives on the whole new product by the product rule.
  Each derivative of the triple is still a skew matrix. With the
  circle there are at most seven pairs of labels, at unrestricted
  spinor order. No exterior degree above fourteen can be formed
  from these labels in a two-spinor output.

On closing the old pair in the first test any omitted volume term
is in degree fourteen on the other pair at relative order zero.
The other parallel trace and all open crossings are exact as in
the bracket calculation. These checks hold for independent matrix
segments because the endpoints of the old Clifford word are
alternated. For $0\le m\le8$ the
[first relation](../spin-kernel.md#resolving-the-covariants)
in the orthogonal two-spinor module needs at least $17-m$ pairs
of labels, before imposing any matrix symmetries. This exceeds the
available count in each test. A free exterior end paired to another
free end by a metric is zero after alternation. Hence there is no
other source of higher grades. Equality of the evaluations therefore
implies
$$
                     G_{\rm pair}(R(B_A))=G(A)
                         \pmod{m-l\ge7}.
$$
This comparison would require another argument with three old
triples and a varied fourth trace at arbitrary order.
