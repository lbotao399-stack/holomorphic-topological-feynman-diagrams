# The third wall derivative on the ninth input

Let $d,T,T_2,T_3$ denote the first four coefficients of the
[wall derivative](../../heat.md#the-two-identities) on a wall
insertion. Write $\delta$ for the order-zero differential on
all spinor counts, so its action on the coefficients with zero,
two and four spinors is
$$
 (P,Z,C)\longmapsto
       (dP,d_S Z+\beta P,d_S C+\beta Z).
$$
Here $d_S$ includes spinors as an abelian ideal, and $\beta$
substitutes their bracket into a skew argument. Use the
[alternating representative at four](lattice-sign.md) and the
[free ninth representative](six-free.md) through seven vectors,
including the two metric completions. Thus the four-spinor terms
here have explicit bracket pairs or spin metrics, including the
whole-product derivatives at four and six. Use the full closed
skew and two-spinor pair. Retain these four-spinor terms and put
zero for counts above four in this calculation. Call this insertion $H$.
Closed spin paths use the scalar Clifford trace with dimension
$128$, and all individual Hessian placements, including
crossings, are retained. A superscript gives the output
spinor counts.

On pure formal traces through seven vectors one has
$$
 d T_3^{[0]}H+T^{[0]}T_2^{[0,2]}H+
      T_2^{[0]}T^{[0,2]}H+T_3^{[0]}\delta H=0 .                 \tag{1}
$$
The last term is zero on this representative. The direct
$T_3^{[0]}H$ evaluates to the actual reflection average in this
range. The two-spinor outputs in (1) are formal products before
any reduction of the Clifford grades. In particular
$T^{[0,2]}H$ includes the four-to-two hexagon on the actual
free marks. The identity makes no choice of a lift of the
four-spinor coefficient at ten.

## Topology

A pure output requires even internal spinor valence at every
vertex. An insertion with six internal spinor flags costs at
least three independent cycles. At three loops the
[time-row equation](../../heat.md#the-common-lower-face)
has $c=b$, so all fifteen rows are complex. The graph cannot
have a bridge or an articulation. A bridge loses its time
direction, and components separated by an articulation admit
independent time dilations. The latter follows by solving the
current equations with the common vertex grounded. Each
connected bulk component would require at least two attachments
and hence more bulk edges than vertices. Thus the graph is
entirely on the wall, with sixteen edges and fourteen vertices.

Deleting any vertex of internal valence $k$ leaves a connected
graph with cycle number $4-k$. Therefore $k\le4$. If a marked
vertex has valence four, the other vertices of valence above
two are either one quartic or two cubics. In the first case
there are four parallel arms. In the second case suppressing
bivalent sites gives two arms from the mark to each cubic and
one between the cubics. Loops at one core vertex would give
a bridge or articulation, so these counts specify all cases.

At two loops there is no first-order wall coefficient. The
one-potential curvature vertex gives $c=b$ and is excluded by
the same bulk-edge count. The remaining possibility is the bulk
form cubic.
An open spinor subgraph of cycle rank two would carry the
entire cycle space. The complex time rows then depend only
on open ratios, the real ones on bulk ratios, giving separate
dilations. With no real rows the bulk edges are bridges.
This excludes a quartic spinor insertion. At lower loop
counts it is excluded by the valence test. Thus four spinors
enter the direct pure operation only at three loops and its
vector count cannot decrease. The same conclusions hold
with a second marked wall vertex. At one and two derivative
orders the [earlier cutoffs](../second-contact.md#which-graphs-can-consume-spinors)
apply.

## The zeroth-order defect in the Hessian

Differentiate the heat identity as in the
[second-order calculation](../second-contact.md#the-hessian-terms)
in large orthogonal dimensions divisible by eight. Use the
same metric and representation extension, without imposing
spinor Jacobi. Extract the pure output at relative order
three. The order-zero defect is just the metric Jacobi
tensor on four spinors. In the Hessian it is the quartic
vertex of the preceding discussion.

If the other mark is $P$ or $Z$, the two spin paths returning
to the Jacobi vertex contain at most thirteen skew actions
in total. Indeed in the core with two cubics there are eleven
sites besides the cubics. A metric pair adds no action, and
each single exterior triple or quintuple acts as **one**
skew matrix, also after differentiating a skew slot. The
metric and single paths exhaust the pair through seven.
In the two-quartic core all four parallel arms carry spinors,
so a second quartic with fewer than four spin flags is impossible.
One returning path therefore has at most six actions.
Its skew part has exterior degrees $2,6,10$, and contraction
with the Jacobi tensor is zero by the
[plane computation](jacobi.md#contraction-with-the-jacobi-tensor).

If the mark is $C$, it is the opposite quartic. Take one term
of the spinor pairing at this vertex, leaving its skew labels
uncontracted during the spin calculation. Each joined pair
has either one skew action from $Q$ or just a spin metric.
On a $Q$ pair only the total momentum occurs, including any
derivatives on a whole marked product. On a spin metric pair
with momenta $r,r'$ one has $r\wedge r'=(r+r')\wedge r'$,
with the higher derivatives on the sum. The
[parallel-path bound](four-arms.md#the-relative-action)
on the two joined paths therefore gives at most $4+1=5$
actions in either case. All dependence on the two other
arms is retained. The same Jacobi contraction is zero.
This proves the vanishing for every Hessian placement.

## The positive-order defects

At order one the remaining operation has order two and
can consume at most two spinors. Both needed parts of the
defect vanish formally by the
[lower Hessian calculation](../second-contact.md#the-hessian-terms).
At order two the remaining operation has order one and again
needs only zero and two spinors. The pure part is the same
as in that calculation. For the two-spinor part we give
the additional check.

There are at most six ordinary skew arguments at order two.
The order-two wall vertex has length seven and uses the
[metric and Lie extension](../../current.md#relative-colour-calculation).
The tree terms use ordinary contractions and open spin
products. A one-loop term with the first-order bulk cubic
has no open cycle. The all-open two-loop term is a theta
with ordinary cubics. If a closed spin cycle is present,
two arms of the theta are its spin edges. The two external
spinors must then be attached on the third arm, since an
ordinary cubic with two spin edges has only a skew flag
left. Use the [parallel bound](four-arms.md) on the closed
cycle, keeping the other arm fixed. At most $4+2=6$
actions remain, too few for a volume trace. All open spin
products evaluate by ordinary Clifford multiplication.

The metric covariants in this two-spinor defect consequently
have exterior degree $2m\le12$. At most six matrix labels
are available, fewer than the [first relation](../spin-kernel.md#resolving-the-covariants)
at $17-m$. Complementary exterior degrees stay independent
on orthogonal covariants by [simultaneous reflection](../clifford.md#the-colour-modules).
Actual vanishing therefore gives formal vanishing.

At order three the remaining operation is the open tree
bracket and needs just the pure defect, with at most ten
skew arguments. Extend the pure third wall coefficient by
its reflection-even metric formula. No spinor coefficient
of that vertex enters this pure defect. In terms with
positive lower inputs at most one spin cycle can occur.
In a three-loop term with ordinary vertices alone there
are at most fourteen spin actions, fewer than the sixteen
needed for two volume traces. Consequently the scalar
calculation is the reflection average. The pure defect
vanishes formally by actual vanishing and independence
through ten letters. The bulk defects are zero at all
these lower orders.

The [large-dimension specialization](../spin-contact.md#why-the-identity-is-formal)
now gives (1) since all its Hessian terms vanish.
On the chosen input $dP=d_S Z+\beta P=0$ and the
[metric identities](all-source.md#the-input-after-metric-completion)
together with the free four- and six-vector equations
give $d_S C+\beta Z=0$ through seven, before taking
any spin trace. No six-spinor input contributes to the
pure third derivative.

## Evaluating the direct term

For $P,Z$ there cannot be two independent spin cycles
meeting the insertion. A spin cycle disjoint from it can
coexist with one meeting it only at three loops. In that
case the total number of spin actions is at most fourteen,
counting the single marked action. For $C$ use the core
with two ordinary cubics. The joining arm between them
is skew. A crossed pairing produces one spin trace.
If the pairing produces two traces, each uses the two
parallel spin arms at one cubic and at most $4+1+1=6$
actions by the same bound, with one endpoint action at
the cubic. Thus a product of two chiral volume terms is
absent. In every case the scalar trace gives the actual
reflection average.

In the mixed two-loop case a single spin cycle involving $Z$ could
also meet its higher-vector input. The [cutoff](../../twelve.md#vector-counts-and-internal-spinors)
requires at most eight vectors on this input. At eight only a spin
metric completion is present by [the point calculation](all-source.md#the-input-after-metric-completion).
The reflection argument still uses a single chiral trace.

The spinor coefficient at determinant ten in (1) is the
one computed from these ordinary pairings. A different
lift of that coefficient may have a kernel contribution
already at seven. Equation (1) does not discard such a
difference.
