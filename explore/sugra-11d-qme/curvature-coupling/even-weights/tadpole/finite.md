# From the local equation to a positive heat scale

In the same flat theory let $J$ be the interaction constructed in
[the recursion](README.md), after the substitution
$u=\hbar^2,\ \tau=c\hbar$. Here the free field differential is
$d'=d_{\mathbb R}+\bar\partial$. The holomorphic quadratic term
$\int\beta\,\partial\cdot\mu$ is included among the interaction
vertices. Use compactly supported smooth tests for the external
fields. This section proves a formal effective master equation at
each fixed heat scale $L>0$, with the tadpole retained. All
convergence statements are coefficientwise on tests.

## Effective vertices

Let $\partial_{P_{\epsilon,L}}$ denote the even Wick contraction
using the heat propagator integrated between $\epsilon$ and $L$,
and $\Delta_L$ the odd contraction with the scale-$L$ heat kernel.
The factors of one-half in these contractions count an unordered
pair once. Use the sign with
$$
 [d',\partial_{P_{\epsilon,L}}]=\Delta_\epsilon-\Delta_L .
$$
This follows by applying $d'$ to the difference kernel, or by
differentiating the heat integral in its time variable. Set
$$
 I_\epsilon[L]=
 \hbar\log\left(\exp(\hbar\partial_{P_{\epsilon,L}})
                   \exp(J/\hbar)\right).
$$
The logarithm denotes connected Wick terms. At fixed external
arity $a$ and loop power $\ell$ there are finitely many such terms.
For graph loop number $l$ and valences $d_v$,
$\sum_v(d_v-2)=a+2l-2$. At most $\ell-l$ positive-order vertices
can occur, so the number and total valence of vertices of valence
at least three are bounded. The order-zero quadratic vertices
cannot pair with each other since their two letters are $\beta,\mu$
and the contractions are $\beta,\nu$ and $\mu,\gamma$.
Thus their number is bounded by the slots of the other vertices
and the external slots. Discard field-independent constants.
A connected contracted graph with no external legs vanishes anyway,
since differences do not supply the six differentials at the
common center.

The limit $I[L]=\lim_{\epsilon\downarrow0}I_\epsilon[L]$ exists.
For each unmarked graph use the [distance partition and relative
rotations](angular.md#convergence-and-the-heat-limit), including
the group of **all** the vertices as a possible small cluster.
Now the external test fields can contain general real and
antiholomorphic component differentials. Each differential pulled
from such a slot into an inner relative variable costs one scale
power and has rotation weight at most zero. Taylor monomials of
smooth coefficients have weight at most their order. As before
a leading degree-zero term therefore uses only holomorphic Taylor
coordinates and no relative external differentials. The inner
edge product has a nonzero tangent vector $H_S$ in its kernel
and cannot be top degree there. The positive-power estimate
applies unchanged with the two heat cutoffs. Local Taylor estimates
use only finitely many seminorms of the tests in any fixed graph.

There is no large-distance boundary at fixed $L$. Outside unit
distance each heat edge and its finitely many derivatives are
bounded by a polynomial times $\exp(-c_L r^2)$ uniformly for
$0<\epsilon<L$, with $c_L>0$. A connected graph with an external
test has an anchored point. A spanning tree connects the bounded
clusters to the anchor, leaving an integrable Gaussian majorant in
the large displacements. For example one can first group by the
connected components of pairs at distance at most one. Each group
has bounded diameter. Small-ratio estimates within these groups
are uniform in the separations of the groups with a slightly
smaller Gaussian rate, since Taylor differentiation on separated
pairs costs only a polynomial. This also works for a fixed positive
heat kernel on a distinguished extra edge.

At small $L$ rescale all positions relative to an anchored vertex
by $\sqrt L$. The remaining heat range is zero to one. Taylor
expansion of the tests at the anchor gives local coefficients,
with any finite remainder bounded by the same small-distance
estimates and Gaussian polynomial moments in the rescaled variables.
More explicitly take sufficiently many additional Taylor orders
to cover the finite derivative seminorm in the preceding bound.
After extracting the explicit common scale power of the kernel
and differentials, the differentiated remainders have the desired
order uniformly with polynomial growth in the rescaled variables.
Angular averaging and the all-vertex kernel bound remove every
nonpositive scaling term on graphs with edges. Thus the expansion
begins with $J$, with positive powers of $\sqrt L$ from contractions.
This is locality as an expansion on tests, with no limit at
infinite heat time required.

## Marked graphs

The same estimates give the following insertion identity. A
single marked edge $K_\epsilon$ in place of the propagator, summed
over its possible positions with Wick signs, converges to the sum
over collisions containing the mark. The inner vertex is exactly
the [local contact](angular.md), followed by ordinary heat
contractions to the exterior vertices. This includes collisions
of all vertices, whose exterior graph consists of a single vertex.

To verify the limit, write the differentiated marked kernel as
$d'\Phi_m\wedge\partial^\alpha P$ in the notation of the angular
proof. The one additional differential can remove at most one
of the independent small-scale kernel vectors. If it removes the
one for $S$, both its endpoints are in $S$. The bounded scalar
factor replacing $d\log r_{ij}$ is a logarithmic derivative of
the incomplete gamma ratio at $r_{ij}^2/(4\epsilon)$. Every
fixed number of further logarithmic derivatives retains uniform
summability on dyadic annuli of that argument: at zero the bound
is a positive power, and at infinity a polynomial times an
exponential decay. With all other ratios fixed the marked distance
varies by the exceptional scale times a bounded factor in its own
distance block. This sums the exceptional ratio uniformly in
$\epsilon$. All other ratios still have a positive power. In
particular the contribution where two ratios are below $2^{-M}$
is bounded by a constant times $2^{-M}$. With all ratios bounded
below the marked kernel tends to zero. It suffices to analyze
one isolated collision at a time, first excluding additional
small ratios and then removing that exclusion. The Taylor
derivatives of distance partitions disappear upon summing, as
in the angular proof.

For this isolated group only the leading holomorphic Taylor
coefficients can contribute, with the entire six-dimensional
component wedge at the collapsed vertex. Moving the marked
differential to the front with its contraction sign gives the
ordinary radial derivative of that edge's lower cutoff. Summing
marks internal to the group and integrating gives one, as in
the link calculation. The inner degree constraint is precisely
the contact degree. The derivatives on exterior propagators
are those from the Leibniz expansion at the contracted point.

For the signs one may keep the relative holomorphic volumes as
the fixed integration densities pairing the six-component exterior
algebras. Integrating out one such algebra is even. Both the
propagator and the letter contraction are odd on an unmarked
edge. The marked form has even degree, with its letter contraction
still odd. Moving the marked contraction through $i-1$ ordinary
edges gives $(-1)^{i-1}$, compensated by the same sign moving
$d'\Phi_m$ to the front. An inner contact has an even total
relative component degree and odd letter parity, just as a single
defect vertex. Equivalently apply inner contractions first and
then the outer Wick operator. The Koszul signs then include
exactly those of an odd inserted vertex. The labelled subset
count of the angular identity gives the unrooted coefficient of
one distinguished insertion with all other vertices ordinary.

## Master equation and scale compatibility

The heat contractions commute in the graded sense. Hence at
positive cutoffs
$$
 (d'+\hbar\Delta_L)\exp(\hbar\partial_{P_{\epsilon,L}})
 =
 \exp(\hbar\partial_{P_{\epsilon,L}})(d'+\hbar\Delta_\epsilon).
$$
Apply this identity to $\exp(J/\hbar)$, divide by
$\exp(I_\epsilon[L]/\hbar)$ and multiply by $\hbar$.
On the right $d'J=0$ by the full wedge and integration by parts.
Also $\Delta_\epsilon J=0$ since a difference kernel restricted
to the diagonal has zero relative differentials, including after
holomorphic differentiation. The remaining connected terms have
one marked edge between two input vertices from
$\{J,J\}_\epsilon/2$. Their limit is the connected propagation
of one insertion of $\mathcal F_{\hbar^2}(J)$ by the preceding
calculation. The loop power is additive under contraction of the
marked cluster. This propagation vanishes by the local equation.
It respects integration by parts in the inserted vertex, first at
positive cutoffs and then by the tested limits.

On the left the limit commutes with the free derivative and
the fixed-scale contractions. The same unmarked estimate covers
the smooth extra edge and its derivatives, including on a
connected product of two vertices. A scale-$L$ contraction within
one bare local vertex is zero on the diagonal. Consequently
$$
 d'I[L]+\hbar\Delta_L I[L]+\tfrac12\{I[L],I[L]\}_L=0 .
$$
For $0<L<L'$ the identity
$P_{\epsilon,L'}=P_{\epsilon,L}+P_{L,L'}$ similarly gives
$$
 \exp(I[L']/\hbar)=
 \exp(\hbar\partial_{P_{L,L'}})\exp(I[L]/\hbar)
$$
as a connected expansion. The smooth additional edges in this
identity have the same Gaussian estimates. These identities use
the [formal specialization and degree bound](README.md#recovering-both-couplings)
at each fixed arity. Neither the flat undeformed scalar-ghost
vacuum nor the physical scalar equivariance is imposed here.
