# The first-order algebra on the formal disc

Use the [bulk parameters](bulk.md) modulo the square of the ideal
$(\hbar,e,\alpha)$. On a commutative branch use the corresponding
specialization. Work with the [heat propagator](../../../notes/5d-cs-all-orders/sections/setting.tex)
and the defining trace. In the [rigidity statement](rigidity.md)
the second hypothesis follows at this order for the **later-left**
line convention under the following assumptions on observables.

* Use supported perturbative BV observables with their normalized
  renormalization group maps. A local insertion at positive scale is
  obtained by summing graphs meeting it. On disjoint supports the
  factorization map is the joint insertion. Use the full ghost complex
  and the linearized effective master equation for insertions.
* Take rotation-finite observables at each filtration quotient and
  complete as in [Costello, §8](https://arxiv.org/abs/1705.02500v1).
  Use flat filtered lifts, with classical reduction the Chevalley–Eilenberg
  complex of matrix-valued formal holomorphic functions. Use the
  restricted bar dual, with finite words and polynomial modes at each
  parameter order.

These are hypotheses on the factorization algebra. The bulk master
equation alone does not specify a supported observable model. We
give the comparison on intervals including higher coherences, since
counting connected graphs alone does not control a transferred
$A_\infty$ structure.

## One insertion

The local labels are exterior polynomials in the divided holomorphic
jets of the matrix ghost $\chi$. Write $d$ for the Chevalley–Eilenberg
differential. Its classical term is $d\chi=-[\chi,\chi]/2$. Include
in the same formula the first derivative bracket from
[$J_1$](coproduct.md), using the trace dual in its last slot and
$\partial_z f\,\partial_w g-\partial_w f\,\partial_z g$ on the two
polynomials. This bracket satisfies Jacobi to first order by the
first bulk equation.

For a label $a$ at time $t$ substitute the superfield pulled back to
the line, keeping the $dt$ component. Denote its normalized insertion
at fixed upper heat scale $L$ by $\Psi_L(a)$. With differential forms
first and effective observable differential $Q_L$, descent reads
$$
 (d_t+Q_L)\Psi_L(a)=\Psi_L(da).                                    \tag{1}
$$
Indeed insert the full exterior polynomial against a compactly
supported test form with a square-zero source. The linearized
master equation has the free derivative on the test form and the
one-edge tree contraction on the label. This last contraction is
the indicated differential by the product rule, including the
derivative cubic. A self-edge pulls back to zero. Every remaining
total contact through the source at this order has one loop and
vanishes by reflection of the real relative coordinates.
[Wang–Williams, Propositions 3.18(1), 3.21–3.23](https://arxiv.org/abs/2407.08667v3)
give smooth dependence on the unintegrated root, locality with
only holomorphic derivatives, proper-face factorization and the
odd-loop vanishing. Thus one first uses the relative calculation
and then pulls the root form back to the line. In particular (1)
has no additional unary term. For separate points (1) holds with
the tensor product differential.

## A collision with smooth tests

A connected component meeting $k$ marked points and $V$ bulk
vertices with $E$ edges has
$$
 E-V=k-1+\text{number of independent cycles}.
$$
This is its power of $\hbar$ before counting derivative vertices.
At first order there is at most one component meeting two points.
It is a tree with ordinary cubics. Its unique path between the
points meets $m$ internal vertices. The remaining flag at each
cubic carries a smooth test superfield dressed by classical trees.
The other letters of either insertion carry their separate rooted
trees. These assertions hold coefficientwise in field arity. At
finite $L$ a tree edge convolved against a smooth test has bounded
derivatives on compact sets by moving derivatives onto the test.
The undifferentiated kernel has spatial $L^1$ norm bounded by a
constant times $u^{-1/2}$ at heat time $u$, integrable down to zero.

Put the endpoints at times $0,\tau$ and generate holomorphic jets by
$p,r$ with barred displacements zero as in [the jump](jump.md).
For the $m+1$ edge times $u_i$ put $T=u_1+\cdots+u_{m+1}$.
After the internal Gaussian integrals the scalar measure, apart
from constants, is
$$
 T^{m-5/2}e^{-\tau^2/(4T)}\,dT
$$
times simplex measure in the ratios $u_i/T$, restricted by $u_i\le L$.
An internal position after the first $j$ edges has holomorphic mean
$p_s=(1-s)p+sr$ for $s=(u_1+\cdots+u_j)/T$. Holomorphic derivatives
at the endpoints act on the tests with weights $1-s,s$. This
identity for smooth tests follows by differentiating the real
Gaussian translation formula in the holomorphic directions at zero.
The endpoint Gaussian has zero holomorphic derivatives of positive
order there.

Use the oriented differences from left to right. A barred difference
on edge $i$ divided by $u_i$ contracts with the holomorphic position
after edge $j$ with covariance
$$
 4\big(s-\mathbf 1_{i\le j}\big).
$$
Here the indicator tests the order of the edges. By Gaussian
integration by parts each such factor gives bounded holomorphic
derivatives of the tests. Two barred differences have zero covariance.
There are only $m$ independent differences of each antiholomorphic
one-form, even when the two endpoint time differentials are
independent. Thus the directions omitted by the $m+1$ two-forms must
include both $\bar z$ and $\bar w$.

If $q$ omissions are real, $q\le m-1$. Each real numerator divided by
twice its edge time has mean $-\tau/(2T)$ and centered standard
deviation bounded by $(2u_i)^{-1/2}$. Gaussian moments, absorbing
powers of $|\tau|/\sqrt T$ in half the exponential, bound their
product after integration by
$$
 C e^{-\tau^2/(8T)} T^{-q/2}
 \prod_{\substack{i\\\text{real omissions}}}(u_i/T)^{-1/2}.
$$
The simplex singularities are integrable. The radial exponent is
$m-5/2-q/2\ge m/2-2$, giving continuity at $\tau=0$ for $m\ge3$.
The path with $m=0$ vanishes. For $m=1$ the barred vector on the
second edge is the negative of that on the first, so their
alternating product vanishes even with the normal time differential.

For $m=2$ the case $q=0$ is integrable. For $q=1$ the centered real
factor moves onto a time derivative of the tests with bounded
coefficient by Gaussian integration by parts. This part is continuous.
For the mean term the radial measure is a constant times
$$
 \tau T^{-3/2}e^{-\tau^2/(4T)}\,dT .
$$
On $0<T<\infty$ the displayed measure has total variation
$2\sqrt\pi$ for
$\tau\ne0$, and its mass outside every fixed neighborhood of zero
tends to zero. The Gaussian averages therefore evaluate the
differentiated tests on the diagonal, uniformly bounded in the
simplex variables. On the common-time pullback all relative exterior
directions are saturated. The two remaining fields multiply by the
ordinary exterior product there. Their derivative weights, signs and
normalization are exactly those of [the three propagators](jump.md).
Thus the extra one-sided term is **half the signed jump**. The same
bounds give continuous one-sided limits of the form coefficients
before the common-time pullback.

All continuous terms are the coincident graphs of the ordinary
product label, including its internal contractions. For two
different letters the two mixed contractions in a second derivative
cancel the Wick factor $1/2$. A smooth change of propagator on the
path cuts it into smooth convolutions with trees, so it adds only
continuous terms. This also permits a properly supported parametrix
agreeing with the heat singularity.

## The product and its differential

Write $B$ for the [earlier-left graded commutator](jump.md) on two
ghost letters, including $\hbar$. Extend $B$ to a graded biderivation.
The path uses one letter at each end, giving precisely this
extension, with signs from moving the two letters past spectators.
For times in increasing order the collision product is
$$
 a*b=ab+\tfrac12 B(a,b).                                           \tag{2}
$$
The remainder of the graph at a collision is the classical dressing
of the two output letters. This is $\Psi_L$ of the correction in
(2) since the correction already has parameter degree one.
Simultaneous collisions have the same formula summed over pairs.
In particular (2) is associative modulo the square of the parameter
ideal by the two product rules.

For a direct differential check let $W(f,g)$ be the unit triangle
average in (1) of [the jump](jump.md). Then
$$
 f(p)W(g,h)-W(fg,h)+W(f,gh)-W(f,g)h(r)=0.                          \tag{3}
$$
Expand by the product rule. At $0<a<b<1$ the three differences are
$f(p)-f(p_a)$, $g(p_b)-g(p_a)$ and $h(p_b)-h(r)$. Integrate their
derivatives along the segment to obtain a common ordered triple
$0<s<t<u<1$. The integrand is $-2$ times the determinant
with rows given by $f,g,h$ at $p_s,p_t,p_u$ respectively, and columns
$\partial_z,\partial_w,(r_z-p_z)\partial_z+(r_w-p_w)\partial_w$.
It vanishes identically.

In fact put $A(s)=\operatorname{ad}\chi(p_s)$, so the classical
differential gives $dA=-A^2$. Denote the unit ordered average of
$\partial_z A(a)\partial_w A(b)-\partial_w A(a)\partial_z A(b)$
by $J$, with the derivatives taken before evaluation on the segment.
The kernel $B$ on probes of colours $H,H'$ is
$-\hbar\operatorname{tr}(H J(H'))/(8\pi^2)$.
The derivation condition is
$dJ+A(0)J-JA(1)=0$ by invariance of the trace. The coefficient of
each ordered triple of adjoint matrices is (3). Terms involving the
first derivative cubic acting on $B$ have parameter degree two.
Thus (2) and $d$ give an augmented differential graded algebra.

## Comparison on intervals

For each interval take smooth cubical chains on weakly ordered
tuples of times in the interval, labelled by tensor powers of the
local complex. Normalize by degenerate cubes. Merge adjacent equal
slots by (2) and forget unit slots. The relations are imposed by the
maps from the corresponding diagonals and projections. A cube of
dimension $k$ has degree $-k$ with boundary differential. Concatenate
tuples in disjoint ordered intervals using the tensor product sign.
Multiplying all labels and augmenting the chains is a map to the
constant interval algebra (2). Simultaneous affine contraction to
any point of the interval respects the relations and gives a chain
homotopy inverse objectwise.

For a cube $C$ with labels $a$ send
$$
 C\otimes a\ \longmapsto\
 (-1)^{k(k-1)/2}\int_C\Psi_L(a)_{[k]},                              \tag{4}
$$
where $\Psi_L(a)_{[k]}$ is the degree-$k$ form of the joint
insertion. The collision calculation gives exactly the diagonal
relations. For Stokes first replace the $i$th time by $t_i+i\delta$
for sufficiently small $\delta>0$, and then take $\delta$ to zero.
The one-sided bounds apply to the cube and to every boundary face.
Equation (1) gives the chain map sign since successive prefactors
in (4) differ by $(-1)^{k+1}$. The prefactor for dimensions $k,l$
together differs from their product by $(-1)^{kl}$, exactly the
additional sign from moving forms through coefficients. Thus (4)
preserves disjoint products.

Classically its restriction to a single point induces the formal-disc
quasi-isomorphism. Indeed restricting a field to holomorphic,
time-independent ghosts kills every nonempty dressing tree by form
degree and evaluates the original jet label. The free de Rham and
Dolbeault resolutions followed by the field-number filtration give
the classical comparison. Flatness and the two-step parameter
filtration now give the quasi-isomorphism through first order.
The two interval maps give a strict algebra model for the ordered
$E_1$ structure to this order. This excludes additional higher
products in this model, including those that a choice of transfer
could introduce from disconnected graphs.

## Passage to line modes

Choose the graded opposite product
$a\circ b=(-1)^{|a||b|}b*a$ for later-left line order.
Let $C$ now be the universal degree-one ghost paired with the line
modes. The bar relation is
$$
 dC+C\circ C=0 .
$$
For two odd letters $\circ$ gives the ordinary exterior product
**minus** $B/2$. Hence evaluation on $zX,w^nY$ gives the classical
current bracket plus $nw^{n-1}$ times the trace dual of $J_1$ on
$X,Y$, and **plus** the transpose of $B/2$ on symmetrized words,
as evaluated in [the jump](jump.md). With the earlier-left product
in this same bar equation the quadratic correction has the opposite
sign.

Indeed all dual bar words have nonpositive degree. Those of degree
zero use only degree-one labels. Those of degree minus one have
exactly one degree-two label. Their boundaries generate precisely
the two-sided ideal of the displayed relations. There is no scalar
multiple of the algebra unit since this bar differential has no
zero-input term. The classical
cobar complex of Lie chains resolves the enveloping algebra by
the exterior-length filtration and the ordinary symmetric Koszul
resolution. Its vanishing negative cohomology gives the ordered
basis lift over the square-zero extension. There is no further
linear term from ordering since $B$ is symmetric on the two odd
probe letters. This proves the first-order assertion in these
generators. The [all-order filtration argument](filtered.md) derives the
ordered basis from a supported filtered family. Existence of
that family is a separate input to [rigidity](rigidity.md).

[Exterior, heat, cocycle and chain signs](chain.py) · [replay](chain.log).
