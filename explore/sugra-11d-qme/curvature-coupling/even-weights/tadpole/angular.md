# Collision identities for arbitrary holomorphic interactions on the eleven-dimensional flat model

Here we justify the graph identities used in the [recursion](README.md).
All vertices are local full-wedge polynomials in the fields and
holomorphic derivatives, of any valence. The holomorphic quadratic
part of the action is one such vertex. Work coefficientwise in
the field arity of the output. We keep the free differential
$d'=d_{\mathbb R}+\bar\partial$ in the heat kernel.

## Contacts and closed forms

Write $(x,z)$ for the real and five complex coordinates. Use
$r^2=x^2+\sum_i |z_i|^2$ in heat units. On an oriented difference
the uncut propagator is
$$
 P=c\,r^{-11}\iota_H(dx\,d^5\bar z),\qquad
 H=x\partial_x+2\sum_i\bar z_i\partial_{\bar z_i}
   =r\partial_r+\mathrm i\partial_\phi
$$
where $\phi$ rotates the five holomorphic coordinates together.
Choose $c$ by the unit heat mass with the fixed holomorphic
volume. Indeed $H(r^2)=2r^2$ and its divergence on the displayed
six differentials is eleven. Hence $d'P=0$ away from coincidence,
and cutting it off by the radial heat factor below gives the
normalized heat kernel upon applying $d'$. The propagator is
unchanged by reversing both coordinates and differentials. Each
holomorphic derivative of order $m$ gives a multiple of
$\bar z^\alpha r^{-2m}P$, with $|\alpha|=m$. Apply the negative
of the indicated derivative at the opposite end of an edge when
using the same difference coordinate.

On $N$ vertices subtract one vertex as origin. Wedge one differentiated
propagator per edge and all $5(N-1)$ relative holomorphic differentials.
Use holomorphic Taylor monomials at uncontracted slots, keeping
their derivative labels. The resulting form is closed since every
relative $dz_i$ is present. On a connected graph with $E$ edges,
write $l=E-N+1$ for the loop number and $M$ for the total order
of derivatives on those edges. Before inserting Taylor monomials
the real scaling degree and common rotation weight of the form
are both $-5l-M$, counting the differentials. Retain holomorphic
Taylor degree $5l+M$, with the usual Taylor factorials. The
resulting form has degree zero in both senses, and contraction
with the simultaneous $H$ vanishes.

A contact is integration on the sphere of relative positions,
or link. Its form degree gives
$$
 5E=6(N-1)-1,\qquad N=5l+2,\qquad E=6l+1 .
$$
For this degree a change of section by a positive, smooth,
rotation-invariant radial factor leaves the result unchanged.
Indeed radial contraction equals minus $\mathrm i$ times
rotation contraction. The section change wedges the latter with
the logarithmic derivative of an invariant function, giving a
top form horizontal for rotation and therefore zero. At a rotation
fixed point the contraction vanishes directly.

Two useful consequences hold before integration. The edge forms
alone use the $6(N-1)$ relative real and antiholomorphic
differentials. If their degree reaches $6(N-1)$, they vanish
since $H$ is in their kernel. The same bound holds within any
subset with its own relative vector. Thus a contact with a
univalent vertex and $N>2$ vanishes by applying the bound to
its complement. Disconnected sets cannot give contacts either,
by counting the available relative forms separately on the
connected components. Self-edges pull back to zero with heat
regularization. Finally, reflecting the real coordinate multiplies
each edge by $-1$ and changes the relative orientation by
$(-1)^{N-1}$. Holomorphic tests are fixed, so odd-loop contacts
vanish.

## Convergence and the heat limit

We give the estimates for the present dimension. The
[dyadic collision argument](../../../../line-defects/4d-cs-crossing/fourth/variation/limits.md#3-simultaneous-small-distances-and-the-heat-prescription)
also describes the underlying distance partition. Use smooth
constraints fixing the overall log radius on a compact annulus
of the relative space, or equivalently take a sphere. For Stokes
multiply a form of one degree below link dimension by
$$
 W_\eta=\prod_{i<j} r_{ij}^{\eta},
 \qquad r_{ij}=|(x,z)_i-(x,z)_j|.
$$
This includes all pairs. At large positive $\eta$ the contact loci
are suppressed, and ordinary Stokes on the link gives the extra
term $\eta W_\eta\sum d\log r_{ij}$. We need its limit and the
top integrals without this term.

At a group $S$ of size $s$ shrinking at scale $\rho$ relative to
the other points, let $e$ be the number of its internal edges and
$m$ their derivative order. Its internal forms including all
relative holomorphic differentials have scale degree and rotation
weight
$$
 -5(e-s+1)-m .
$$
The same equality of the two degrees holds if one relative
holomorphic differential has been deleted. Use $d\log\rho$ and
shape coordinates. Smooth exterior factors have Taylor coefficients
whose rotation weights are at most their degrees, counting relative
differentials as well. After averaging the relative rotation no
negative integer power remains. At power zero the only possible
relative Taylor contributions use holomorphic coordinates and
their differentials. For the ordinary edge forms, in particular,
all exterior differential slots are evaluated at the collapsed
point. The inner product of forms at this power is annihilated by
$H_S=\rho\partial_\rho+\mathrm i\partial_{\phi_S}$, which kills
the holomorphic differentials and is horizontal for every internal
edge. A top integrand cannot have this nonzero vector in its kernel.
Thus a top integral gains a positive power of the scale. With a
single extra logarithmic differential the only exception is an
internal pair, for which $\iota_{H_S}d\log r_{ij}=1$.

These estimates are simultaneous. Insert a smooth dyadic partition
in all pair distances. Order the distance ranges and separate
blocks at gaps exceeding $4+\log_2 N$ dyadic steps. Across each
such gap the smaller distances define equivalence classes by the
triangle inequality. The resulting classes are nested or disjoint.
Use centers of the immediate children in units of the parent scale,
with one relative origin for each class. Child centers are separated
in their parent units. Within a block the possible offsets are
bounded in terms of $N$. The only unbounded sums are in ratios
$\lambda_S$ of class scale to parent scale, with logarithmic
measures. Relative rotations of the whole configurations of each
class commute. Their interior cutoffs are invariant, and every
exterior cutoff stays smooth in the small ratio in parent units.
Taylor expansion includes these cutoffs. Equivalently extend the
bounded shape domains by small margins with zero partition factors,
so the rotations and expansions require no moving boundaries.

After extracting each singular monomial the coefficients and all
needed Taylor derivatives are bounded on these domains. Expand
successively through the nonpositive integer powers, using integral
remainders. The rotation and contraction tests are identities in
the other ratios. At joint degree zero for two small classes the
independent logarithmic scale directions, tangent to the large
link at leading order by the orthogonal splitting, give two independent
vectors $H_S$ in the kernel before inserting the logarithmic
differential. A single one-form cannot remove both. Thus the
summable majorant after averaging is a constant times
$$
 \prod_S\lambda_S^{1+\binom{|S|}2\Re\eta}
$$
for the top case, and a sum of such products omitting at most
one of the unit powers for the logarithmic case. These are bounds
on the averaged pieces, with no absolute-convergence claim before
averaging. They continue the Stokes identity to positive $\eta$
and give the top limit at zero. For the logarithmic term multiplied
by $\eta$, the sum with two ratios below $2^{-a}$ tends to zero
uniformly with $a$ since $\eta\sum_{j\ge0}2^{-j\eta}$ is bounded
as $\eta\downarrow0$. On an isolated small class the internal
pairs therefore supply exactly the radial residue
$$
 \lim_{\eta\downarrow0}\eta\binom{s}{2}
  \int_0^{c_0}\rho^{\eta\binom{s}{2}}\,d\log\rho=1
 \qquad(c_0>0).
$$
Other ratio cutoffs can first be kept fixed and then removed by
the bound. Summing the partitions before taking this last residue
removes all their Taylor derivatives. For the overall sphere choose
a squared norm from a positive quadratic form in the real positions
and a positive Hermitian form in the complex positions. At an
isolated class one may take its weighted mean as center so the
inner and outer parts are orthogonal, for instance by using the
sum of squared distances from the overall mean. The norm has no
positive purely holomorphic inner Taylor coefficients. This
ensures the collapsed outer section is a legitimate radial gauge.

To compare the top operation with heat regularization, let
$\Phi_m(a)$ be the lower incomplete gamma ratio with shape
$11/2+m$, evaluated at $a=r^2/(4\epsilon)$. A differentiated
edge is multiplied by $\Phi_m$ at the ultraviolet cutoff, or
by $\Phi_m(r^2/(4\epsilon))-\Phi_m(r^2/(4L))$ with an upper
heat scale $L$. This follows by differentiating the radial heat
integral before integrating in time. Replacing an edge by the
differentiated heat kernel amounts to wedging its uncut form with
$d'\Phi_m(r^2/(4\epsilon))$ on the left, since $d'P=0$ there.
When $d'$ hits edge $i$ it gives $(-1)^{i-1}$. Bringing
$d'\Phi_m$ past the preceding odd edge forms gives another
$(-1)^{i-1}$, so the radial product rule is unweighted.
For the simultaneous $H$ it contracts to the logarithmic radial
derivative of $\Phi_m$. In the full relative volume this is
equivalent to the ordinary radial factor times the link form:
wedging a one-form annihilating $H$ with the contact form gives
zero in top degree. Thus summing over the heat-edge choices on
the common lower face integrates the derivative of the product
of lower cutoffs. At fixed separated shape, its radial integral
tends to one as $\epsilon\downarrow0$, also with the upper
subtractions held at fixed positive $L$.

For precision, use a compact overall radius cutoff equal to one
near zero. On a fixed shape the marked edge localizes this radius
to zero. Leading Taylor terms give the link integral, higher
positive radial powers tend to zero and negative powers disappear
by the common angular average. The unmarked incomplete gamma
factors and their logarithmic derivatives of each prescribed order
are bounded uniformly on the positive ray. The marked derivative
and its logarithmic derivatives have bounded absolute integrals
in log radius, by substitution of $r_{ij}^2/(4\epsilon)$ at the
marked edge. On the dyadic domains derivatives in separated shape
variables introduce only bounded factors multiplying these
logarithmic derivatives. Hold the ratio of each edge's own
dyadic scale to the heat scale fixed as an auxiliary parameter
during Taylor expansion. Internal radial weights remain invariant
under each class rotation. The same top estimate consequently
dominates the shape terms uniformly after radial integration.
This proves equality with the heat contact, including for
differentiated vertices. For the one-edge graph it is just the
unit delta distribution with the specified distributional
derivatives. This fixes the tree bracket normalization.

## Derivatives and the quadratic identity

The contact descends modulo holomorphic total derivatives at
every input. For a nonroot vertex a derivative on that input
differentiates all its incident kernels and all its uncontracted
tests by the ordinary product rule. This is the Lie derivative
of the closed relative form in the corresponding holomorphic
coordinate. Apply the regulated Stokes calculation to the form
with one $dz$ contracted out, now using one more degree of
holomorphic Taylor tests. At a possible residue use coordinates
relative to an inner vertex and the outer configuration. If the
missing $dz$ is internal, the inner contact would require all
$6(s-1)$ real and antiholomorphic differential slots from edges.
If it is external, the inner contact has its usual degree, and
the outer edges supply all $6(N-s)$ such slots. Both cases vanish
by the kernel bound above. Hence every such Lie derivative integrates
to zero. The root derivative follows by simultaneous translation
and integration by parts in the output. Changing the root amounts
to translating all tests by the same relative coordinate, giving
only total derivatives after integration.

For the double operation take instead
$$
 N=5l+3,\qquad E=6l+2,\qquad 5E=6(N-1)-2 .
$$
The closed form has one degree less than link dimension. Stokes
therefore sets the sum of the radial residues to zero. In a
nonzero residue the inner edges fill precisely $6(s-1)-1$ slots.
The log differential supplies the missing radial slot. The
remaining edges have the contact degree on the contracted graph.
The leading inner Taylor terms are purely holomorphic as proved
above. Consequently each such term is an inner contact with the
outer edges as uncontracted flags, followed by the outer contact.
For a holomorphic derivative assigned to an outgoing flag the
Taylor derivative differentiates that very outer kernel. More
explicitly, expand an external factor at displacement $\xi$ from
the inner center as $\sum_\alpha \xi^\alpha
\partial^\alpha/\alpha!$ acting at the center. If several factors
share the displacement, its multinomial expansion is exactly the
Leibniz rule at the contracted vertex. This proves composition
for arbitrary finite jets, with no restriction on incoming
holomorphic momenta. Only inner and outer even loop numbers
survive by reflection.

Here are the relative signs and multiplicities. Use labelled
vertices and put the ordered odd edge forms first, followed by the
relative holomorphic volumes. Apply the corresponding odd Wick
contractions to the vertex factors in that same successive order.
Exchanging two edges reverses both signs. Exchanging nonroot
vertices changes both the orientation of the real relative space
and the holomorphic volume order by a minus sign. The same applies
to a change of the grounded vertex since the determinant on vertex
differences occurs to powers eleven and five respectively.
Graded signs on the polynomial letters are precisely the Koszul
signs of the contractions. Thus we may put inner relative
coordinates and inner edges first, and use the same origin for
the inner space and its contracted vertex. The transformation on
vertex differences is unimodular.

For each surviving split the inner and outer numbers of edges
are odd, and both numbers of relative vertices are odd.
Moving the outer edges past the inner holomorphic volumes gives
the same minus sign in every split. With real orientation
inner then outer, both link dimensions are even. Taking the
outer radial slot first to orient the large sphere and the inner
radial slot for the residue thus gives another common sign,
independent of the split. The radial insertion is normalized to
one above. Applying the inner contractions before the outer ones
is exactly the signed Wick product on the original ordered
letters. Equivalently insert an odd output by an auxiliary odd
scalar to keep all action inputs even. Moving that scalar past
the outer odd contractions contributes the same sign at every
split. In particular the Stokes sum has a single common orientation
sign, which drops out. Reversing the whole Wick order contributes
$(-1)^{E(E-1)/2}$, always one for contacts with $E=12r+1$.
The graded signs of the marked heat-edge sum above are obtained
by moving its extra differential past the preceding odd edge
forms, or by moving the corresponding contraction to the front.

Divide a labelled $N$-vertex contribution by $N!$ and count
distinct contractions of polarized flags. Choosing the $s$
inner labels gives $1/(s!(N-s)!)$. This is the Taylor weight
of the inner operation times the Taylor weight of an outer
operation with one distinguished input. Edge-order factorials
cancel their permutations, including by orbit counting for
repeated slots. Loops add under contraction. Summing the residues
at fixed loop order proves
$$
 \mathcal F'_u(J)\mathcal F_u(J)=0
$$
on local densities. This is the unrooted convention of the
[two-loop calculation](../../../collaboration/current_complex/mixed_integration/README.md#one-planar-wave-cycle-for-the-complete-four-plus-five-class).
The univalent-vertex test proves independence of the positive-loop
operations from $\tau V$. Finally the tree identities follow from
$\{I,I\}=0$, $bI=0$ modulo a total derivative, and $bV=0$.
