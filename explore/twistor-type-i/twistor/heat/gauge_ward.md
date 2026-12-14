# Local data at degree zero for every gauge and scalar input

Use the regular compactification, the $\mathfrak{so}(8)$ trace
convention and the two independent edge weights of the
[forward construction](forward.md). Take **arbitrary** smooth
open forms $X$ and scalar forms $\phi$ in the regular bundles,
with the total degrees of the [minimal fields](../../../physics/anomalies/ks-exchange/minimal.md).
Set the external closed two-form $\eta$ to zero. Keep its
propagator and bracket. Call this restriction to external inputs
the gauge and scalar sector. The free differential on cochains
restricts to the ordinary Dolbeault differential there, since
the extra variation of $\phi$ contains $\eta$.

**Theorem.** One can impose local initial values also at
topology degree zero in this sector, simultaneously with the
prescribed sphere and disk initial values on **all** fields.
The positive-length action solves the master and transport
equations in all degrees on all fields, including the closed
two-form. Only the stated initial values are asserted local.

Specifically, put
$$
       G=(1-\lambda F^2\phi)^{-1},\qquad A=\sqrt G\,F X,\qquad
       F=Z_0 Z_1 .
$$
All products use total signs and formal scalar coefficients.
Using $\Theta$ and the ordered trace of the
[quadratic identity](ward_pair.md), the entire extra initial
action on these inputs is
$$
 \boxed{\displaystyle
 C_0=\frac{i}{48\pi^3}\int_{\mathbb P^3}\Theta\wedge
           \operatorname{Tr}_{\rm ad}\big(
           \operatorname{ad} A\wedge\partial\operatorname{ad} A\big).} \tag{1}
$$
The divisor four is included. This fixes every scalar
polarization and gives zero on more than two open slots at
length zero. Terms with two open slots need not vanish.
All assertions are coefficientwise on polarized cochains, with no
equations of motion imposed.

## The diagrams needed

Write $S_L,B_L$ for the two leading interactions in the forward
construction. Define $C_L$ in our sector by the connected
degree-zero graphs on the same initial vertices and (1),
with lines $P_{0,L}$. The following list is exhaustive.

1. One open cycle of gauge cubics, with gauge trees attached.
2. A tree with two disks joined by one closed line and all
   other vertices gauge cubics on open trees.
3. One insertion of (1) with an open tree on either or both sides,
   including the insertion alone.

All vertices retain their scalar series. To prove the list,
count the number $b$ of open components after deleting closed
lines and sphere vertices. If their total loop number is $i$
and contracting them gives loop number $j$, then with $v_0$
insertions of (1) the degree is
$$
                    b-2+i+2j+v_0 .
$$
Indeed the closed edge count equals the sphere count plus
$b-1+j$ and the total loop count is $i+j$. For $b\ge1$
degree zero forces a tree of components. With a single component
there can be no sphere, since it would require a leaf sphere
despite valence three. With two components they must be the
leaves and there is again no trivalent sphere. With no open
components a degree-zero graph would be a one-loop sphere graph,
necessarily with external two-forms. This proves the list.
A leading tree $B_L$ without two-form inputs is likewise pure
gauge with scalar weights. With just one external two-form
it has exactly one disk and no sphere by the same leaf count.

Every expression exists from zero to infinite length, by the
[rooted estimates](forward.md#proof) and the
[open loop bounds](polygons_uv.md). In particular (1) is the
actual limit of $C_L$. The tree estimates apply also to (1)
since the coefficients after expansion in regular fields are
smooth across both divisors. All three families transport between
positive lengths by the pair exponential. For a direct proof
start slightly above zero, compose there by splitting the
interval on each line and take the limits. Every cycle with
a smooth line is a tree paired with that line. A distributional
vertex can be tested against the smooth line by a rapidly
convergent Fourier expansion on finitely many charts.
The estimates give convergence of such contractions uniformly
on bounded smooth inputs. In degree zero a vertex already of
degree zero can acquire only tree attachments. An open vertex
added across a closed edge would cost a positive degree, and a
branch of sphere vertices would give external closed two-forms.
Consequently restriction loses no data required for this
transport.

## A defect transported only by trees

For $L>0$ let $\Delta^o_L$ contract one unordered open pair by
$K_L$, and use the two brackets of the forward construction.
In the gauge and scalar sector the only terms of the
degree-zero defect are
$$
 D_L=Q C_L+\{B_L,C_L\}^o_L+
         \tfrac12\{B_L,B_L\}^c_L+\Delta^o_L B_L .                 \tag{2}
$$
In particular a closed contraction within $S_L$ leaves a
two-form input, as does any bracket with $S_L$. The closed
bracket between the two disks in (2) must be kept.

For $0<a<L\le\infty$, $D_L$ is $D_a$ with all possible
leading gauge trees attached by $P_{a,L}$. This follows from
the pair exponential identity applied to the defect, cancelling
the components disjoint from it. The negative-degree defects
are identically zero, and a zero-degree insertion can only
receive the tree attachments just described. It suffices to show
that $D_a$ tends to zero on bounded smooth tests as $a$ decreases
to zero, since each such attached tree is then uniformly bounded
in every fixed smooth seminorm. At fixed arity all sums are finite.

**Two open slots.** A gauge cubic with one external input
induces multiplication by $\operatorname{ad} A$ on the
circulating regular field after cancelling the open edge and
vertex couplings. This follows directly by dividing the cubic by
the regular Serre pairing, which uses up two factors of $F$.
Consequently the two-slot coefficient of $C_\infty$ is the
[free-closed bubble plus its local correction](ward_pair.md#matching-the-quadratic-gauge-sector)
applied to the two weighted inputs. The substitution commutes
with the restricted differential by the Leibniz rule, since
$\phi$ has even total degree. The brackets and heat pair in
(2) vanish at infinity. There are no one-slot contributions,
by the vanishing trace of a single adjoint action. Transport
does not change the two-slot defect because attaching a
nonempty pure gauge tree increases open arity. Thus the entire
two-slot defect vanishes at every positive length, with every
scalar multiplicity.

**Other slots.** As $a$ decreases to zero the first three terms
of (2) have limits obtained by direct substitution of the
initial vertices and identity heat operators. For the open
bracket, root the $B_a$ tree at its joining slot and apply
$H_a$ to this smooth source before testing $C_a$. This proves
the limit even though $C_a$ is a distribution. For the closed
bracket both sides are smooth sources and there is one extra
derivative. The open bracket at zero is zero since the Lie
variation of $A$ is a constant times $A^2$, and
$\partial\Theta=0$, as in the
[cubic variation](ward_pair.md#cubic-variation-of-the-local-term).
Indeed in the physical field $FX$ the variation is proportional
to $\sqrt G (FX)^2$, and the additional $\sqrt G$ in $A$
gives the square. The closed bracket at zero has four open
slots and two disk currents. After polarization these are
exactly the ordinary scalar-free currents of the weighted
inputs $A$. Derivatives of the common multiplier cancel by
alternation in the [intrinsic disk](../auxiliary/generating.md#inventory-and-intrinsic-leading-vertices).

It remains to evaluate $\Delta^o_a B_a$. This is an open cycle
with one marked heat edge $H_a$, with $P_{0,a}$ on all other
edges. Cutting the marked edge gives precisely an open tree
in $B_a$, with the same weight by unordered pair counting.
The rooted off-cycle trees give smooth inputs on the cycle.
Each nonempty one tends to zero at least linearly in $a$ in
every fixed smooth seminorm, including its attaching edge.
Tadpoles have zero trace. The two-vertex marked loop without
attachments is bounded on arbitrary regular inputs, since at
two open slots it equals $-Q C_a$ by (2). Its attached
versions amount to polarizing that same bilinear form on
rooted inputs, by grouping all label assignments at fixed
branches. Equivalently use the marked estimate below with the
scalar weights absorbed into $A$. Thus all attachments at two
vertices vanish in the limit. By the
[marked estimates](marked_uv.md) the cycles on at least three
vertices are uniformly bounded too, and those with more than
four vertices vanish. It remains to treat only the bare triangle
and box.

## A second test for the triangle

The marked calculation gives zero directly. Here is an
independent argument avoiding the value of the first curvature
correction. It suffices to take $\phi=0$ for the bare triangle:
its three multipliers are just the three $A$'s, so an identity
for all physical inputs gives it with the full scalar weights.

First the three-slot defect is **independent** of positive
length, by transport and the vanishing of all smaller defects.
At infinity it is $Q C_\infty$ so is free-closed. By the
preceding limits the marked triangle alone gives this defect
as $a$ goes to zero.

Only a local expression on three ordinary scalar-bundle forms
of total antiholomorphic degree two with exactly two holomorphic
derivatives can survive. To see this it suffices to use the
order bounds of the marked calculation. Scaling relative distances
by $\sqrt a$ costs $a^{-2}$ on a triangle. Two contractions
and a scalar mark have zero exterior supertrace because the
unused third direction contributes opposite signs. Non-scalar
corrections gain $a$ in centred frames. Phase averaging then
requires at least two holomorphic Taylor factors to compensate
the total form degree, supplying the other $a$. Higher Taylor
terms vanish. These estimates also suffice by taking any
convergent subsequence of the bounded coefficients of the
finite list of jets. The distributional limit is already
unique by transport. The coefficient tensors are unitary
invariants, since the heat kernels act on the regular bundle
and each multiplier uses only $A$. To test free closure use
arbitrary forms supported off the divisors, where division by
$F$ is smooth.

In a unitary frame take three holomorphic covectors
$k_1+k_2+k_3=0$ and antiholomorphic covectors
$l_1+l_2+l_3=0$. The order-two symbol means replacing the
holomorphic derivatives on each input by its own $k_i$ in the
integrated expression. At highest order free closure says that
the alternating sum of insertions $l_i\wedge$ in that symbol
is zero, with the shifted differential signs. Indeed test with
three compactly supported plane waves of opposite total
momentum and take the top power of their common frequency.
The amplitudes can have arbitrary product on a small ball.
Complexification allows $k$ and $l$ to vary independently
because the polynomial identity holds for all real frequencies.

On ordinary slot degrees $(0,0,2)$ unitary invariance and
antisymmetry of the last form force contraction against
$k_1\wedge k_2$, up to a scalar. For example invariance under
diagonal phases matches the two different derivative indices to
the two form indices, and permutation of axes fixes the relative
sign. The colour tensor is alternating, since transposing the
three adjoint matrices reverses their trace with a minus sign.
Interchange of the first two inputs therefore leaves this symbol
unchanged, whereas shifted symmetry requires a minus sign.
Hence it is zero. Test closure on $(0,0,1)$ with $l_2=0$.
Only the first insertion can now contribute, and $l_1$ is
arbitrary, so the symbol also vanishes on $(1,0,1)$. Permutations
give all cases. This proves vanishing of the functional:
eliminate derivatives of the third input by integration by
parts. The invariant tensors are parallel, all derivatives
can be written as covariant derivatives in centred coordinates,
and pure holomorphic derivatives commute on the bundles at
issue. Equivalently a remaining term of order less than two
is forbidden by the central unitary phase.

## The four slots and the full action

For four open slots the leading flat heat calculation acts on
the same weighted inputs $A$ as the two disks. In a centred
unitary frame the two-vertex closed bracket uses just the
holomorphic derivative, with the same orientation as in the
[edge prescription](README.md#both-edges-and-their-homotopy).
The volume cancels pointwise between a vector and its
representing two-form. Thus no derivative of a chart density
is needed on the closed edge. The marked open box is exactly
the flat contact, including the sign and symmetry factor as
checked by [direct exterior multiplication](../../../../notes/reviews/2026-12-14-box-heat.md).
The flat cancellation for $\rho=1/(16\pi^3)$ consequently
holds here as a polynomial in the local jets. It needs no
integration by parts on the heat kernels. Equality off the
divisors extends to the full space by smoothness in the regular
fields. This proves $D_L=0$ for all positive lengths and at
infinity.

For clarity, completing the construction on the unrestricted
fields requires an additional step. At infinity the restricted
$C_\infty$ is closed for the Dolbeault differential. Simply
using this same formula on unrestricted fields can fail, since
the differential of $\phi$ acquires an extra term there.
Every monomial of $C_\infty$ contains an open slot. On the
regular open complex use the continuous homotopy
$h\int_0^\infty H_t\,dt$ without the coupling or colour factors.
Its graded commutator with the Dolbeault differential is one
by the [open gap](README.md#both-edges-and-their-homotopy).
On multilinear cochains use the dual homotopy with the input
signs of the cochain differential, averaged over the open
slots. To be explicit, on a homogeneous cochain of degree $p$
the dual differential is $-(-1)^p$ times precomposition with
the input differential and the dual homotopy is $(-1)^p$
times precomposition with the input homotopy. Their
anticommutator is the identity, since the cross terms on
different inputs cancel. Denote the resulting primitive of
$C_\infty$ by $R$. Extend $R$ ignoring the external two-form
and set the unrestricted degree-zero datum to $Q R$ for the
**full** free differential. This cochain restricts to
$C_\infty$, is free-closed, and is continuous coefficientwise
including the extra derivative of the two-form.

Use this datum together with $S_\infty,B_\infty$ and zero
higher data in the [inverse transport](forward.md#one-positive-length-solution-with-both-initial-values).
Every added vertex has at least two inputs. Tree counting bounds
their number at fixed degree as in the quadratic construction,
and the other vertices have at least three inputs. Thus this
is a well-defined full positive-length solution. Transport in
the stated sector is invertible by the two pair exponentials
and depends only on the restricted degree-zero datum and
the given leading trees. Consequently it recovers the forward
$C_L$, including its local limit (1). No locality is deduced
for the extension on external two-forms or for higher degrees.

## From a marked supertrace to an action coefficient

For the following formula write the defect with auxiliary factors
on the left and total field variation starting with $+\bar D$.
This is the **negative of the coefficient defect** whose odd
pair matrix is minus the inverse exterior pairing. This overall
sign reverses the free differential, both brackets and every
mark simultaneously, leaving (2) equal to zero in either convention.
See the [coefficient conversion](../../../../notes/reviews/2026-12-14-box-heat.md#coefficient-defect-and-the-convention-with-auxiliary-factors-on-the-left).
In particular the marked pair here has the positive inverse
exterior matrix. Use the slot
convention of the [exterior calculation](../../../../notes/reviews/2026-12-14-box-heat.md).
Take total odd multiplication operators with **the sign of
the linearized field variation**. For a marked cycle with $m$
vertices, in the order of the [marked trace](marked_uv.md),
the coefficient on equal total inputs is
$$
     \frac{(-1)^m}{2}
     \operatorname{Str}(M_1 P\,M_2 P\cdots P\,M_m H_L).
$$
For different inputs polarize the equal-input expression.
The factor is $m/(2m)$ by distinguishing the heat edge on
the ordinary unoriented cycle. At two vertices the same rule
marks one of the two lines in the double edge. The following
verification applies also to a first-order operator on regular
coefficients with integration by parts in its Hessian.

Order the flags at vertex $i$ as external, incoming, outgoing
with ordinary exterior degrees $p_i,y_i,x_i$ and auxiliary
coefficients written after each exterior factor. For every
nonzero term
$$
 y_i=3-p_i-x_i,\qquad x_m=p_1+x_1,\qquad
 x_{i-1}=p_i+x_i-1\quad(2\le i\le m).
$$
In the remaining sign calculation work modulo two, set
$a_i=1+p_i$ and note $\sum a_i=1$. The Wick exponent relative
to the unsigned composition of the exterior operators is
$$
\begin{aligned}
 v={}&1+m+(1+y_1)\sum_{i>1}a_i\\
    &+\sum_i\big[a_i(y_i+x_i)+(1+y_i)x_i+y_i x_i\big]\\
    &+\sum_{i<m}x_i+\sum_{i>1}(1+x_{i-1})a_i .
\end{aligned}
$$
Indeed the first sign moves the odd marked pair past the
external coefficients. The next $m$ signs express the Hessian
in multiplication order. In the gauge case the colour
contraction in the vertex pairs the incoming flag with
minus the adjoint action on the outgoing flag. More generally
the first variation of the quadratic term is paired in
external, incoming, outgoing order, and moving the odd
external multiplier to act on the outgoing flag gives this
same minus with the exterior exchange recorded below.
The incoming first flag crosses all later external coefficients.
The middle line moves auxiliary coefficients at each vertex
to the right, then puts the incoming exterior factor after
the outgoing one for the Serre pairing. In the last line
the ordinary pair matrix at tail degree $x_i$ is $(-1)^{x_i}$
times the line operator composed with the exterior inverse
pairing. Its outgoing coefficient crosses the next external
coefficient. These are all the crossings, since every
ordinary contraction is even.

In the unshifted supertrace the corresponding exponent is
$w=x_m+\sum_{i<j}a_i a_j$. This is the trace sign followed
by moving all external coefficients left across the earlier
multipliers and ordinary lines. The individual crossing
$a_i p_i$ vanishes. To compare, the middle line of $v$ is
$1+\sum x_i$. Use $1+y_1=x_m$ and write
$x_{i-1}=x_m+\sum_{j\ge i}a_j$ for $i>1$. This gives
$v=m+x_m+\sum_{1<i<j}a_i a_j=m+w$ because
$a_1\sum_{j>1}a_j=0$. Thus the parity does not depend on
the circulating degree.

The [exact replay](gauge_ward.py) tests this comparison on
all degree paths up to eight vertices. It also checks all
four-multiplier scalar distributions through 24 labels,
the component count through 24 vertices and the full
triangle symbol calculation. There the dimension drops
from $21\binom92=756$ to $63,12,1,0$ in turn under the
free identity, diagonal phases, axis permutations and
shifted input symmetry with the alternating trace. Undoing
the shift in the middle slot puts the free identity in
ordinary exterior form. It kills wedges of the six
independent relative covectors with every covector on
three copies of the antiholomorphic space. The
[exact ranks](gauge_ward.json) use integer row reduction.
