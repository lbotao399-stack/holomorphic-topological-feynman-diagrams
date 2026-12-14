# Mixed degree one through the holomorphic equation

We work in the [regular heat theory](README.md) with the
[single-chart negative data](mixed_ward.md#a-version-adapted-to-a-single-affine-chart),
the [second sphere](closed_ward.md), the
[adjusted open disk](closed_next.md#affine-disk-choice) and
the [pure degree-one construction](third_sphere.md).
This note gives the analytic limits, lower geometric
primitives and a consistency identity for the full problem
with external gauge flags. The remaining holomorphic
calculation is in [the degree-one equation](degree_one.md).

Let $a$ be the number of open slots, $b$ the number of closed
two-form slots, and $d=a+b$. Scalar labels do not enter $d$.
Every formula retains their arbitrary multiplicities. With
one open slot all coefficients vanish by gauge invariance,
since there is no invariant linear form on the gauge algebra.
Here we consider $a\ge2$.

* The required positive-length sums through degree one have
  continuous limits with independently varying ordinary
  intervals. The local initial data can be prescribed through
  $d=3$ by a polynomial homotopy in the metric coefficients.
* At $d=4$ the remaining equation is a holomorphic affine
  identity on arbitrary inputs. Its coefficients use the
  two-site trees and the flat marked cycles with four sites,
  together with the [six-site open theta](theta6.md).
  The fixed forms from all lower homotopies disappear. No
  singular diagonal product needs to be chosen.
* The four-slot source is closed under the leading field
  differential. Above four slots there is no new local source.

## Degree and transport

Use $S_L$ for the leading spheres, $B_L$ for the other leading
trees, $R_L$ for trees with one corrected sphere, and $W_L$
for the full degree-zero contribution. Write $Z_L$ for the
forward degree-one sum. Include a trial degree-one insertion
of valence two or three, or set it to zero on as yet unspecified
slots. The pure insertion also satisfies this valence bound
by [the unary cancellation](open_next.md#extra-cancellation-with-zero-or-one-two-form).
Use the pair operators and the common
[total-field convention](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient).
The degree-one defect is
$$
 \begin{aligned}
 D_L={}&Q Z_L+\{S_L,Z_L\}^c_L+\{B_L,Z_L\}^o_L\\
       &+\{B_L+R_L,W_L\}^c_L+\tfrac12\{W_L,W_L\}^o_L\\
       &+\Delta_L^c(B_L+R_L)+\Delta_L^o W_L .                        \tag{1}
 \end{aligned}
$$
Indeed a closed pair adds two and an open pair adds one.
$S_L,R_L$ have no open flags. The pure part of (1) uses
only the data of the pure calculation, as the open bracket
removes just one flag on each side.

For a mixed graph let $c$ count open components after
deleting closed edges and purely closed vertices, $i$ the
sum of the open loop numbers, and $j$ the loop number after
shrinking each open component. Count corrected spheres by $r$,
degree-zero vertices by $w_o,w_c$ and degree-one vertices by
$z_o,z_c$, where the subscripts distinguish vertices with
and without gauge flags. Then
$$
                   c+i+2j+r+w_o+2w_c+2z_o+3z_c=3 .                    \tag{2}
$$
Indeed the number of open edges is the number of vertices
having gauge flags minus $c$ plus $i$. The number of closed
edges is the number of pure vertices plus $c-1+j$.
In particular (2) bounds all bivalent vertices and all loops,
and fixed valence then bounds the trivalent vertices. Scalar
coefficients are extracted at fixed scalar count.

Here is the complete analytic list, before allowing an
individual heat pair in place of an ordinary propagator.

1. If $i=j=0$ use the [rooted tree estimates](forward.md#proof).
2. If $i=1,j=0$, one has either $c=2$ with all leading
   vertices, or $c=1$ with one corrected sphere or one
   degree-zero open vertex. The cycle is open. A corrected
   sphere is on a tree. A corrected open vertex, if on
   the cycle, is exactly one of the
   [two first-order operators](open_next.md#the-operator-at-the-distinguished-site).
   Thus the existing polygon results apply.
3. If $i=2$, one has $c=1$ and only leading vertices.
   Use the [two-cycle theorem](theta_uv.md), including
   the cases of a bridge or a cycle of length one.
4. If $j=1$, there is one open component, an open tree, and
   only leading vertices. The cycle can consist of spheres
   with an ordinary tree bearing the gauge flags. Otherwise
   it consists of one open and one closed path with two
   switches. These cases use the [closed pair](closed_pair.md),
   [longer sphere loops](closed_uv.md) and
   [mixed cycle calculation](mixed_pair.md).

This also proves extension on arbitrary smooth inputs at
tree attachments. Here is a useful detail for bracket limits.
A coefficient with one slot left open defines a distribution
in that slot, **smooth** with uniform bounds in any requested
finite number of derivatives. To see this, keep all vertex
tensors as smooth coefficients in the regular bundles.
The uniform estimates with all slots tested bound the rooted
distribution in a fixed negative Sobolev norm, by the compact
Sobolev inequalities. Each derivative along an infinitesimal
unitary action on the root can be transferred to all other
inputs and smooth vertex coefficients, since the line kernels
and integrations are equivariant. The same negative norm
therefore bounds arbitrary iterated such derivatives, with
more input seminorms but no additional derivatives on the
root test. The generators span the tangent bundle. Equivalently
apply powers of one plus the elliptic sum of negative squares
of these generators. This yields arbitrarily high Sobolev
bounds, hence smooth convergence whenever the distributions
converge, by compact embedding. In applying this argument
one differentiates already regular vertex coefficients.
Holomorphic coordinate derivative placements transform to
finite sums of the same type. For the special two-site
reductions one can retain the complete switch or first-order
operator, since equivariance transforms it by transforming
its smooth multiplier.

Consequently each bracket in (1) has the ordinary local
limit. This includes joining two degree-zero loops. The
smooth rooted sources converge in arbitrary smooth norms
and the heat pair is uniformly bounded with at most one
derivative of loss. A higher-derivative local vertex costs
only a finite number of additional seminorms. In (1) the
ordinary contributions of nonempty shrinking graphs go
to zero. The same estimates permit cutting intervals at
a positive time and passing to zero in the lower endpoints:
an edge above the cut is smooth and can be tested by a
convergent smooth tensor expansion. Composition therefore
holds at degree one, directly from the positive-cutoff
pair exponential.

## Which marks survive

The last line of (1) amounts to taking the corresponding
graphs and distinguishing one allowed edge, with the
factorials of the exponential. Explicitly use the sum of the
ordinary pair operators on $[0,L]$ in the exponential and
apply the single indicated heat pair, retaining the connected
graphs. This fixes also relative signs between species.
An edge pairing two flags of the same connected graph lies
on a cycle after it is added. A nonempty attached tree of
ordinary lines therefore kills the limit by smooth convergence
and the marked estimates. Every cycle separated from the
other by a bridge in the two-cycle case has zero limit by
the [dumbbell argument](theta_uv.md#graph-and-exterior-conventions).

The possibilities at zero are thus as follows. They have
no attached branches.

* There is one leading mixed cycle with two switches and
  $d$ sites. The two exterior gauge flags at the switches
  need not be on distinct external fields after polarization,
  but the two sites are distinct. Any other open flags
  occur at interior gauge cubics and the vectors at interior
  disks or spheres. A cycle of spheres alone cannot leave
  a gauge flag.
* There is an open cycle with one corrected vertex, at $d$
  sites for $P_1$ or $d+1$ for $P_0$, in the notation of
  [the insertion formula](open_next.md#the-operator-at-the-distinguished-site).
  All other sites are leading disks or gauge cubics.
* There is a [theta](theta_uv.md) of $d+2$ sites. Its two
  branching sites are gauge cubics, with $d$ interior sites
  as in the open cycle. In particular the two branching
  coefficients still carry their scalar multipliers.

For example $c=2,i=1$ leaves a second open component on
a tree, which cannot contribute to this list. A nonempty
branch ending at a derivative insertion has the same zero
limit because the bounds use smoothly converging tests.

For precision, the mixed two-site calculation supplies a
[signed sum](mixed_pair.md#the-signed-heat-marks). Even if
one keeps its individual marks, each has a local limit.
In the analytic proof of the
[corrected sphere estimate](closed_next.md#the-two-site-issue),
use the two bundle multipliers at the switches and the
respective heat parametrices, preceding the closed edge by
its holomorphic derivative as there. The open potential
is scalar, the closed one uses at most one extra exterior
pair. At relative order two each parametrix has at most
one extra exterior multiplication and contraction, and at
order four at most two. In a marked pair the single
ordinary contraction and the one exterior degree of the
two multipliers need **two** more such pairs to give a
nonzero alternating trace. Thus the first possible order
is four. The two-site scaled bound before this gain is
$\epsilon^{-4}$ for $\epsilon=\sqrt L$, by exactly the
path transfer in the corrected sphere proof. Its time
majorant is unchanged by having two different holomorphic
bundles. Hence the limit at relative order four is obtained
by the same homogeneous Taylor rule. For three and four
mixed sites the [longer-cycle proof](mixed_pair.md#longer-cycles)
applies directly. In every nonzero leading term no pair of
exterior generators can be lost in commuting to normal
order, so only the combined wedge of exterior inputs enters.

In all three cases the surviving marks therefore use
antiholomorphic degree $d-1$ on the moving inputs and only
holomorphic coefficient derivatives. For $P_0$ one subtracts
the degree of its fixed antiholomorphic factor. There are no
marks for $d>4$. The bracket terms at zero have at most four
slots as well, by the valences of the initial interactions.

## Weights of the local tensors

In the first chart away from the divisors use the fields
$$
 e^T=z^2G,\quad G=(1-\lambda F^2\phi)^{-1},\quad
 A=e^{T/2}X,\quad U=e^T u ,
$$
where $X$ is the regular open field and $\iota_u dy=\eta$
for the regular two-form in coordinate volume $dy$. In
particular $A$ is an ordinary gauge-valued scalar with its
antiholomorphic factors. On changing the affine volume
$e^T$ transforms as an inverse canonical coefficient.
In the coefficient formulas $T$ outside exponentials is
always differentiated. In an arbitrary homogeneous frame
write $p_i=\partial_i\log(1+|y|^2)$, $\psi_i=\bar\partial p_i$,
and $p_0=\partial\log Z_0$ as in the
[pure construction](closed_next.md#the-local-homotopy).
Use the same convention of counting pure holomorphic
derivatives and logarithmic connection covectors with
weight one and each $\psi_i$ with weight zero.

After the lower slots are solved, the local degree-one
source at $a,b$ is a sum with the following data:
$$
 \begin{array}{c|c}
 \text{factor or degree}&\text{value}\\ \hline
 \text{prefactor}&\lambda^{b+1}e^T\\
 \text{moving weighted slots}&a\text{ copies of }A,\ b\text{ copies of }U\\
 \text{holomorphic weight}&d+b+2\\
 \text{fixed antiholomorphic degree}&4-d .
 \end{array}                                                         \tag{3}
$$
Extra couplings from expanding the scalar series are implicit.
We justify all four rows.

For the theta the two bare trivalent coefficients give
$e^T$ together. The $d+3$ open line factors and $a+2$
gauge cubics give string power $b+1$. The $d+2$ ordinary
lines supply $d+2$ derivatives from the phase, and the $b$
disks give the remaining $b$ by their derivative insertion
or divergence. Interior gauge cubics contribute the marked
adjoint action of $A$.

For the mixed cycle, let $l$ be the number of interior
spheres on the closed path. There are $l+1$ closed lines,
$d-l-1$ open lines, $a-2$ interior gauge cubics and
$b-l$ interior disks. The spheres contribute $\lambda^l$,
so the coupling is $\lambda^{d-l-1-(a-2)+l}=\lambda^{b+1}$.
The two [switches](mixed_pair.md#the-switches) have
coefficients $e^{T/2}\partial A$. The derivative count is
$$
                 (d-1)+(l+1)+(b-l)+2=d+b+2 .
$$
The first summand is the rotation weight before line
differentiation, followed by closed lines, interior disks
and switches.

For the open cycle use the two [corrected operators](open_next.md).
At $P_1$ the coupling is $\lambda^2$, with $b-1$ other
operators $-\lambda j_U$. The new site contributes $e^T$
and four derivatives, giving $(d-1)+(b-1)+4$.
At $P_0$ the coupling is $\lambda$, with $b$ other disks.
Here the two derivatives count $\alpha$ and the gauge
derivative, and the $d+1$ sites give $d$ further derivatives.
Both counts give (3).

For the local sewings the lower initial weights, using
$a',b',d'$ for each vertex separately, are
$$
 \begin{array}{c|c|c|c}
 \text{vertex}&\text{prefactor}&\text{holomorphic weight}
                 &\text{fixed antiholomorphic degree}\\ \hline
 B&\lambda^{b'-1}e^{-T}& b'&0\\
 R&\lambda^2e^{-T}&3&0\\
 W&\lambda^{b'}&d'+b'&3-d'.
 \end{array}
$$
For example the gauge cubic takes out $e^{-T}$ on the
three weighted $A$'s. The order-one derivative on a leading
disk is on the weighted gauge inputs, with derivatives on
their common factor cancelling by alternation. The last row
includes the geometric and the holomorphic terms. An open
sewing removes two $A$ and supplies $\lambda e^T$.
A closed sewing removes two $U$, supplies $e^{2T}$ and has
one coefficient derivative, which may also land on a weight.
This proves (3) for both lower brackets of (1).

Finally a primitive at $d-1$ raises its own source weight by
one and lowers the fixed degree by one. At the local leading
variation, omitting Dolbeault, use the
[weighted field rules](cubic_primitive.md#the-source-to-be-integrated)
and [scalar rule](third_sphere.md#consistency-without-a-comparison-of-regularizations):
$$
 \begin{aligned}
  A&\longmapsto A^2-\lambda U\cdot\partial A,\\
  U&\longmapsto-\lambda U\cdot\partial U,\\
  T&\longmapsto\lambda(\operatorname{div}_{dy}U-U(T)).
 \end{aligned}                                                       \tag{4}
$$
These are precisely the scalar substitution and the two
leading brackets acting on $Z$. The new slot is either
a gauge factor with no extra derivative, or a vector with
one derivative and one power of $\lambda$. This verifies
(3) inductively.

In the density, move the fixed $(0,4-d)$ coefficient form
to the left before $dy$ and the combined moving exterior
product. It is polynomial in $p,\psi$ with holomorphic
coefficients off the divisors. In detail, the moving wedge
of degree $d-1$ is converted to its complementary metric
minor by the determinant of the measure, exactly as in the
[pure tensor argument](closed_next.md#tensor-weights-and-regularity).
The $P_0$ site already carries one of the fixed factors.
All operations are on coefficients with holomorphic
derivatives. The centred kernel averages are equivariant
under the unitary frame change. After replacing the
remaining fixed antiholomorphic directions by their
$\psi_i$ basis and expressing determinant weights as
alternating triples, the complexified invariance leaves
only the permutation contractions. In (3) there are
$$
                        (d+b+2)+(4-d)=b+6
$$
lower holomorphic indices and $b$ vector directions. The
six other entries contract with two alternating triples,
one for $dy$ and one for $e^T$. This also proves the count
in a noncentred frame. Pure holomorphic derivatives of the
metric connection are polynomial in $p$ and transforming
the site coefficients in affine charts only adds derivatives
of their holomorphic frame matrices. Moving derivatives off
an anchor preserves the count, since
$\partial_i\psi_j=-p_i\psi_j-p_j\psi_i$,
$\partial_i p_j=-p_i p_j$ and
$\partial_i(p_0)_j=-(p_0)_i(p_0)_j$.

## The lower geometric choices

Take first $d=2$, then $d=3$. In each case omit the new
local vertex at that arity, retaining all preceding choices.
The degree-one defect is transported by leading trees alone
since the lower-degree defects vanish. Precisely, apply
the [heat-pair transport](forward.md#transport) at positive
endpoints to the interaction exponential, insert one defect,
and cancel disconnected components. At degree one every
additional vertex must connect at zero net cost, requiring
one closed edge for each leading sphere and an open edge
for each leading open vertex. The added vertices form
trees and each attachment increases $d$. Composition
and the lower-end limits proved above allow the lower
endpoint to tend to zero. Thus when the lower defects
in $d$ vanish, the current defect is independent of length.
At infinity the open and closed heat pairs vanish, so (1)
is $QZ_\infty$ on those slots. Since $Q^2=0$ and the scalar
substitution increases $d$, the current coefficient is
Dolbeault closed at every scalar multiplicity.

Anchor a gauge label by taking all holomorphic derivatives
off it. As in the [pure calculation](closed_next.md#the-local-homotopy),
closure is now coefficientwise and polynomial in $p$.
The test gauge label can be arbitrary on regular patches,
the remaining pure jets are independent, and the $\psi_i$
form a basis. Complexifying the rational dependence on
the point and conjugate point gives the identity for all
$p$ after the holomorphic denominators are cleared.
For the anchored fixed form $H$ of degree $k=4-d$ use
$$
        H\longmapsto
        \int_0^1 t^{k-1}
            \sum_i(p_i-(p_0)_i)(\iota_i H)
                        (p_0+t(p-p_0),\psi)\,dt ,                     \tag{5}
$$
where $\iota_i$ contracts the $\psi_i$ basis generator.
The coefficient differential $\sum_i\psi_i\partial_{p_i}$
of (5) equals $H$ by the Euler rule. The free Dolbeault
variation of the integrated replacement gives minus this
differential by integration by parts, so this is the
positive replacement on each coefficient of the defect.
Keep the original polarization divisors, averaging over
anchor choices with their graded signs. The resulting
vertex cancels the defect. The new nonlinear variations
only enter at higher $d$.

Frame changes of the anchored operator are holomorphic
on the pure jets and affine on $p,p_0$ with the same
linear part. This proves the intrinsic meaning of (5).
For regularity, the factor $e^T$, the $a$ copies of $A$
and the $b$ copies of $U$ supply $2+a+2b$ zeros on each
divisor. Every loss of one zero to a derivative, a
logarithmic factor or $p_0$ inserts one corresponding
normal covector. At most $b+2$ fit into the $b$ vector
pairings and two alternating triples. This leaves at
least $a+b=d$ zeros. This local check applies at the
intersection too, separately to the two independent
normals, and to the pure holomorphic cubic of the same
weight if supplied at the next step. The resulting
functionals have smooth Euler derivatives. Pointwise
identities proved on test jets off the divisors therefore
extend. Every geometric vertex (5) and its holomorphic
derivatives vanish on formal evaluation at $p=p_0$.

## The remaining equation and its consistency

Now use (5) through $d=3$ and omit an extra holomorphic
mixed cubic initially. The same transport argument gives
Dolbeault closure at $d=4$. Here the fixed coefficient
has degree zero. Thus, after anchoring, its derivatives
in $p$ vanish identically. It can be computed at $p=p_0$,
which is $p=0$ in the first chart.

More explicitly the following rules give the remaining
source. Evaluate the holomorphic jets with ordinary
coordinate derivatives in that chart and keep the original
exponential pair signs and multiplicities of (1).

1. In the local sewings of $B+R$ with $W$ and of two $W$'s
   keep just their cubic vertices. The pure geometric cubic
   vanishes at the reference. The only effective mixed cubic
   of $W$ is the [adjusted disk](closed_next.md#affine-disk-choice)
   with two-form $-\partial(\partial_iT)\wedge\partial U^i/2$
   in units $\lambda N/4$. This simplification takes place
   **after** adding the geometric term in $B_U$, including
   its derivatives. All variations of the geometric cubic
   (5) also vanish here.
2. Use the two-switch four-site cycle. Take both
   [switch coefficients](mixed_pair.md#the-switches)
   $e^{T/2}\partial A$ with their original slot orders.
   Take both types of heat mark. Only the flat terms are
   needed, including the derivatives of the closed lines.
3. Use the four-site open cycle with one $P_1$ of (1) in
   [the open insertion rule](open_next.md), retaining only
   the adjusted effective two-form above. A cycle with a
   $P_0$ would have five sites.
4. Use the [six-site theta](theta6.md) with two endpoint
   multipliers $e^{T/2}$ and all assignments of the $a$
   ordinary gauge insertions and $b$ disks. Both endpoint
   multipliers must be differentiated in the same fashion
   as the other inserts.

These are finite prescriptions. For either four-site
cycle one may take the usual [box moments](closed_uv.md#unrestricted-four-vector-coefficient).
All holomorphic derivatives on Gaussian lines give
conjugate differences, whose moments reduce to products
of their means since the conjugate-conjugate covariance
vanishes. The ordinary antiholomorphic contractions give
the same three-direction determinant. The means are affine
functions of normalized times, regardless of the holomorphic
bundle maps retained at the two switches. Summing over
the four possible heat locations amounts to integrating
the full simplex with the oriented pair tensors. Equivalently
each separate mark uses the region where its own time
fraction is largest. All these polynomial integrals are
finite and rational in the flat normalization. The theta
integrals are given by two determinants and the finite
Dirichlet moments. This comparison uses the flat leading
terms of the heat kernels. It assumes no equality with a
different contact prescription.

There is no free distinguished normal in the four-site
answer: the only logarithmic derivatives left are those
of $e^T$. After the common factor in (3) is removed, the
source is a polynomial in jets of $A,U$ and positive jets
of $T$. This is true also after any required integrations
by parts. All higher local defects are zero by the site
and valence bounds. Applying the square of the free plus
heat-pair operator to the exponential, dividing by the
exponential and using the lower-degree equations therefore
gives the consistency identity
$$
         QD_L+\{S_L,D_L\}^c_L+\{B_L,D_L\}^o_L=0.                       \tag{6}
$$
Indeed one further heat pair on the degree-one defect
would already have higher degree, and the odd defect has
square zero. In (6) take the five-slot component to zero
length. The rooted leading trees converge in smooth norms,
so the local limits proved above suffice even in the
brackets. The five-slot Dolbeault term has zero limit.
Thus the four-slot local source is closed under (4).
The degree-one pure defects have already been set to zero.
There is no input here from the mixed equation at larger
topology degree.

This is an identity for arbitrary formal affine jets of
$A,U,T$. Indeed on the complement of the divisors one may
anchor a gauge leg in the integrated identity, put the scalar
value zero and prescribe its positive jets in increasing
order. The new jet in $T$ at each order has invertible
coefficient $\lambda z^2$ after adjoining $\lambda^{-1}$.
The changes on gauge and vector jets have diagonal entries
$z$ and $z^2$. After factoring out the common exponential,
no value of an undifferentiated $T$ has to be varied.
All differential orders are finite. This proves the
consistency needed by the [holomorphic step](degree_one.md).

Upon adding a regular holomorphic cubic with the cancellation
there, the four-slot defect vanishes at every length by
transport. Higher slots follow inductively since their
local limits vanish. The resulting full degree-one datum
at infinity is free-closed. It can be retained in the
[positive-length inverse solution](forward.md#one-positive-length-solution-with-both-initial-values)
with higher data set to zero at infinity. The degree bound
(2) and its higher-degree counterpart bound every bivalent
insertion, and the propagating slot count then bounds the
remaining vertices at fixed arity. Thus the inverse
solution has the prescribed forward values through degree
one. Nothing in this step prescribes local higher-degree
limits.
