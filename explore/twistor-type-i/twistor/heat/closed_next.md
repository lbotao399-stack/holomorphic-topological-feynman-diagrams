# One corrected sphere on a loop and the next local primitives

Use the [regular complex](README.md) with unrestricted fields,
the defining trace for the orthogonal algebra in dimension eight,
and the [total-field signs](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient).
Work first on the complement of the two divisors in the first
chart, with
$$
  z=Z_1/Z_0,\quad q=\partial\log z,\quad
  G=(1-\lambda F^2\phi)^{-1},\quad e^T=z^2G,\quad
  \iota_V\Omega=\eta,\quad U=GV,\quad \iota_u\,dy=\eta .
$$
Here $dy$ is the affine volume, $\Omega=z^{-2}dy$, $F=Z_0Z_1$,
and $U=e^T u$. Only derivatives of $T$ and powers of its
exponential are used. Keep the asymmetric first-chart sphere $R$
and the [pure closed solution through degree zero](closed_ward.md).
We give a compatible first-chart choice for the open data and
a procedure for computing regular local initial values at
topology degree one on zero, one, two or three two-form inputs,
no external open inputs, and **every** scalar multiplicity.
The four-input equation requires an additional holomorphic check.
The short-time analysis for the closed loops with one $R$ is
independent of the open calculations.

## Affine disk choice

In the [mixed solution](mixed_ward.md) take the single-chart
choice at the end of that note. Replace the holomorphic
two-form $\beta_U$ there by
$$
  -\tfrac12\partial(\partial_i T)\wedge\partial U^i
  -\tfrac12 q\wedge\partial(D_U-f_U),\qquad
      D_U=\operatorname{div}_{dy}U,\quad f_U=q(U).                  \tag{1}
$$
Keep its coefficient $+\lambda N/4$ on the integral against
the second weighted gauge field and the derivative of the
first, $N=1/(8\pi^3)$. Keep **both** terms of the
[geometric disk and pair](one_eta.md#formula-and-conventions).
In particular the contribution of the geometric disk in
these ordered two-form units is exactly
$$
 \tfrac12\alpha\wedge\partial(\operatorname{div}_\Omega U+\alpha(U)),
 \qquad \alpha=q-2p,\quad p=\partial\log(1+|y|^2).
$$
This uses the two equal trace placements, the adjoint multiplier
six and the exterior conversion in
[(6) of the mixed calculation](mixed_ward.md).
At $p=0$ it cancels the second term of (1) since
$\operatorname{div}_\Omega U=D_U-2f_U$. This statement holds
after any pure holomorphic differentiations, using
$\partial_i p_j=-p_i p_j$.
The pair with no vector has one fixed antiholomorphic form,
so its marked cycle with four more vector inserts has five
sites and vanishes in the local limit.

To check the change even away from $p=0$, the difference
**removed** from the single-chart disk, in the same units, is
$$
 E_U=\tfrac12(q\wedge\partial D_U-\partial T\wedge\partial f_U)
     =\tfrac12(\mathcal L_U+\delta_T b_U)(q\wedge\partial T),
 \qquad b_U=D_U-U(T).
$$
Here $\delta_T b_U$ means the derivation varying $T$ by $b_U$.
Indeed the two derivatives of $U(T)$ cancel, and
$\mathcal L_U q=\partial f_U$. The resulting operators on
two-forms represent the vector field bracket. For the scalar
coefficient this follows by adding to the commutator of the
two Lie derivatives the scalar variations, which commute with
the Lie derivatives on differential operators with the vector
arguments fixed. The commutator of the two scalar variations
on $T$ is $-H(b_U)+U(b_H)=b_{[U,H]}$. Therefore the
alternation minus the bracket insertion in the
[mixed variation](mixed_ward.md) is zero. Equivalently,
the incremental changes (5) and (7) there cancel at $p=0$.
The adjustment is holomorphic and acts on one vector, so
does not change the one-vector Dolbeault equation. The
terms with three gauges cancel by the trace and Leibniz rule
with the closed holomorphic two-form, exactly as for the
original disk. The change has no effect on the pure equation
at degree zero. This proves the lower identities for all
moving scalars.

Use the pullback of (1) in the other charts. The differentiated
Jacobian terms of the first summand transform by the
[affine calculation](../auxiliary/representative.md#derivation).
For the second, in another projective frame $q$ is a difference
of logarithmic derivatives of homogeneous linear functions.
The affine divergence $D_U$ differs from the ordinary frame
divergence by the logarithmic derivative of the Jacobian
determinant applied to $U$. Thus $D_U$ and $f_U$ vanish on
both divisors, as $U$ vanishes twice. Their first derivatives
are regular. The two weighted gauges supply a double zero on
each divisor, absorbing all remaining poles. These statements
for integrated operators, or their Euler derivatives, extend
over the missing line by the same regular jet argument as in
[the compactified construction](README.md).

## One corrected sphere on a cycle

A sphere vertex on a cycle has one external vector argument,
possibly itself provided by a tree. Take out the line factors
$\rho=N/2$, moving them to the receiving vertices, and keep
the holomorphic and antiholomorphic bundle factors separate.
Between vertices use the one-form kernels $H_L$ and
$h\int_A^B H_t\,dt$ of [the ordinary sphere loop](closed_uv.md).
The leading operation in the **linearized field variation**
is $-\lambda\iota_U\partial$. At the one corrected sphere
take a one-form $\beta$, set $\iota_y dy=\partial\beta$
and put $Y=e^T y$. Here $y$ with a vector index denotes
the curl, distinct from the affine coordinate argument. The
operator acts on the outgoing flag and is tested against the
incoming flag, in the order external, incoming, outgoing. Use the ordered multiplication
$$
  \boxed{\displaystyle
    -\frac{\lambda^2N}{8}\left[
       U(k_Y)\,Y(b)\,k_U-Y(k_U)\,U(b)\,k_Y
    \right],\qquad b=-k_U-k_Y+\partial T .}                         \tag{2}
$$
The $k$'s are coefficient derivatives on the specified whole
factors, hence commute with one another. Keep the exterior
order $U,Y$ even when writing the contraction with $Y$ first.
To see the signs, take the ordered inputs $U,Z,Y$, where
$Z=e^T z_{\rm in}$ is the test. For the leading vertex the
determinant in this order equals that in the order $Y,U,Z$,
giving $\iota_U\partial\beta$ on the test. For the corrected
vertex take the ordered interaction
$+\lambda^2e^{-T}\operatorname{Tr}(M_U[M_Z,M_Y])/4$.
Moving its derivative off $Z$ gives
$b$ and cancels the two opposite exponentials, as for the
[corrected tree](closed_ward.md#tree-and-loop-calculation).
The Hessian in this order has coefficient $+\lambda^2/4$. Its negative
times $\rho$ gives (2), in the same order as the negative
of the leading Hessian. Thus for an $m$-site marked cycle
use $(-1)^m/2$ times the ordered alternating trace with the
mark last, summing over the $m$ possible locations of (2).
Polarize the equal-input formula. This is the differentiated
version of the [ordered cycle rule](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient):
replace the sphere by $S+\epsilon R$, then keep the linear
coefficient in the even variable $\epsilon$.
The rule is tensorial also where $T$ is singular, by taking
the Hessian of the original regular action.

In a smooth frame each operation is therefore a finite sum
of exterior multiplications with bundle indices, followed by
holomorphic coefficient derivatives of order at least one on
the incoming line. In (2) one such derivative comes from
$\partial\beta$, and at most two more can land on its
coefficient. In particular the one-site marked and unmarked
traces vanish. In centred coordinates the diagonal kernel
with any positive number of purely holomorphic derivatives
has nonzero central phase, also for the homotopy which
already has phase of weight $-1$.

### The two-site issue

Here are details of the gain needed specifically at two sites.
They also give a local coefficient prescription. Use affine
coordinates centred on the first point, and the heat expansion
and derivative estimates of
[the ordinary closed loop](closed_uv.md#parametrix-bounds).
Count one exterior pair for one exterior multiplication and
one contraction on the antiholomorphic algebra. Holomorphic
bundle matrices are uncounted. The leading heat kernel has no
pair and a leading homotopy has one bare contraction. At
relative order two there is at most one additional pair, and
at relative order four at most two. Odd relative orders vanish
by the central half-turn. To verify the order-four assertion,
the parallel transport on exterior powers is obtained from
the transport on covectors. The connection starts in degree
one, so a segment integral costs two orders per generator.
The potential in (2) of the closed loop calculation has at
most one pair and a time costs two. In the heat recurrence
a pair of derivatives costs at most two Taylor orders, paid
by the same time. A connection term replacing one such
derivative gains two orders relative to it, paying for its
generator. This proves the count also for the quadratic jet
of the first heat coefficient and the constant jet of the
second. Scalar corrections and holomorphic matrices can only
use up orders. The action of $h$ in these coordinates uses
an ordinary contraction and a holomorphic covariant derivative.
Its connection on antiholomorphic covector coefficients is
zero by the Kähler condition.

In the unmarked pair the leading two contractions are parallel.
A nonzero alternating trace on the three-dimensional exterior
algebra needs three multiplications and three contractions,
since a normally ordered monomial with a missing direction
has zero alternating trace. The only remaining candidate at
relative order two has one additional pair. It vanishes too.
Indeed every term of the homotopy carrying that pair contains
the interior multiplication in the direction
$\bar z-\bar w$, after normal ordering and discarding terms
with fewer pairs. For the derivative on the Gaussian this is
immediate. For the derivative on quadratic exterior transport,
the linear connection integrated on the segment contains one
factor of the antiholomorphic difference, since the connection
on antiholomorphic forms is of type $(0,1)$. After the
holomorphic derivative in $h$ the top exterior term has type
one multiplication and two contractions, linear in that
difference. It is unitary invariant. Pairing indices forces
one contraction against the difference and the other against
the multiplication index. Equivalently the only such top
term up to scale is
$\sum_j\varepsilon_j\iota_j\iota_{\bar z-\bar w}$.
The constant potential term has no derivative on its
coefficient at this order. Further holomorphic derivatives
preserve the common contraction direction. In the product
of the two homotopies it occurs twice, killing the top term.
Any commutator using a contraction on a multiplication would
lower the count below three. This proves the relative gain
**four**, uniformly on the two independent intervals.

For the marked pair the two inserts have total antiholomorphic
degree one. There is just one ordinary contraction. Thus at
least two additional pairs are required and all terms of
relative order below four vanish. At relative order four
there can be no loss of a pair in commuting the generators
past one another. In particular only the combined exterior
wedge of the external inputs is used.

### Derivative bounds and the resulting coefficient

For clarity, after the expansion by vertex derivatives let
$s$ count the holomorphic derivatives still on the line
kernels, excluding the one intrinsic to each $h$. For a
cluster of radius $r$ choose a longest edge. The phase gain
on the averaged smooth test is $r^{m+s}$ for the unmarked
cycle. As in [the transfer estimate](polygons_uv.md#proper-subclusters-and-the-summable-estimate),
route derivatives to the longest edge, using simultaneous
derivatives on shorter edges. Each costs at most $C/r$.
The remaining path singularities are bounded by inverse
fifth powers of the edge distances, integrable on the
independent differences of the path. For the two-site
estimate both distances already equal the cluster size and
no transfer is needed. The relative-order expansion above
is uniform with the derivative bounds, since differentiation
of a Gaussian produces a polynomial in distance over square
root of time and the two endpoints are separated on the
shell. For three sites the three flat contractions have
dependent directions, unchanged by pure holomorphic
differentiation. Thus the bounds for $m\ge2$ on a dyadic shell are
$$
   C r^{\,2m-6+4\mathbf1_{m=2}+2\mathbf1_{m=3}} .
$$
They are summable. The estimates on proper subclusters and
distributional limits with one smooth line are those of the
same transfer proof. This proves continuous extension of the
unmarked cycle for all independent intervals up to the ends
zero and infinity, with value zero if any interval collapses.

For a marked cycle scale the cluster by $\epsilon=\sqrt L$.
The phase requires order $m-1+s$ in the smooth coefficients.
After paying the derivative costs the preliminary bound is
$C\epsilon^{2m-8}$. With $m-1$ homotopies at least $4-m$
additional exterior pairs are needed if $m\le4$. They cost
at least $8-2m$ powers of $\epsilon$. This includes the
two-site estimate above. Relative order $8-2m$ has exactly
enough pairs, hence the exterior inputs enter only by their
combined wedge. At that order only the pure holomorphic
Taylor term of degree $m-1+s$ can contribute. The integration
with scaled ordinary times down to zero is justified by the
[closed transfer estimate](closed_uv.md#extension-across-coincidences).
In detail, put the transfers toward the mark, before taking
the lower time bound to zero. The finite Gaussian expansions
through relative order four and their remainders use the same
path majorant with an extra polynomial in the scaled cluster
coordinates. In the recurrence the time powers on ordinary
edges are bounded by the corresponding powers of $L$.
Differences of the two endpoints of an edge divided by square
root of its time are absorbed into the Gaussian after slightly
decreasing its decay coefficient. Simultaneous derivatives on
the path preserve these difference factors. Derivatives on the
mark have scaled time one. When transfer differentiates an
averaged Taylor remainder it loses at most the number of
derivatives applied, as in the shell proof. These bounds
persist in any finite number of smooth seminorms of a
rooted output by moving the centre by the unitary group.
All nonempty shrinking tree branches therefore give zero
on a surviving cycle, and all cycles above four sites give
zero locally.

Here is an explicit coefficient prescription also at two
sites. Use a unitary centre and a positive lower bound
$\delta$ on the scaled ordinary times in $[\delta,1]$.
Use (2) at the distinguished vertex, and the ordinary
operators elsewhere. Set the first position to zero **after**
the coefficient differentiation. Use the
[heat recurrence](marked_uv.md#the-heat-mark-near-a-point)
with the [one-form potential](closed_uv.md#parametrix-bounds).
Take the relative term of order $8-2m$ in the kernels,
including the density and the $h$ operations, and the
Taylor coefficient just specified in each derivative
placement. Equivalently one needs the leading transport
through degree $8-2m$, the next coefficient through degree
$6-2m$ and the second through degree $4-2m$, omitting
negative orders. Squared distances in the Gaussian use
two higher Taylor orders. All of these jets are evaluated
before the indicated rescaling and line differentiations.
Use the trace sign and divisor following (2). Integrate
the centered Gaussians exactly as in the
[ordinary triangle prescription](closed_uv.md#triangle-coefficient-and-exterior-structure),
then take the limit $\delta\downarrow0$. This produces
the ordinary limit of the grouped expression, so constant
terms at that end suffice. In particular at two sites only
powers of the single time and of one plus that time occur.
The preceding proof supplies both the cancellation and
the domination needed for this prescription.

## The pure equation at degree one

Write $W_L$ for the full degree-zero part, with pure part
$C_L$. Use the previously fixed $S_L,B_L,R_L$ at negative
degrees. For pure degree-one data let $Z_L$ denote their
forward contribution **including** the connected graphs
of degree one made from lower vertices. The defect with
no open flags at this degree is
$$
 \boxed{\displaystyle
 D_L=QZ_L+\{S_L,Z_L\}^c_L+\{R_L,C_L\}^c_L
             +\Delta_L^c R_L+\Delta_L^o W_L .}                       \tag{3}
$$
There is no contribution from a bracket removing two open
flags. A leading open vertex has at least two, and in a
bracket each end must supply at least one. The same holds
for mixed degree-zero data by the vertex list and absence
of invariant gauge linear forms. A closed bracket at zero
open arity must have pure ends. Thus unknown degree-one
mixed data cannot enter (3).

Here are the graphs needed for (3), using the
[connected count](closed_ward.md#regularity-and-transport).
A new pure insertion adds three to that count relative
to a leading sphere vertex.

* With no open vertices a tree has one new insertion, one
  degree-zero insertion and one $R$, or three copies of $R$.
  A loop has just one $R$. All allow leading sphere trees.
* A component of open lines without external gauge flags has
  at least one loop. The degree therefore allows just one
  open component and a tree after collapsing it. At one
  open loop there is either a single mixed degree-zero
  vertex on the loop or an $R$ on the attached sphere
  trees. At two open loops there are just leading vertices.
  Counting excess valence gives exactly two trivalent gauge
  sites in this last case. The others are disks after
  pruning trees.

Use [the open cycle calculation](open_next.md) and
[the two-loop estimates](theta_uv.md) for these two open
possibilities. In the two-loop case with no open test, a
cycle of a dumbbell has just one gauge matrix and scalar
colour operators otherwise. Its adjoint trace is zero.
With one marked edge, the theta graph has all assignments
of the mark, including coincident ends of a short path.
In the single open cycle both the pair with no vector
and the disk with a vector can occupy the corrected site.
There is no omission of the former at one or two external
vectors. At zero vectors its isolated one-site contribution
vanishes by the derivative phase, and the marked theta
would require negative external antiholomorphic degree.
The degree-one action at zero vectors may have an unmarked
two-loop contribution at positive length. Choose its
**initial** local value to be zero. The zero-vector
defect vanishes since no local mark survives there.

At the lower endpoint, pure brackets have the ordinary
local substitutions, because one may keep a rooted tree
at the smooth end and every shrinking unmarked loop has
zero limit. A differentiated smooth end still converges
in every required seminorm. Every nonempty attached branch
of a surviving marked graph gives zero. Thus the local
marks for $m$ vectors, $1\le m\le3$, consist of

1. one corrected sphere on the $m$-site closed loop,
2. one corrected vector disk on an $m$-site open loop or
   the pair with no vector on an $(m+1)$-site open loop,
3. the two-open-loop theta with $m$ disks and two gauge cubics.

For the one-site entries use the zero values above.
These instructions use the actual contractions in (3):
for the open one-loop terms differentiate the
[ordered supertrace](gauge_ward.md#from-a-marked-supertrace-to-an-action-coefficient)
with respect to the corrected interaction with coefficient
$+1$, just as for (2). For the theta term use the ordinary
pair exponential on the labelled vertices and take
$\Delta^o_L$ of the degree-zero two-open-flag sum. Equivalently,
apply the ordinary unmarked pair operator $m+2$ times
with divisor $(m+2)!$, and the single marked pair once,
retaining the connected theta terms. For identical vertex
types also divide by the factorials of the vertex counts.
This is an ordered prescription with the positive inverse
exterior mark in the total-field convention. It does not
require assigning the same sign to different placements
of a heat mark by hand.

### The local homotopy

Fix the scalar multiplicity and proceed in order $m=1,2,3$.
Before inserting the new $m$-vector value, compute the
local limit of (3) with all preceding values in place.
In particular include the scalar substitution and leading
bracket on the preceding value. The term $\{R,C\}^c$
begins at three vectors, with the pure quadratic insertion.
The degree-one defect is transported at this order by
leading trees only, since the lower defects vanish.
An open attachment cannot end with zero open flags, and
a sphere attachment increases the vector count.
Consequently the current $m$-vector defect is independent
of $L$ once the lower ones are zero. At infinity it equals
the same coefficient of $QZ_\infty$, since both heat pairs
vanish. Thus $Q^2=0$ and the increase of vector count by
the scalar substitution imply Dolbeault closure of the
local expression. The same argument at zero vectors
justifies the initialization. No assumption of a local
solution at larger arities is used.

Anchor one vector by moving all holomorphic derivatives
off it, polarizing the other fields. Put all fixed forms
first, before $dy$ and the combined exterior product of
the inputs. In any affine projective frame set
$$
 p_i=\partial_i\log(1+|y|^2),\qquad
 (p_0)_i=\partial_i\log Z_0,\qquad
 \psi_i=\bar\partial p_i .
$$
Here $Z_0$ is the coefficient of the linear form in the
frame. The fixed part before $dy$ is a $(0,k)$-form
$B(p,\psi)$ with $k=4-m$, polynomial in $p$, alternating
in the $\psi_i$, with other coefficients holomorphic off
the divisors. Verification of this description is given
below. As in the [fixed test argument](cubic_primitive.md#the-source-to-be-integrated),
closure is now coefficientwise. The undifferentiated
vector can be varied freely and the remaining pure jets
prescribed independently. At $k=3$ closure is automatic.
The polynomial identity holds on complexifying the coordinates
since the three $\psi_i$ are a basis and $p$ ranges over
an open set. In exterior polynomial notation this says
$\sum_i\psi_i\,\partial B/\partial p_i=0$.

Use the following replacement, leaving the fixed $dy$
and all subsequent slots in place:
$$
 \boxed{\displaystyle
 B\longmapsto
 \int_0^1 s^{k-1}
       \sum_i (p_i-(p_0)_i)\,
       (\iota_i B)(p_0+s(p-p_0),\psi)\,ds .}                         \tag{4}
$$
Here $\iota_i\psi_j=\delta_{ij}$ and the contraction
is an odd left derivation on the $\psi$ factors alone.
A term of polynomial degree $j$ in $p-p_0$ has divisor
$j+k$. This is finite coefficient arithmetic. Use the
same polarized factorials and if necessary symmetrize
over choices of anchor. The exterior differential of
(4) equals $B$ by contracting with the radial vector
field in $p-p_0$, whose Lie derivative counts the sum
of polynomial and exterior degrees. Applying the free
field differential to the resulting integrated action
gives **minus** the coefficient differential: subtract
the total derivative with the fixed forms at the left.
Hence the **positive** replacement (4) cancels (3).
Transport gives zero in this sector at every length.
The segment commutes with holomorphic changes of anchored
jet coordinates since $p,p_0$ transform by the same affine
law and the $\psi_i$ by its linear part.

### Tensor weights and regularity

Here is a direct check of the coefficient and pole assertions.
Count holomorphic derivatives, including logarithmic connection
covectors, with weight one. The $\psi_i$ each have weight zero.
Use $e^T$ as the coefficient of a section of the inverse
canonical bundle, so on changing affine coordinates it acquires
the holomorphic Jacobian determinant. In a general homogeneous
frame its coefficient is $F^2G$. The factors $U$ are ordinary
vectors. For each local $m$-vector source the list is
$$
  e^T,\quad m\text{ copies of }U,\quad
  2m+2\text{ holomorphic derivatives},\qquad
  4-m\text{ fixed }\psi\text{ factors}.                               \tag{5}
$$
Derivatives may be distributed on whole factors. Derivatives of
a nonzero power of $e^T$ can equivalently be written using the
same power and derivatives of $T$.

For a closed cycle the net extra $e^T$ comes from $Y$ in
(2), with the other exponential pair cancelled. The total
derivative number is $m-1$ from the phase before charging
line derivatives, plus $m$ ordinary sphere derivatives,
plus three from (2) relative to the leading vertex.
The transfers by parts conserve this total.

In regular open frames the two cubic coefficients of a theta
supply the two factors $F\sqrt G$, hence $e^T$. Its $m+2$
ordinary edges give $m+2$ Taylor derivatives before charging
line derivatives. Each of the $m$ disks adds one, including
the divergence option. For the single open cycle the
corrected vector disk has four derivatives from (1) or
the geometric term with one vector, counting derivatives on
all factors. The ordinary edges and other disks give $m-1$
each. For the pair without a vector, the two derivatives
from $\alpha$ and the differentiated gauge argument are
supplemented by $m$ ordinary edges and $m$ disk derivatives.
Each corrected site again supplies two factors $F\sqrt G$.
The fixed $\omega$ in that pair already supplies one $\psi$.
In all cases total exterior degree on the moving inputs is
$m-1$, by the counts for the respective marks, including
the fixed form just mentioned.

For the remaining bracket at three vectors the quadratic
insertion has four derivatives and one $\psi$ factor by
its [explicit formula](closed_pair.md#a-joint-local-primitive).
The first corrected sphere adds three derivatives and
the bracket adds one, giving eight. The corrected density
has factor $e^{-T}$, while both varied slots contribute one
$e^T$, giving the factor in (5). The same count propagates
from the preceding primitive. Replacement (4) adds one to
the holomorphic weight and removes one $\psi$. Varying by
the scalar substitution and leading bracket adds a vector
and a derivative by
$$
   dT=\lambda(D_U-U(T)),\qquad
   dU=-\lambda U^j\partial_jU ,
$$
including $d(e^T)=e^T dT$. Thus (5) follows by induction.

We spell out why the tensor expression has no hidden
antiholomorphic coefficient dependence. At the unitary centre
all kernel coefficients after integration are equivariant
tensors. The moving exterior slots enter by their combined
wedge, as proved for the individual graph types above.
After conversion of the density to the fixed holomorphic
volume followed by the exterior product, a fixed
antiholomorphic covector is obtained from the metric in the
form $\psi_i=\sum_j g_{i\bar j}d\bar y_j$. In particular
contractions with the moving wedge do not require arbitrary
inverse metric entries in these coefficients. Indeed on a
wedge of $l$ antiholomorphic covectors multiplying its
$l$ inverse metric factors by $\det g$ gives the complementary
minor of order $3-l$. Equivalently, first put the entire
moving wedge in exterior order and expand the complementary
covector in the frame $\psi_i$. At a unitary point these
fixed factors have one lower holomorphic index for purposes
of contraction. The resulting tensors are formed from
pairings and determinants: invariance under the unitary
group implies invariance under its complexified Lie algebra,
and after converting the determinant factors to alternating
triples the invariant maps on tensor powers are spanned by
permutations. The lists here have exactly
$$
                    (2m+2)+(4-m)=m+6
$$
covariant holomorphic entries, paired with $m$ vectors and
**two** determinants. One determinant makes the density,
the other compensates the frame weight of $e^T$.
The same count holds after (4).

In another affine frame the pure derivatives in centred
coordinates acquire the connection $-\delta_i^k p_j-
\delta_j^k p_i$ and the corresponding line bundle
connections. Pure holomorphic derivatives of this connection
are again polynomial in $p$. Derivatives of the logarithmic
linear coordinate functions have the same rule. This can also
be checked by changing the projective chart directly. The
logarithmic derivative of its denominator is a covector,
each extra Jacobian derivative adds such a factor or its
derivative, and the undifferentiated Jacobians cancel by
the tensor weights. The scalar $T$ acquires the logarithm
of the Jacobian determinant, used only through derivatives.
Moving derivatives off the anchor preserves the count by the
[three derivative identities](cubic_primitive.md#the-source-to-be-integrated),
in particular $\partial_j\psi_i=-p_j\psi_i-p_i\psi_j$.
This proves the polynomial form required in (4).

In a frame near either component of $F=0$ each one of the
$m+1$ factors $e^T,U,\ldots,U$ supplies a double zero.
Each derivative landing on a defining power or its logarithm,
and each pole of $p_0$ from (4), costs at most one zero **and**
puts the corresponding normal covector in the tensor.
Inside each determinant at most one copy of a given normal
can occur. Thus at most $m+2$ zeros on either divisor are
spent, leaving at least $m$ there before any subsequent
Euler variation. This works simultaneously at the intersection
using its two independent normal coordinates. In particular
one must retain the extra $e^T$ from the closed Hessian or
from the open insertions when using this estimate. All
equalities of the smooth Euler derivatives extend across the
divisors. There is no integration of a logarithm itself.
Each new primitive and all its pure holomorphic derivatives
vanish on setting $p=p_0$, since the ideal of the three
differences is closed under these derivatives. This vanishing
is for the geometric part only and permits adding an extra
holomorphic three-vector coefficient.

Finally, take the computed pure coefficients through three
vectors at infinity and set the other degree-one coefficients
to zero there. They are free closed through the stated range.
To obtain a full positive-length solution by
[the inverse construction](forward.md#one-positive-length-solution-with-both-initial-values),
one must also solve the four-vector component at infinity
or choose the remaining boundary data compatibly with its
scalar differential. The results above give the forward
identities and the local initial values through three vectors
independently of that last step. A new unary insertion causes
no infinite sums in fixed arity and degree: it costs three
relative to a leading sphere in the connected count, and
all bivalent insertions are bounded there as well.


## Local arithmetic checks

The [replay](closed_next.py) uses the unrestricted
[mixed jets](mixed_ward.py) to verify the adjusted disk
identity and the cancellation with the curved box one
coefficient at a time. It expands the ordered corrected
Hessian in three unrestricted vector and three covector
variables. All 120 terms of the trace with incoming test
and outgoing curl give the negative of the reversed-slot
trace used for the tree. It also checks the polynomial
homotopy identity on all 782 monomials up to the respective
degree bounds in the three cases of (4).
These [checks](closed_next.json) concern local arithmetic.
The limiting assertions use the analytic estimates above.

~~~sh
python3 -B closed_next.py | cmp - closed_next.json
~~~
