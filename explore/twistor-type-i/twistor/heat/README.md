# Global twistor propagation and the positive-length master equation

We construct an inversion-invariant open and closed heat prescription
on the twistor space of the [local calculation](../README.md).
The choice at fibre infinity is the quadratic-form closure of
compactly supported smooth fields in the restricted Fubini–Study
metric. This realizes the compactification boundary condition.
At every strictly positive length the kernels, all contractions
of smooth extendable inputs and the master-equation transport are
global. There are nonzero cubic-vertex exchange amplitudes on both
propagating species, with infinitely many distinct decay rates.

For example, for the [ordered tree tests](modes.md) on $[a,b]$ with
$0<a<b\le\infty$, the first open and closed values are
$$
 \frac{\pi^3}{1081080\,\lambda}
     \big(e^{-40a}-e^{-40b}\big),\qquad
 \frac{e^{-96a}-e^{-96b}}{1537624704000}.
$$
An exponential at infinity means zero. These include the colour
pairings and the calibrated edge coefficients.

We specify a solution by its **large-length** interaction. The
construction controls the master equation and compatibility of scales
for positive lengths. It does not identify the shrinking-length limit
with the two prescribed flat contact operations. We give an exact
metric variation formula, a comparison on a flat patch and explicit
curvature effects below.

The [forward construction](forward.md) additionally imposes the
actual local sphere and disk data at zero, including all scalar
labels. Its [combined boundary condition](forward.md#one-positive-length-solution-with-both-initial-values)
gives a single family at all loop orders for positive length.

The [character expansion](spectrum.md) evaluates both heat lines.
The [open polygons](polygons.md) give explicit nonzero loop
coefficients and a [quadratic color check](../../../../notes/reviews/2026-12-14-bubble.md).

The [radial propagator](radial.md) gives a [two-cutoff limit](radial_uv.md).
The [quadratic Ward identity](ward_pair.md) then determines a
choice of data at infinity with a local limit in that sector.

For [all gauge and scalar inputs](gauge_ward.md), the complete
topology degree-zero action has a local initial value. Its proof
uses the [edge cancellation](edges_uv.md), the [loop estimates](polygons_uv.md)
and [cycles with one heat mark](marked_uv.md). The positive-length
action can be chosen to have this limit in addition to both
negative-degree limits.

The [one two-form extension](one_eta.md) supplies a second
local term that cancels the [marked disk](marked_disk.md)
together with the mixed variation of the quadratic term.
It allows arbitrary scalar multiplicity and open arity.

With more than one two-form, the [open heat marks](all_disks.md)
include a double line with two disks and a mixed box.

For [all coefficients with open inputs](mixed_ward.md) one
may add the corrected sphere in degree minus one and a
holomorphic disk in degree zero. Together with the curvature
terms these give local initial values up to degree zero for
arbitrarily many external two-forms in that sector.

For pure closed inputs the [quadratic correction](closed_pair.md)
joins the two propagating species. The [longer sphere loops](closed_uv.md)
include a [triangle](sphere_triangle.md) that combines with the
open one in the [cubic primitive](cubic_primitive.md). There is
a [finite formula](cubic_checks.md) for the geometric part.

The [second sphere](closed_ward.md) completes the local initial
values through degree zero on **every** input. Thirteen coefficients
in the holomorphic cubic cancel the entire remaining four-vector
defect. This uses the single-chart first correction pulled back
to the other chart and works with moving scalars at both divisors.

[Nonlinear interpolation](symmetric.md) restores inversion
symmetry while retaining these local limits. At degree one
the first [cycle with both types of propagator](mixed_pair.md)
has a nonzero ordered two-point contact and a regular local
primitive. The [corrected sphere](closed_next.md),
[open insertion](open_next.md), [two-loop estimate](theta_uv.md)
and [six-site integral](theta6.md) supply the remaining loop
terms. In the single-chart convention the [pure cubic](third_sphere.md)
and [mixed equation](mixed_next.md) now give a
[full regular solution through degree one](degree_one.md), with
arbitrary external scalar fields. The independent
[four-label check](../../../../notes/reviews/2026-12-14-degree-one.md)
also tests the five-label constraint.

The [all-degree forward construction](all_orders.md) now gives
regular local data at every topology degree with the same
compactification and fixed reference. The [shell estimate](all_uv.md)
controls all partial collisions and gives an effective rule for
each mark. The [five-vector identity](higher_sphere.md)
closes the holomorphic equation at every remaining degree.
See the [independent analytic checks](../../../../notes/reviews/2026-12-14-forward-all.md)
and [second polynomial test](../../../../notes/reviews/2026-12-14-higher-sphere.md).

## Space, charges and domain

Let
$$
 \bar Y=\mathbb P^3,\quad
 Y=\bar Y\setminus\{Z_0=Z_1=0\},\quad
 F=Z_0 Z_1\in H^0(\bar Y,\mathcal O(2)).
$$
Projection to the first two homogeneous coordinates realizes
$Y$ as the total space of $\mathcal O(1)\oplus\mathcal O(1)$
over $\mathbb P^1$. The two divisors are $Z_1=0$ and $Z_0=0$
in $Y$. On $Z_0\ne0$ use coordinates
$w=(z,x,y)=(Z_1,Z_2,Z_3)/Z_0$. The other chart uses
$(-Z_0,Z_2,Z_3)/Z_1$, so the inversion arises from the
unitary determinant-one matrix sending $(Z_0,Z_1)$ to $(Z_1,-Z_0)$
and fixing $Z_2,Z_3$. The volume in the local calculation is the
restriction of
$$
 \Omega=\frac{\iota_{\sum_i Z_i\partial_{Z_i}}
           (dZ_0\wedge dZ_1\wedge dZ_2\wedge dZ_3)}{F^2}.
$$
Write $K=\mathcal O(-4)$ for the canonical bundle and
$E=\mathcal O(-2)$ for its chosen square root. With Dolbeault
forms of all degrees understood, the regular open field is a
section $X$ of $E$ tensored with the gauge algebra. The physical
gauge field $F X$ vanishes at both divisors. Choose the sign of
the second frame of $E$ so $F$ has the respective coefficients
$z,z'$. Then $X'=-z^2X$, preserving the gauge field.
The regular closed field $\eta$ is a two-form, with
$\eta=\iota_u dw$ for $dw=dz\wedge dx\wedge dy$ in the first
chart. Its primary condition is $\partial\eta=0$.
The physical vector has coordinate $z^2u$ and so vanishes to
order two. The scalar belongs to $K$, transforming by
$\phi'=z^4\phi$, with differential induced by
$\partial:\Omega^2\to K$. Here $\Omega^p$ as a bundle denotes
holomorphic $p$-forms. The scalar has no line. No metric dividing
by $F$ occurs in the kinetic operations.

On $\bar Y$ use the Hermitian matrix and real volume
$$
 s=1+\sum_i|w^i|^2,\qquad
 g_{i\bar j}=\partial_i\partial_{\bar j}\log s,\qquad
 d\mu=\det(g)\,d^6w_E=s^{-4}d^6w_E .
$$
Give $E$ the square-root canonical metric, of squared local frame
norm $s^2$. Thus $E^{\otimes2}=K$ is isometric, the open pairing
is Serre integration against the metric on the Lie algebra and
one-forms pair with two-forms by the analogous integral.
All these choices preserve the unitary inversion.

Use $\bar D=\bar\partial$ on the Dolbeault factors and let
$h=2\bar D^\dagger$, $\Delta=\bar D h+h\bar D$ on the indicated
bundle. Forms here are written as holomorphic bundle coefficients
tensored with antiholomorphic exterior factors. The holomorphic
exterior derivative acts on coefficients with its holomorphic
wedge only. Thus it commutes with $\bar D$ in this notation.
The differential on a shifted two-term complex includes the usual
totalization sign. The quadratic form of $\Delta$ on compact test
sections of $Y$ has closure equal to the form on $\bar Y$.
Indeed on $\bar Y$ its form norm after adding the squared $L^2$
norm is equivalent to the first Sobolev norm by ellipticity.
The missing line has real codimension four. Cut off a smooth
section on the tube of radius $\epsilon$, with cutoff one outside
the tube of radius $2\epsilon$ and gradient bounded by $C/\epsilon$.
The squared norm cost is at most $C'(\epsilon^4+\epsilon^2)$.
By density this proves equality of the form domains under the
measure-zero identification of $L^2$ spaces. It proves the assertion
for the Friedrichs extension without requiring a complete metric
on $Y$. The primary constraint is imposed by restricting the
resulting heat operation to the closed subspace, as justified next.

## Both edges and their homotopy

Set $H_t=\exp(-t\Delta)$. We use the usual compact elliptic
spectral theorem and Hodge decomposition. The smoothing kernels
on $\bar Y$ restrict to $Y$ with the same composition law.
Every derivative of either kernel is bounded for $t$ in a compact
positive interval. In particular the outputs are regular at both
divisors. In the open sector $H_t$ preserves $E$ and the physical
field is recovered **after** propagation by $F$. In the ordinary
form sector the Kähler relations give
$$
 \partial h=h\partial,\qquad \partial\Delta=\Delta\partial
$$
in the tensor convention above. For instance in holomorphic normal
coordinates the commutator in the first equation uses the purely
holomorphic curvature of the induced connections, which vanishes,
and the metric is parallel. Thus $H_t$ preserves $\partial$-closed
two-forms, and all closed lines below take values in the exact
ones. This also gives preservation for distributionally closed
$L^2$ inputs on $Y$. Indeed a cutoff as above in the weak test
against a smooth form on $\bar Y$ gives an error bounded by the
$L^2$ input norm times the vanishing cutoff-gradient norm.

For a covariant gauge source paired by the trace metric use the
first column below, and for a one-form source use the second.
Here $H_t$ acts on the **source** bundle.
$$
\begin{array}{c|cc}
 &\text{open}&\text{closed}\\ \hline
 K_t & \lambda\kappa^{-1}H_t & \rho\,\partial H_t\\[2pt]
 P_{a,b} & \lambda\kappa^{-1}\displaystyle\int_a^b hH_t\,dt
          & \rho\,\partial\displaystyle\int_a^b hH_t\,dt
\end{array}                                                            \tag{1}
$$
We use $\rho=1/(16\pi^3)$ and the [tail-to-head derivative](../../../physics/anomalies/ks-exchange/README.md#derivatives-signs-and-calibration).
Specifically a tail covector $\alpha$ gives the outgoing form
$\partial\alpha$ at zero length, so with momentum $k$ the head
covector $\beta$ gives $\det(\alpha,\beta,k)$.
The trace and antiholomorphic tensor factors are kept in edge order.

These are cyclic kernels. In Serre integration the transpose of
$\bar D$ at input degree $q$ has sign $(-1)^{q+1}$. That of
$h$ has sign $(-1)^q$. To see the latter write
$h=-2g^{i\bar j}\iota_{\bar j}\nabla_i$, move the derivative
by parts and move the contraction using the vanishing of an
antiholomorphic exterior product of degree four. The pairings
are parallel. The two signs give a self-transpose $\Delta$ on
the dual bundles. Also $\partial$ on a one-form is symmetric
against another one-form by parts. These are the exchange rules
before shifting the odd fields, hence give the ordered graded
contractions with the same parity as the flat ones.

With $Q$ the free differential, the kernel identities are
$$
 QK_t=0,\qquad QP_{a,b}=K_a-K_b,\qquad
 P_{a,b}+P_{b,c}=P_{a,c}.                                               \tag{2}
$$
On a source-to-output map $Q$ here means the graded differential
on the map. On the Dolbeault part use
$\bar D hH_t+hH_t\bar D=-\partial_t H_t$ and commute the leading
$\partial$ through. The additional scalar differential on the
closed edge vanishes at either end by $\partial^2=0$. These
identities therefore apply both with the scalar complex and on
the primary fields alone.

At infinite time the open kernel vanishes since
$H^q(\mathbb P^3,\mathcal O(-2))=0$ for all $q$. This follows
also from the usual coordinate-cover calculation. A Laurent
monomial of total degree $-2$ has a nonempty proper set of
negative exponents. Its alternating Čech complex on intersections
containing that set is contractible by any remaining index.
Ordinary harmonic $(p,q)$ forms are zero unless $p=q$ and are
spanned there by the corresponding power of the Kähler form,
by the one-cell-in-each-even-dimension calculation and Hodge
decomposition. They are killed by $\partial$. In particular
the possible harmonic $(2,2)$ field is a residual mode, with
no covariance assigned to it by the closed line. On its
orthogonal complement every $\partial$-closed two-form is
$\partial$-exact by Kähler Hodge decomposition. The heat edge
has limit zero also on the closed side. The positive spectrum
on each compact bundle has a gap above zero, so the integrals
through $b=\infty$ in (1) converge in every smooth kernel norm
for fixed $a>0$. For example insert fixed small positive times
on both sides of the remaining heat factor and use exponential
operator-norm decay on the orthogonal complement. The harmonic
part is killed by $h$ as well.


## A finite-scale solution and what it fixes

Take $S$ to be the scalar-free integrated interaction given by
the [global primary densities](../README.md#a-single-regular-density),
with their regular representatives before restriction to transverse
inputs. One may also retain just the three leading cubics.
Each holomorphic finite-order density extends over $\bar Y$.
Indeed it is a section of a finite tensor bundle of dual
holomorphic jets with values in $K$. In a local trivialization
each coefficient extends across the missing complex codimension
two by Hartogs, and uniqueness preserves the transition identities.
Holomorphic derivatives on the antiholomorphic factors introduce
no additional transition terms. At the leading level the three
regular factors are $F,F^2,F^2$ in the coordinate notation of
the local calculation. Thus extension is compatible with the
imposed divisor conditions. We use smooth extendable test fields
for evaluating interactions. This space contains all compactly
supported smooth tests on $Y$. The $L^2$ construction above
does not assert that arbitrary $L^2$ fields can be multiplied.

The integrated functional satisfies $QS=0$. The Dolbeault term
is a total derivative and the extra differential differentiates
a scalar slot, of which there are none. This does **not** assert
the local quantum equation for that representative off shell.
Write $\partial_P$ for the second-order contraction of a polynomial
with the smooth propagator, with one contribution per unordered
pair of slots, and $\Delta_t^{\rm BV}$ for the odd contraction
with $K_t$. Use the induced dual differential on functions, so
$[Q,\partial_P]=\partial_{QP}$. Smooth constant contractions
graded commute. By (2) we have
$$
 (Q+\hbar\Delta_b^{\rm BV})\,e^{\hbar\partial_{P_{a,b}}}
    =e^{\hbar\partial_{P_{a,b}}}(Q+\hbar\Delta_a^{\rm BV}).
                                                                         \tag{3}
$$
This is an equality on polynomial cochains, including the local
kernels and their contractions. A direct verification is to
differentiate each slot. The terms not touching the chosen pair
cancel in the commutator, and the two remaining terms give
the differential of the pair kernel. All integrations by parts
take place on $\bar Y$. Distinct pairs give the same product of
kernels in either order with the external permutation signs.
There are no products of diagonal distributions from these pair
operations, since the propagators being inserted are smooth.

With a formal variable $u$ counting vertices and $\hbar$ counting
loops define
$$
 \boxed{\displaystyle
 e^{I_a/\hbar}=e^{-\hbar\partial_{P_{a,\infty}}}e^{u S/\hbar}.}            \tag{4}
$$
This is a specific choice of large-length data. The minus sign
evolves **backwards** from infinity. At bounded vertex count,
external arity and string order every coefficient is finite.
Indeed one differentiates finitely many cubic slots with finite
jet order. The finitely many contractions are integrals of
smooth tensors over products of the compact space. Multiple
coefficients in the string series on a vertex cause no infinite
sum because their exponents are bounded below by $-1$. Taking
the formal logarithm keeps connected graphs by factorization
over connected components. A connected graph with $v$ vertices
and $e$ contractions in $I_a$ has power $\hbar^{e-v+1}$, hence
no negative loop order. One can also suppress $u$ at fixed
arity and loop number since $3v=2e+\text{arity}$.

Since $\Delta_\infty^{\rm BV}=0$, equation (3) and invertibility
of the exponential of contraction prove
$$
 (Q+\hbar\Delta_a^{\rm BV}) e^{I_a/\hbar}=0,\qquad
 e^{\hbar\partial_{P_{a,b}}} e^{I_a/\hbar}=e^{I_b/\hbar}
       \qquad(0<a<b).
$$
This is an interacting solution of the positive-length quantum
master equation and the composition equation for the specified
global heat gauge. In particular the [two exchange families](modes.md)
occur as contractions of its leading vertices, with the backward
sign from (4). The existence of this solution uses the boundary
condition at infinity in **heat time** in addition to the choice
at spatial infinity. It does not prove that another prescription
with specified ultraviolet data has the same large-length
interaction. In particular no small-length locality or
renormalized effective theory is inferred from (4).

## Metric variation and comparison with a flat patch

Keep the Serre pairing fixed. For a smooth path of Kähler metrics
on $\bar Y$ give $E$ the corresponding square-root canonical
metric. Use a dot for the parameter derivative and write
$$
 Z_t=\int_0^t H_{t-u}\dot h H_u\,du .
$$
In this paragraph suppress the constant line factor and also
the left $\partial$ on the closed side. Then at finite positive
endpoints
$$
 \dot H_t=-[\bar D,Z_t],\qquad
 \dot P_{a,b}= Z_b-Z_a+
       \left[\bar D,\int_a^b h Z_t\,dt\right].                           \tag{5}
$$
All brackets here are graded. The first identity follows from
$\dot\Delta=[\bar D,\dot h]$ and Duhamel's formula. For example
differentiate the heat equation on smooth data and use zero
initial variation. Equivalently first difference two semigroups
by integrating the time derivative of their product at complementary
times. One may differentiate at fixed positive time in smooth
kernel norms. On the two halves of the integral one heat factor
has time at least $t/2$ and can absorb the finite differential
orders by integration by parts. The other is bounded on each
fixed Sobolev space by the compact elliptic estimates, locally
uniformly on the path. For the second identity use
$\partial_t Z_t=\dot h H_t-\Delta Z_t$ and
$h[\bar D,Z_t]=\Delta Z_t-[\bar D,h Z_t]$.
Restoring the line factors preserves the formula, including the
extra differential by the same $\partial^2$ argument. Hence
positive-scale metric changes have an explicit endpoint term
and a free differential term. Dropping the endpoint term in a
graph with a heat mark would change the comparison.

For instance choose the origin in the chart above. Interpolate
the Fubini–Study potential to
$$
 \log s+\chi(w/\eta)\big(|w|^2-\log s\big)
$$
with a fixed smooth real cutoff one on the unit ball and zero
outside radius two. Its difference in complex Hessians is bounded
by $C\eta^2$ by the order-four zero of the parenthesis. For small
$\eta$ this is a path of positive global Kähler metrics, flat at
the endpoint on $|w|<\eta$. The same construction is possible
at any point in an adapted chart. On a smaller ball the endpoint
kernels have the flat small-time expansion to every order. For a
direct proof multiply the Euclidean kernel in the output variable
by a cutoff supported in the flat ball and equal to one around
the two test points. Its heat equation error lies on the annulus
and all derivatives there are bounded by $C_N t^N$ for each
$N$, by separation from the input and the Gaussian. Propagating
the error from zero by the global heat semigroup proves the same
bound on the difference by Sobolev estimates. The bounds apply
also after applying $h$ and $\partial$. They compare the short
part of the propagator. Integrating from a fixed positive time
adds a smooth kernel.

In the flat unit frames $\Delta=-2\sum\partial_i\partial_{\bar i}$.
The scalar heat density against real volume is
$(2\pi t)^{-3}\exp(-|w|^2/(2t))$. In the repository convention
$dw\wedge d^3\bar w=8\,d^6w_E$ this has the extra kernel factor
$1/8$. The factor two in $h$ is the one in the
[ordered Gaussian calculation](../../../six-d-Q3/README.md).
The flat endpoints of such patch comparisons cannot be identified
as the same kernel across inversion. For example, in the first
chart take the open section $s^{-2}$. The Fubini–Study operator
has eigenvalue 12 on it. At the origin the flat operator also
gives 12, but the two second powers give respectively 144 and
288. Indeed $s^{-2}=1-2|w|^2+3|w|^4+\cdots$ and
$\sum_i\partial_i\partial_{\bar i}|w|^{2k}=k(k+2)|w|^{2k-2}$.
Thus the coefficient of $t^2$ in the difference of the two heat
outputs at the origin is $-72$. This curvature dependence coexists
with (5). It poses no contradiction to the
[flat overlap obstruction](../auxiliary/README.md). For the
[forward solution](all_orders.md) the [two flat values](flat_values.md)
solve their respective contact equations at all degrees. Their
off-shell jump is an evaluation of the connection polynomial.
Already on the disk its scalar-free part can be nonzero. This
comparison keeps the positive-length kernels curved.
