# Short-time limits on the compactification at every loop order

Use the [regular bundles and heat operators](README.md). The
[theta calculation](theta_uv.md) counts exterior generators lost to
curvature on two cycles. We extend the count to arbitrary graphs,
including closed lines. To control partial collisions we vary the
curvature parameter of the **whole** smaller graph obtained by
deleting a single edge. This also allows arbitrarily many
holomorphic derivatives at the ends of the same edge.

## Graph theorem

Take a connected graph on $m$ sites with $e$ edges and
$\ell=e-m+1$ loops. At a site use exterior multiplication of
the antiholomorphic factors, smooth multipliers, bundle contractions
and an arbitrary finite number of pure holomorphic coefficient
derivatives on the flags. The coefficients may be inhomogeneous
forms, including fixed curvature terms. Use regular local
expressions at both divisors. No antiholomorphic contractions at
sites are assumed. Take the signed Serre kernels, with any fixed
ordering, of the following two species.

* Open lines on $E$ use the homotopy $hH_t$ and heat pair $H_t$,
  where $h=2\bar D^\dagger$, $H_t=\exp(-t\Delta)$.
* Closed lines use these operators on $\Omega^1$ followed by the
  calibrated holomorphic derivative. Count that derivative among
  the endpoint derivatives. Scalar fields are multipliers.

The constants in front of the lines and contractions play no role
in the estimates. We use a smooth joint test on the point variables.
In particular this permits arbitrary smooth external slots in the
compactification prescription.

1. With all lines ordinary, integrated against $dt$ on independent
   intervals, the integral extends continuously to both endpoints
   in $[0,\infty]$. An interval of zero length gives zero. At each
   fixed set of positive times one first integrates in space. The
   resulting time integral converges absolutely, also when bounded
   by a finite smooth test seminorm.
2. Replace one line by the heat pair at $L$, all other lines ordinary
   on $[0,L]$. The limit as $L$ decreases to zero exists and is local.
   For a possibly nonzero limit one needs
   $$
                         0\le k=2\ell+2-m\le3 .                         \tag{1}
   $$
   The rule uses $3-k$ antiholomorphic degrees of external factors,
   including the fixed forms. It uses only their combined wedge.
   In a centred affine chart with $d$ extra derivatives on the
   kernels (beyond $h$), take pure holomorphic Taylor degree
   $e-1+d$ of the full test, including the site coefficients
   and density factors, and order $2k$ of the metric expansion
   specified below.
3. The bounds hold for moving tests converging smoothly, and for
   rooted outputs in all smooth seminorms. Thus ordinary intervals
   may be cut and recombined, also in a graph tested against smooth
   other edges. A shrinking ordinary branch attached at a single
   site kills the marked limit. A mark on a bridge gives zero if
   there is any other edge.

The assertion includes mixed graphs, repeated edges, loops of
length one and vertices with arbitrarily large finite jet order.
The analytic limits do not decide the cancellation among the
resulting local terms.

## A uniform parameter

Consider the affine metrics
$$
  g_b=\partial\bar\partial\big(b^{-2}\log(1+b^2|z|^2)\big),
  \qquad \|1\|_{E,b}^2=(1+b^2|z|^2)^2,\qquad |b|\le1 ,
$$
where the first formula denotes the Hermitian matrix. At zero
take the flat limit. For $b\ne0$ these are the pullback under
$z\mapsto bz$ of the compact data with constant metric rescaling.
Use matrices of the operators relative to **coordinate** volume,
in the affine bundle frames. Convert to exterior kernels by
duality of the fixed coordinate wedges, independent of the metric.
Write $H_t^b$ for the corresponding kernel and $h^b$ for the
homotopy differential. Use densities
$$
             G_t^b=t h^b H_t^b,\qquad H_t^b
$$
with logarithmic time measure on ordinary lines only. For $r>0$
and $|br|\le1$,
$$
 \begin{aligned}
 H_{r^2 t}^b(rz,rw)&=r^{-6} H_t^{br}(z,w),\\
 G_{r^2 t}^b(rz,rw)&=r^{-5} G_t^{br}(z,w).                             \tag{2}
 \end{aligned}
$$
Indeed the input and output degrees of the heat operator match
and all constant bundle rescalings cancel. The coordinate volume
costs six powers. The extra differential
$-2g^{i\bar j}\iota_j\nabla_i$ costs one and the time supplies two.
Each additional holomorphic derivative costs one power. Under
simultaneous rotation of all coordinates by $e^{i\theta}$, with
formal exterior generators fixed, the weights of the two kernels
$H,G$ are $0,-1$ respectively. Each holomorphic derivative lowers
the weight by one. This follows from the central unitary action
on the fixed-degree fibre matrices.

On any fixed bounded affine ball the following smooth bounds hold
to arbitrary finite orders in both positions and $b$, for
$0<t\le1$.

* For $t\ge c>0$ both kernels are uniformly bounded.
* For $|z-w|\ge c>0$ both are $O(t^M)$ for every $M$.

For clarity these assertions include the passage through $b=0$.
Use the [heat recurrence](marked_uv.md#the-heat-mark-near-a-point)
and the [closed potential](closed_uv.md#parametrix-bounds) at
$b=1$, evaluated at $bz,bw,b^2t$. The extra factors in (2) when
solving for the kernels at $b$ are $|b|^6,|b|^5$ for $b>0$.
The dependence is even by the half-turn. The squared geodesic
distance divided by $b^2$ is smooth and bounded below by a positive
constant times $|z-w|^2$ near $b=0$. This follows by factoring two
coordinate differences. The Gaussian prefactor and coordinate
volume give a smooth expression at $b=0$ for each positive $t$.
The homotopy can be applied after this scaling. The smooth
remainder can be taken to arbitrary positive order in $b^2 t$
in all the required norms, including time derivatives by the heat
equation and differentiation of the parametrix error. Thus the
finite losses from differentiating in $b$ are harmless. For $b$
bounded away from zero the assertions are compact heat estimates.
This proof also identifies all parameter jets at zero by the
ordinary heat expansion, with no contribution of a remote part
of the compact space.

We will centre at a variable point $x$ of a bounded ball before
estimating the integral. For example, set
$a=(1+b^2|x|^2)^{-1/2}$,
$D=I-b^2a^2xx^*/(1+a)$. The map
$$
              y\longmapsto \frac{ax+Dy}{a(1-b^2x^*y)}
$$
is a holomorphic isometry sending zero to $x$. It is induced in
the scaled chart by the unitary matrix with blocks
$a,-abx^*,abx,D$. On a fixed sufficiently small neighbourhood
of zero, it, its inverse on the image and the bundle frame
changes have bounded derivatives in positions and parameters,
including at $b=0$ where the map is translation. Indeed the
coordinate Jacobian and its inverse are smooth and invertible
there and the $E$ frame uses the square root of the canonical
Jacobian. This centring allows parameter differentiation at fixed
root $x$ **after** the change of integration variables. The change
of exterior basis is common at each vertex and antiholomorphic.
Thus even multiple holomorphic derivatives transform into sums
of pure holomorphic derivatives of no higher order and smooth
coefficients. Any determinant factors in converting the coordinate
densities are common to all antiholomorphic degrees.

## Rank of the curvature terms

Use three independent formal exterior generators $\theta_v$ per
site and the [ordered kernel convention](theta_uv.md#graph-and-exterior-conventions).
Write $V$ for the volume on the three differences
$\theta_v-\theta_u$ along a line. A single infinitesimal exterior
matrix action $\varepsilon_i\iota_j$ on the output replaces at
most one difference by an individual generator. Here
$\varepsilon_i$ wedges with the output generator and $\iota_j$
contracts it. All statements below concern products of **edge**
forms before the external wedge.

Work at fixed positive times and expand at $b=0$. The coefficient
of $b^{2j}$ in a heat pair retains at least $3-j$ difference
generators, meaning a sum of wedges with this property. The
coefficient in an ordinary line retains at least $2-j$ difference
generators **annihilating the common vector of barred site
positions**. Negative lower bounds impose no condition. These
assertions persist under pure holomorphic derivatives.

Here are details for both species. At a mark only $j=0,1,2$
need checking. The leading term is a scalar Gaussian times
$V$ with identity bundle map. Use the heat expansion
$T_0+tT_1+t^2T_2+\cdots$ in the original fixed metric at scaled
arguments, so each power of time costs two powers of $b$.
Parallel transport on antiholomorphic forms in $T_0$ is an
exterior power of a matrix differing from the identity by
$O(b^2)$, hence has at most $j$ replacements through order
$2j$. The potential in the connection Laplacian has at most one
infinitesimal exterior action, by the open scalar six and
[closed formula (2)](closed_uv.md#parametrix-bounds).
Consequently $T_0^{-1}T_1$ has at most **two** actions at all
nearby points and at most one at coincidence. Indeed
$T_0^{-1}\nabla T_0$ has at most one and dividing the recurrence
by $T_0$ transports the coefficients to the same source space.
The first covariant derivative of $T_0$ vanishes on the diagonal,
so there the second derivative has at most one action. Moreover
$T_0^{-1}T_2$ has at most two at coincidence. In the recurrence
differentiate $T_0(T_0^{-1}T_1)$ twice. The cross term vanishes
there, and derivatives in the output point of the divided
coefficient stay in the source subspace with at most two actions.
The potential adds at most one to the diagonal count of one.
This proves the claim on multiplying out, since the scalar
Gaussian and the volume factor never change a generator.

For an ordinary edge only $j=0,1$ matter. Set $s=\bar z-\bar w$
for output $z$, input $w$. The leading contraction $\iota_s V$
is in the second exterior power of the difference hyperplane
annihilating the barred positions. A term at order two with two
difference generators already has one in this hyperplane. This
covers perturbing the metric, the Gaussian, the holomorphic
bundle and its connection, and all scalar prefactors. For a
single exterior action followed by the flat Gaussian contraction
one uses
$$
      \iota_s\varepsilon_i\iota_j V
        =s_i\iota_j V-\varepsilon_i\iota_s\iota_j V .
$$
The last difference generator on the right annihilates the
barred positions. When the holomorphic derivative in $h$ hits
the order-two exterior action itself, the constant heat potential
drops out. The only remaining action is the quadratic part of
exterior parallel transport. With $p=(z+w)/2$ it is
$$
       C=-\sum_{ij}\big((p\cdot s)\delta_{ij}+p_i s_j\big)
                       \varepsilon_i\iota_j .
$$
Indeed the connection on antiholomorphic covectors is of type
$(0,1)$, and its linear Christoffel symbols are
$-(\delta_a^c z_i+\delta_i^c z_a)$ in the two lower indices
$a,i$. Integrate along the segment from $w$ to $z$ at this
order. With $N=\sum_i\varepsilon_i\iota_i$ one gets
$$
        \sum_i\iota_i\partial_{z_i} C
         =-\tfrac12\big(\iota_s N+(3-N)\iota_s\big)=-2\iota_s .
$$
In particular the asserted hyperplane count holds. Further
holomorphic derivatives preserve it, since they do not act on
the barred vector or the exterior basis.

Let $\delta$ be zero for all ordinary edges and one for a single
mark. For $m\ge2$ the space of differences has dimension
$3(m-1)$ and its subspace annihilating the barred positions
has dimension $3(m-1)-1$ at generic positions. For a nonzero
coefficient of order $2j$ the bounds just proved imply
$$
    2e+\delta\le 3(m-1)-(1-\delta)+j,
    \qquad j\ge K=\max(0,2\ell+2-m).                                  \tag{3}
$$
Use the hyperplane only if **all** edges are ordinary. The
identities extend to all positions by continuity. There are no
odd orders. At $m=1$ an ordinary self-loop vanishes with every
holomorphic derivative by the phase at the centre and transport
of jets. A lone heat self-loop needs order at least six by the
difference count. Edgeless graphs are treated separately. Finally
$2e+\delta>3m$ gives zero by exterior degree alone.

## Induction on edges

We state the stronger estimate used in recursion. On a fixed
bounded affine ball let $\mathcal K_b$ be the product of the
edge kernels in (2), with fixed choices of endpoint derivatives.
Use compactly supported joint tests in the ball for all vertices,
or fix one vertex $x$ in the ball and test the others. The norm
$\|\cdot\|_{-q}$ is the supremum on tests bounded by one in all
coordinate derivatives through order $q$. Exterior and bundle
coefficients range over fixed finite-dimensional spaces. In this
section the ordinary times range over $(0,1]$ without a mark and
over $(0,L]$ with one mark at $0<L\le1$. For every integer
$n\ge0$ there exist finite $q,C$ such that
$$
      \int \|\partial_b^n\mathcal K_b\|_{-q}
                        \prod_{\rm ordinary}\frac{dt_i}{t_i}\le C .    \tag{4}
$$
The bound is uniform in $b,x,L$ where applicable. Parameter
derivatives here act on the **combined kernel**, with coordinates
held fixed. There is no claim of absolute spatial integrability
of the separate differentiated scalar factors.

Use induction on $e$, including all endpoint and parameter
derivative orders in the induction hypothesis. An empty product
is immediate. For a disconnected graph, apply the bounds of the
components successively, differentiating a joint test in the
untested variables before applying the previous bound. The sum
of the required derivative orders suffices. Parameter derivatives
split by the product rule and all time integrals factor in the
bounding expression, since $L$ is fixed. Thus the disconnected
case on fewer edges is available after deleting any one edge.

Away from a neighbourhood of complete coincidence choose, by a
finite smooth partition, an edge whose endpoints have separation
at least a fixed constant. Such an edge exists by connectedness.
The same argument works wherever some time is bounded below.
Delete the selected edge into the smooth test. Its seminorms,
including parameter derivatives, are bounded by $C_M t_i^M$ for
any $M$ by the uniform bounds following (2). For fixed positive
time threshold the same inequality holds by increasing $C_M$.
Use (4) with fewer edges. If a mark was deleted use the unmarked
bound on the remaining product, restricting to ordinary times
at most $L$. If an ordinary edge was deleted its logarithmic
time integral is finite because of $t_i^M$, with $M>0$.
With a mark the estimate on this region is $O(L^M)$.

It remains to consider small times and all sites close to $x$.
An unrooted estimate follows by integrating the rooted one in
$x$. Use an original cutoff near the root in the fixed chart.
At fixed times change variables by the centring isometry above
before taking $\partial_b^n$. Derivatives on the transformed
test, frame changes, Jacobians and cutoff cost only finitely
many seminorms of the original test. In every remaining term a
parameter derivative of some order $a\le n$ acts on the whole
centred product. Chain rules can lower the endpoint orders.
Use $d$ for their actual total in this term. All these statements
hold before taking the supremum on tests. Hence they also hold
for the norm in (4) by increasing $q$.

In the centred variables with the root zero take dyadic shells
of radius $r\le1$ on which
$$
            c r^2\le \sum_v |z_v|^2+\sum_i t_i\le r^2 .
$$
Here and below $c$ denotes a sufficiently small fixed positive
constant, allowed to depend on the graph. Use smooth cutoffs
of the ratio of the middle expression to $r^2$, with bounded
overlap. The shells may be inserted after differentiation.
The part outside them is handled by the preceding large-time
or separated-edge argument. Put $z_v=ry_v$, $t_i=r^2\tau_i$,
$\kappa=br$. The logarithmic measures do not change. With a
mark we have $\tau_*=L/r^2\le1$ and $\tau_i\le\tau_*$.
By (2) the spatial measure and the unexpanded kernels give
$$
                       r^{6(m-1)-5e-\delta-d} .                        \tag{5}
$$
There are two further gains.

**Rotation.** Average under simultaneous scalar rotations of all
$y_v$. The shell cutoff is invariant and the product, including
its parameter derivatives, has weight $-(e-\delta+d)$. Pair
with the opposite Fourier coefficient of the smooth test
evaluated at $ry$. For $p=e-\delta+d$ this coefficient is
bounded in every required finite $y$ seminorm by $C r^p$ times
a finite original test seminorm. Indeed the Taylor polynomial
through degree $p-1$ contributes nothing and the remainder has
this bound, including derivatives by differentiating its
integral formula. Degree $p$ contributes only pure holomorphic
jets. This averaging takes place before any edge is deleted.

**Curvature and the smaller graph.** Write $F(\kappa)$ for the
full differentiated-in-position product on the rescaled shell,
at the fixed ratios, without any parameter derivatives. The
factor now required is $r^a\partial_\kappa^a F(br)$. It gains
$r^{2K}$ by (3). More precisely for $a<2K$ Taylor's formula
expresses this factor as
$$
 \frac{r^a(br)^{2K-a}}{(2K-a-1)!}
  \int_0^1(1-u)^{2K-a-1}\partial_\kappa^{2K} F(ubr)\,du .             \tag{6}
$$
For $a\ge2K$ use $r^a\le r^{2K}$. Only a uniform norm bound on
the indicated derivatives remains to be shown. The subtraction
in (6) used the vanishing **before deleting** any edge.

In the ratio variables there is an edge $i$ with $\tau_i\ge c$
or $|y_v-y_w|\ge c$ by the shell condition and connectedness.
Choose one by a finite smooth partition, with bounded derivatives
on the scaled shell. For this step it suffices to take cutoffs
at fixed thresholds of the times and squared separations, and
divide by their sum where it is bounded below. Apply the product
rule to the indicated derivatives of $F$ between this edge and
the remaining product. Incorporate the chosen edge with its
cutoff into the averaged test. Every required seminorm of this
multiplier is bounded by $C_M\tau_i^M$ by the two uniform
estimates. The rest satisfies (4) at the parameter $ubr$ or $br$.
If the mark is kept, the induction uses mark time $\tau_*$.
If the mark is deleted, the unmarked induction controls the
remaining ratios even on the larger domain $(0,1]$. If the
deleted edge is ordinary, integrate $\tau_i^M\,d\tau_i/\tau_i$
up to $1$ or $\tau_*$ as appropriate. A deleted mark contributes
the factor $\tau_*^M$ directly. The bounds are uniform for each
$u$ in (6), so integration over $u$ preserves them. In particular
no bound on parameter derivatives of independently scaled,
mutually colliding tensors was used.

Combining these estimates gives the following bound per shell,
after testing and integrating the ordinary ratios:
$$
  C_M r^{2(m-2\ell-1-\delta+K)}
   \begin{cases}
      1 & \delta=0,\\
      (L/r^2)^M & \delta=1 .
   \end{cases}                                                        \tag{7}
$$
Indeed one adds $e-\delta+d+2K$ to the exponent in (5).
Without a mark the exponent is at least two. With a mark it
is nonnegative and the shells have $r\ge\sqrt L$. Summation
proves (4), completing the induction. In particular a marked
limit is zero for $m>2\ell+2$, by taking $M$ larger than half
the exponent. For $m<2\ell-1$ the edge degree already exceeds
$3m$.

## Extraction of the local term

Suppose (1) holds. Work in the centred frame with $b=1$.
Keep the region $|z|\le R\sqrt L$ with a smooth radial cutoff,
equal to one on this ball and zero outside twice it, on the
combined point variables relative to the root. The remaining
part is bounded by $C_M R^{-2M}$ for $R\ge1$ and $L$ small.
Indeed the omitted shells in (7) have $r\ge R\sqrt L$.
The cutoff and its complement have uniformly bounded derivatives
in the relevant shell variables on their transition, since on
that transition $r$ is comparable to $R\sqrt L$ up to
graph-dependent constants.

Now scale with $r=\sqrt L$, so the mark has time one.
At fixed $R$ this mark can always be put in the test and the
unmarked bound (4) applied to the remaining edges, including
all parameter derivatives. The rotation and Taylor steps in
(5)–(6) then give the limit by keeping exactly the following
two factors.

* Keep the pure holomorphic test polynomial of degree $e-1+d$
  at zero, with its Taylor factorials.
* Keep the coefficient of $\kappa^{2k}$ of the ordered full
  product of the scaled kernels at parameter $\kappa=0$,
  including their specified derivatives and the mark at one.

Every higher term costs at least one further power of $\sqrt L$
by Taylor's formula at fixed $R$ with (4) for its remainder.
The retained powers exactly cancel (5). The heat recurrence
requires only $T_0,\ldots,T_k$ and finite spatial jets.

For each positive choice of the ordinary ratios the second
factor is a polynomial times the flat product of Gaussians,
with coefficients depending on the ratios. Connectedness makes
the joint Gaussian integrable in the relative points. Integrate
first over all those points, then over the ordinary ratios from
zero to one with logarithmic measure. The latter integral is
absolutely convergent **on the resulting coefficient**. To see
this, cut the limiting expression into the initial ball and
annuli with successive radii $R,2R,4R,\ldots$ using differences
of the smooth cutoffs. On each fixed annulus the previous
estimate bounds the integrated absolute value of the spatial
integral by $C_M R^{-2M}$ with $R$ replaced by its annulus
radius. This follows also by Fatou at fixed positive ratios
from (7), since the fixed-ratio Taylor limit exists there.
Summing the bounds removes the cutoff. This justifies the
prescription at all relative times, including arbitrarily small
subgraphs.

At order $2k$, (3) forces at least $2e+1-k=3(m-1)$ difference
generators in every surviving edge product. Thus every external
generator may be replaced by its copy at the root. Any error
is an additional difference and wedges to zero. This proves
the combined exterior rule. Returning to the affine frame
preserves the use of pure holomorphic derivatives. The
antiholomorphic change of generator basis has no such derivatives
and at the common point is the same for all slots.

## Global limits and gluing

In the compact model a finite choice of charts handles small
clusters. Away from a full cluster delete a separated edge as
above, now using the same induction on the compact space and
the off-diagonal heat estimate. Times above one on ordinary
lines are handled by deleting a smooth edge, with integrable
decay in every smooth norm by the compact spectrum and $h$
annihilating harmonics. The closed holomorphic derivative
preserves these bounds. Thus (4) gives the claimed continuity
for arbitrary independent ordinary intervals by absolute
continuity of the tested time integrals. A positive-time mark
can itself be deleted into the test when taking these ordinary
limits.

A rooted integral is smooth with convergence in all smooth
norms. One can move the fixed vertex by a smooth local family
of compact unitary isometries, changing the variables at all
other sites simultaneously. Differentiation at the root then
requires only additional smooth seminorms of the transformed
inputs, coefficients and frame changes. Derivative flags on a
free external slot can be moved off it by integration by parts
on this smooth output. The bounds and convergence of each
derivative are uniform locally by one further derivative bound
and compactness. This works also with other smooth parameters
in a joint test. Thus an attached ordinary component sharing
one site gives a smooth multiplier converging to zero when a
line in it collapses. On a marked bridge the two rooted outputs
are joined by the heat operator on smooth inputs, bounded even
at time zero with a finite derivative loss. These facts give
the two vanishing assertions. Positive-interval cutting and the
positive-length Wick composition laws pass to the stated
limits, coefficient by coefficient, by testing the remaining
graphs against the smooth edges above each positive cut.

## Differentiation and independent interval ratios

Here is a strengthening for a common short scale. Fix any finite
$A\ge1$ and take the ordinary times $t_i=s^2 u_i$,
$0<u_i\le A$, and, if present, mark time $s^2$. Each ordinary
interval may be restricted independently to any subinterval of
this ratio range. At fixed ratios test the spatial product.
For all finite numbers of derivatives in $s,b$, the norms of
these derivatives as in (4) are integrable in the ratios, with
bounds uniform as $s\downarrow0$. There is smooth extension in
$s$ through zero in the integrated norm, increasing the finite
number of test derivatives as necessary. Coefficients for fixed
interval ratios are obtained by termwise Taylor expansion. Varying
endpoints in the ratio range have the same uniform error bounds,
and if they converge one can use their limits in the leading term.

First, (4) itself holds with all times at most one, and ordinary
times up to $A L$ in the marked case. The proof changes only
in deletion of an ordinary edge in (7), using $\tau_i\le A L/r^2$,
and the same condition at the smaller marked graph. This costs a
constant depending on $A$.

Now induct again on edges, proving the strengthened statement.
Disconnected graphs use successive testing as before. Away from
complete coincidence a separated edge and its derivatives in
$s,b$ are bounded in each required spatial seminorm by
$C_M s^M u_i^M$ for every $M$. For a mark set $u_i=1$.
Indeed time derivatives can be applied in the heat equation,
and arbitrary off-diagonal powers absorb all losses. Delete
this edge and use the strengthened estimate on the smaller
graph. The result is flat at $s=0$.

Near the complete diagonal centre as above and partition the
rescaled relative coordinates $z/s$ into a bounded ball and
dyadic annuli of radii $R$, starting at $R_0>\sqrt A$.
For the ball take $R=R_0$. On each piece change scale by
$r=sR$ in (2), so the ordinary times used there are
$u_i/R^2$ and the mark time is $1/R^2$. All cutoffs of this
partition are now independent of $s,b$. By taking a sufficiently
small original neighbourhood in the centred chart one needs
only $sR\le1$ on the annuli. Larger $sR$ give identically zero
there, with a neighbourhood to spare. Use (5), the rotation and
(6) with $a=0$ to extract the explicit factor
$$
                 r^{2(m-2\ell-1-\delta+K)} .
$$
This factor has nonnegative integral exponent. In the rotation
step after division by $r^p$, the Taylor remainder is an integral
of derivatives of the smooth test at intermediate points, times
a polynomial on the fixed scaled ball. Hence it is smooth in
$r,b$ with every required derivative controlled. In (6) after
division by $r^{2K}$, derivatives in $r,b$ use only further
parameter derivatives of the whole product at the intermediate
parameters. These are controlled by (4), even on the bounded
central ball with no edge separated. Every derivative in $s$
costs at most another factor $R$ since $\partial_s=R\partial_r$.

On an annulus delete a separated edge **after** those operations,
obtaining the additional time gain $(u_i/R^2)^M$. Integration
therefore bounds the integrated norm with $n$ derivatives in $s$
by $C_M R^{n-2M}$, also for any fixed order in $b$. These bounds
are summable with arbitrary powers to spare. Each piece extends
smoothly at zero in the integrated norm. For an explicit
justification, apply Taylor's formula one order further at fixed
positive ratios on the bounded rescaled spatial support. The
estimates for the next derivative bound the integrated remainder
by integrating the derivative bound along the Taylor segment.
The limit of the fixed-ratio derivative at zero obeys the same
bound by Fatou. This proves extension and termwise extraction
after summing the annuli. With tests independent of $s$ the
expansion uses even powers, since each term of weight $p$ in
the spatial Taylor polynomial has degree $p$ modulo two and
the metric expansion is even. No differentiability of moving
interval endpoints was used.

An edgeless component uses its original test unchanged.
One heat edge on its own is included either as a bridge on
two sites with $k=0$ or as a loop at a single site with
$k=3$. In the latter case the position space relative to
the root has dimension zero and (6) uses the coincidence
coefficient of order six. The argument does not require a
separate nonvanishing or vanishing assumption for that
coefficient. In particular removing a heat mark on a cut
need never put a distribution on its own singular diagonal.

## Rational period rule at arbitrary loop order

Take the local coefficient for ordinary ratios in $(0,1]$ and
mark ratio one. In unitary centred affine coordinates separate
all couplings, colour, Serre normalizations, site jets and
their Taylor factorials. We use the real coordinate volume and
Gaussian prefactor $(2\pi t)^{-3}$ on each edge. The remaining
universal coefficients are $(2\pi)^{-3\ell}$ times integrals of
rational functions over the ratio cube. Here is a terminating
construction of those functions and a convergent rational series
with an explicit error for each. It works separately for each
ordered heat mark.

All metric jets used in (1) are rational in the holomorphic and
antiholomorphic coordinate bases. Indeed the centred metric
series and inverse have rational coefficients. In the transport
recurrence one can solve for the geodesic with endpoints $w,z$
by degree, using the segment as leading term and integrating
the lower-degree forcing twice with zero correction at each
end. These are polynomial integrations with rational coefficients.
They also give the squared distance by the energy integral.
The normal-coordinate Jacobian follows by differentiating the
initial velocity in the endpoint and inverting its Jacobian
with identity constant term, together with the volume densities.
The square root with constant one, parallel transport on the ray
and the transport integrals for subsequent heat coefficients
therefore have rational Taylor coefficients. A complex convention
for coordinate volume may instead put fixed powers of $i$ in
the prefactors. This construction in the fixed metric needs order
$2k$ in the scaled heat product, including the squared-distance
correction divided by the scaled time. Compute that expansion
before applying the extra spatial derivatives, which act in
the rescaled coordinates. At fixed positive ratios these commute
with extraction of a metric coefficient.

Orient the edges and use the incidence matrix $B$ with one
vertex column deleted. Put
$$
 Q=B^{\mathsf T}\operatorname{diag}(1/t_i) B,\qquad
 \Psi=\det(Q)\prod_i t_i
     =\sum_{\text{spanning trees }T}\prod_{i\notin T} t_i .
$$
The determinant identity follows by expansion in incidence
minors, each tree minor having determinant $\pm1$ by leaf
removal. Empty matrices have determinant one. The polynomial
multiplying the Gaussian in the extraction rule has Laurent
polynomial time coefficients. Integrate the normalized Gaussian
in the relative points. Its mass including the prefactors is
$(2\pi)^{-3\ell}\Psi^{-3}$ and its only nonzero pairings are
between matching holomorphic and antiholomorphic coordinates
with matrix $2Q^{-1}$. This follows by completing the square
in real and imaginary parts. Consequently the full coefficient
at these ratios, with the stated normalization removed, has form
$$
                  \frac{P(t)}{\Psi^q}\prod_{i\ne *}\frac{dt_i}{t_i},   \tag{8}
$$
where $P$ is Laurent polynomial, $*$ is the fixed mark,
$t_*=1$, and one may take $q$ equal to three plus the largest
number of Gaussian pairs used in any summand. Indeed minors in
$Q^{-1}$ have Laurent polynomial numerator after multiplication
by $\Psi$. Keep the **sum** for each jet and exterior entry,
putting it over one denominator. This is important since a
spatial cancellation may occur. Absolute convergence in (8)
holds for each such entry by the extraction proof, using at
the root a test with exactly that Taylor monomial near zero,
one exterior component and one chosen bundle entry.

Order the other times $t_{i_1}\ge\cdots\ge t_{i_{e-1}}$ and
set $t_{i_j}=x_1\cdots x_j$. This preserves logarithmic volume,
with $0<x_j\le1$. Scan edges from smallest time to largest,
adding an edge unless it closes a cycle. The resulting tree
maximizes the number of selected edges in every suffix, since
at each step it spans each connected component of the scanned
edges. Its complementary monomial $M$ thus uses the minimum
exponent of each $x_j$ simultaneously. Write
$$
            \Psi=M D,\qquad 1\le D\le N ,
$$
where $N$ is the number of spanning trees and $D$ is polynomial
with nonnegative integer coefficients. In the collected Laurent
polynomial $P/M^q$ every surviving monomial has **strictly positive**
exponent in every $x_j$. Otherwise at the least exponent for
some coordinate the leading coefficient is nonzero on a compact
box of positive volume in the other open intervals, bounded away
from zero there. The logarithmic integral of the absolute value
would diverge on this box. This proves individual monomial
integrability after collecting the spatial coefficient.

For a monomial $c\prod_j x_j^{a_j}$ in this numerator replace
$D^{-q}$ by
$$
       N^{-q}\sum_{i=0}^{n-1}\binom{q+i-1}{i}(1-D/N)^i .
$$
Integrate each power product in logarithmic measure by dividing
by its positive exponents. The error is at most
$$
  \frac{|c|}{\prod_j a_j}
  \left(1-N^{-q}\sum_{i=0}^{n-1}\binom{q+i-1}{i}(1-1/N)^i\right).       \tag{9}
$$
This is the maximum remaining tail, attained at $D=1$, times
the monomial mass. It vanishes after one term for a tree count
of one, and decays geometrically up to a polynomial factor
otherwise. The finite sector sum gives an exact series for each
entry with no unresolved lower-dimensional integrations. At a
single self-loop the list of ordinary variables is empty and the
rule reduces to the diagonal heat expansion.

## A curved control at every endpoint derivative order

Take the [ordered open triangle](marked_disk.md#the-transverse-factor-of-the-triangle)
with the third edge marked. Keep the unshifted trace convention
of that calculation, without colour or graph weights. At the
output of the first ordinary line insert $r\ge1$ holomorphic
derivatives along the first unit vector. Let the momentum
covectors of the other two sites be the first and second
coordinate covectors $k_2,k_3$, respectively. Retain the
coefficient of their wedge in the transverse factor. Then
the local symbol is
$$
 \begin{aligned}
 &-\frac{r}{2\pi^3}\int_0^1\!\!\int_0^1
                \frac{x(1+y)^r}{(1+x+y)^{r+4}}\,dx\,dy\\
 &=-\frac{r}{2\pi^3}\left(
  \frac1{2(r+2)(r+3)}
  -\frac{(2/3)^{r+1}-(1/2)^{r+1}}{(r+1)(r+2)}
  +\frac{(2/3)^{r+2}-(1/2)^{r+2}}{(r+2)(r+3)}\right).
 \end{aligned}
$$
Indeed use the notation of
[the Gaussian moments](marked_disk.md#the-gaussian-moments)
with $t_1=x,t_2=y,t_3=1$. The first-order curvature factor
$\Phi$ is affine in the holomorphic coordinates. Thus the
multiplier in place of (3) there is
$(\Phi-rx)(\bar\delta_{1,1}/(2x))^r$. The Gaussian derivation
for $\Phi$ kills both the wedge of the two means and the first
entry of the first mean, since $p_{1,1}=D_{11}$ and
$p_{2,1}=D_{21}$ in those formulas. The normalized first entry
is $(1+y)/(1+x+y)$. The wedge including the two denominators
contributes $4/(1+x+y)$, and the mass is
$(2\pi(1+x+y))^{-3}$. This proves the integral. Changing variables
to $w=1/(1+y)$ and $v=wx$ leaves
$\int_{1/2}^1 dw\int_0^w v(1+v)^{-r-4}dv$, giving the stated
value. The strict sign persists at arbitrary finite derivative
orders.

The [check](all_uv.py) applies the series of (9) directly here
since $1\le1+x+y\le3$ on the whole cube. In the complementary
variables $u=1-x,v=1-y$ the numerator times the $j$th
unnormalized power is $(1-u)(2-v)^r(u+v)^j$, so every iterate
integrates by elementary moments. The [receipt](all_uv.json)
checks strict rational enclosures narrower than $10^{-25}$ in
units of $\pi^{-3}$ through a test of order 32.

~~~sh
python3 -B all_uv.py | cmp - all_uv.json
~~~
