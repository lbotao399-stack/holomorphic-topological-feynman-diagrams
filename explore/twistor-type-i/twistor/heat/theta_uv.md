# Open graphs with two cycles at topology degree one

Use the regular [compact heat prescription](README.md). Take a
connected graph with leading vertices and two independent open
cycles in **one** open component. Require that contracting the
open component leaves a tree on the closed lines. This is
$b=1,i=2,j=0$ in the
[degree count](mixed_ward.md#the-degree-minus-one-identity).
Include arbitrary scalar insertions. Work with polarized
cochains, before any restriction on the external two-forms.

* The ordinary graphs admit continuous limits on all closed
  intervals of heat time, with independently chosen endpoints
  in $[0,\infty]$. A collapsed interval gives zero.
* With one open heat pair $H_L$ and all other lines on $[0,L]$,
  there is a continuous limit as $L$ decreases to zero. On a
  cycle with two separated branching vertices joined by three
  paths, let $m$ count all sites in this subgraph including the
  two branching sites. The limit is zero for $m=2$ and $m>6$.
  For $3\le m\le6$ the rule below gives a local coefficient.
  The [six-site evaluation](theta6.md) is an explicit instance.
  If the cycles are disjoint, or there is a nonempty attached
  tree of ordinary lines, the limit is zero.
* The marked local rules take only pure holomorphic derivatives
  of the complete external coefficients, with antiholomorphic
  factors appearing through their combined exterior product.
  They use $m-3$ antiholomorphic degrees at $m$ sites. In
  particular a pure graph with $a$ external two-form slots
  and no attached tree has $m=a+2$ and uses $a-1$ such degrees.
  All limits are continuous on smooth inputs and hold for
  varying smooth inputs converging in all smooth norms.

These statements concern individual contracted tensors. They do
not assert the cancellation of the sum in the master equation.

## Graph and exterior conventions

Prune trees into the remaining open subgraph, as in the
[polygon proof](polygons_uv.md#reduction-to-ordered-loops).
At a site with two circulating open flags the insertion is
exterior multiplication by smooth coefficients and an operator
of finite holomorphic derivative order on those flags. This
includes a disk with its two placements of the derivative or
its integrated form $j_U$ including the half divergence.
Each site of valence three in the remaining subgraph is a
gauge cubic. There are exactly two such sites by counting
half-edges. Consequently either three paths join the two
sites, or each has a cycle with a path between them. We call
these shapes theta and dumbbell. A single-edge ordinary loop
is zero by the diagonal contraction, and a heat loop at
a branching site is zero by the colour contraction.
A heat edge on a bridge can be used as a smooth bounded
operation on the rooted input, even at $L=0$.

For the dumbbell, root each polygon at its attachment to the
path. The [unmarked estimates](polygons_uv.md) and
[marked estimates](marked_uv.md) with
[derivative transfer](all_disks.md#several-derivative-inserts)
hold in smooth seminorms of this rooted output. Indeed use
smooth local unitary frames taking the root to the origin.
All kernels in the resulting integral are independent of
the root, by equivariance. Derivatives in the frame parameter
act on the smooth inputs or the exterior frame at the root.
A partition near that root and the same uniform estimates
therefore give the claimed smooth bounds and convergence.
This argument also works on every finite patch away from
the complete diagonal by the compact group change of
variables on the entire integral. The two-site marked
polygons with leading derivative insertions use the bounded
terms of the [disk calculation](all_disks.md#the-two-disk-mark)
or the [one-disk calculation](marked_disk.md). At least
one polygon of a marked dumbbell has all lines ordinary and
tends to zero. This proves the dumbbell assertions. The same
rooted argument handles a mark on a bridge outside a theta
once the unmarked result below is proved.

For a theta take the literal exterior kernels with one group
of three antiholomorphic generators $\theta_v$ at every
vertex. Orient each edge once. With a fixed order of the
factors, ordinary edges have exterior degree two and the
mark has degree three. Degree-dependent coefficients are
included **in** each such form, by the Serre pairing.
Indeed the identity heat factor has exterior polynomial
$\prod_{a=1}^3(\theta_{v,a}-\theta_{u,a})$ on the line
from $u$ to $v$, and the homotopy acts at the output as
in the [independent ordered check](../../../../notes/reviews/2026-12-14-box-heat.md).
Moving an entire edge or an entire external input through
the product costs only its total degree sign. This convention
explains why no circulating-degree sign can be dropped inside
a difference form. The ordinary edges together with one mark
consume $2m+3$ of the $3m$ generators. In all estimates
we retain the products of *edge* forms before contracting
external slots. Holomorphic derivatives act on coefficients
and never on these generators.

## Localizing the kernels

Use time density $dt_e/t_e$ and ordinary line $t_e hH_{t_e}$
on each edge. Write $\nu_e=\sqrt{t_e}$. For the mark there
is no time integration. It is the longest-time line, with
$\nu_e=\sqrt L$. Treat unmarked graphs first with strictly
positive endpoints. A fixed positive-time tail is a smooth
edge, uniformly up to infinity by the gap. The other edges
then make a unicyclic graph with possible branches. Pair its
two cut slots with the smooth kernel. One can use a smooth
Fourier expansion after coordinate cutoffs on finitely many
patches, since the unicyclic estimates require finitely many
smooth seminorms. The same argument applies to a removed
mark and to a remaining mark on the unicyclic graph.

Thus, for short times, one may replace **all** kernels by
cutoff local Gaussian expansions. Use order as high as needed,
with smooth errors bounded by arbitrarily high prescribed
powers of time in any required finite number of derivatives.
For the ordinary edges this follows from the
[radial parametrix](edges_uv.md#remainder-with-arbitrary-derivatives).
For the mark use the [heat parametrix](marked_uv.md#the-heat-mark-near-a-point).
To justify simultaneous replacement, expand each approximate
line as exact minus smooth error in every term containing
one error. Removing those smooth edges leaves at most one
cycle in total. A cochain with a marked cycle is uniformly
bounded by the polygon results above. If the mark is on a
tree its uniform smooth estimates apply instead. Consequently
the integrated errors are continuous and are of arbitrarily
high prescribed order as $L$ tends to zero in the marked
calculation. The cutoffs may be chosen in invariant distance
so small that connected support lies in one unitary affine
chart about any chosen site. All differences of nearby
points will be written in this chart.

For a fixed ordering of times delete a longest edge $e_0$,
the mark if present, and put $r=\nu_{e_0}$. There remains
a simple $n$-cycle with two possible arms, where $2\le n\le m$.
Delete a longest edge $e_1$ of that cycle and put $s=\nu_{e_1}$.
The remaining forest is a tree. Choose a cycle point as
origin. Use the independent affine difference variables
$\xi_e$ on its tree edges, with real Jacobian one. Of these,
$n-1$ are cycle differences of sizes $\nu_e\le s$ and
$m-n$ are outer differences of sizes $\nu_e\le r$.
The actual differences need not be small relative to their
individual sizes. Throughout, estimates can be multiplied
by a polynomial of fixed degree in
$$
                 1+\sum_{\text{tree }e}|\xi_e|/\nu_e
$$
times $\exp(-c\sum_{\text{tree }e}|\xi_e|^2/\nu_e^2)$
with fixed $c>0$. This convention absorbs large differences.
It follows from the Gaussian on the tree alone. For the
two deleted edges one may absorb polynomials of their
normalized differences in their own Gaussians and discard
those Gaussians afterwards.

## How many powers are gained

For the cycle set use scale $a=s$ and for the other lines
$a=r$. Before differentiation the ordinary edge is a sum
of three types numbered $j=0,1,2$, bounded by
$$
                              C\nu_e^{-5}a^{2j}.                        \tag{1}
$$
Its exterior part of type zero is a scalar times contraction
of the volume on $\theta_v-\theta_u$ by the affine barred
difference of the two points. Type $j$ changes at most $j$
of the remaining two difference generators into individual
endpoint generators. To verify this, take the three exact
scalar coefficients in [the affine kernel](edges_uv.md)
at the level of densities. In output degree $q$ expand the
coefficient as
$$
            c_0+(c_1-c_0)q+(c_2-2c_1+c_0)\binom q2 .
$$
Counting $q$ on the exterior polynomial is the endpoint
Euler operator. Its binomial version acts on two distinct
generator places. The first difference gains two powers
by the quadratic zero of $R-1$ in the affine formula.
The second difference gains four since
$R+R^{-1}-2=(R-1)^2/R$ and the two radial potentials first
differ quadratically. More explicitly at time $t_e$ the
two scalar Gaussian series start with the same coefficient,
and their next coefficients differ by a function vanishing
to second order in the separation. This term times $t_e$
is bounded by $C\nu_e^4$ relative to the common estimate.
The factor $\nu_e^{-5}$ includes the affine contraction.

For the mark use $C r^{-6} r^{2j}$. Type zero is the identity
exterior difference volume. Type one changes at most one
generator. Type two here is an unrestricted remainder.
Indeed the leading parallel transport acts by an exterior
power of a matrix equal to the identity plus a matrix
vanishing to second order at the chosen centre. Keep its
scalar and linear parts. The next heat coefficient at the
centre is common and scalar. Its difference from that value
has no linear term by the simultaneous circle rotations
preserving exterior degree. Multiplication by $r^2$ makes
this error of order four. The remaining heat coefficients
start with $r^4$.

Each of these bounds, with its powers retained, costs at
most another factor $C/a$ per derivative of simultaneous
translation of the two endpoints. On either deleted edge
one may also differentiate the single ends at the same
cost. These estimates apply for any fixed derivative orders.
In the Gaussian exponent a simultaneous derivative preserves
the quadratic zero in the edge difference. Derivatives of
smooth vanishing factors spend at most their own order of
vanishing. On the two deleted edges the time radius is the
scale of the corresponding set. For the ordinary scalar
difference with a quadratic zero in the separation one
can also use that a simultaneous derivative preserves
this zero. The estimates allow real derivatives as well
as holomorphic ones on scalar coefficients.

Let $k_s$ sum the types on the cycle and $k$ on the whole
theta. Any nonzero term must satisfy
$$
                 k_s\ge4-n,\qquad k\ge6-m .                           \tag{2}
$$
Indeed the unchanged difference forms on the cycle span a
space of dimension $3(n-1)$ and the unchanged contracted
factors lie in its hyperplane annihilating the common vector
of barred vertex positions. Concretely the contracted
two-form on an edge is a wedge of two linear forms both
annihilating that vector. The same statement holds on
the whole graph in dimension $3(m-1)$. A replacement can
add at most one dimension per changed place. This proves
$2n\le3(n-1)-1+k_s$ and in the unmarked case
$2(m+1)\le3(m-1)-1+k$. In the marked case the full
difference volume need not annihilate the vector, giving
$2m+3\le3(m-1)+k$ if the mark has type zero or one.
For a type-two mark the result already follows from
$k\ge k_s+2$ and $n\le m$. The argument at generic positions
suffices by continuity. It remains valid with all prescribed
holomorphic derivatives, since they do not act on the
barred affine directions in the ordinary contractions.
In particular the bounds are obtained **before** transferring
derivatives or separating the two sets of variables.
For $m=2$ the mark is zero by degree. In the ordinary case
all three edges then have their two places in the same
four-dimensional space of transverse covectors at the
two ends, so their product also vanishes.

## Two angular averages and the time integral

Write $\delta=1$ for a mark and zero otherwise. Of the
holomorphic derivatives initially hitting lines let $d_s$
count those on the cycle and $d_r$ all others.
Put $d=d_s+d_r$. Rotation of every point about the chosen
centre gives the line product phase
$$
                        e^{-\mathrm i(m+1-\delta+d)\alpha}.
$$
Each ordinary edge contributes one affine barred difference.
Every remaining matrix coefficient before differentiation is
invariant since the endpoint degrees after that contraction
agree. The same holds for the heat mark. The above splitting
can be chosen invariant under this rotation, for example
using the equivariant Gaussian coefficients. Therefore the
external coefficient product may be averaged against this
phase. Its bound gains $r^{m+1-\delta+d}$, and differentiation
of order $l$ costs at most $C_l r^{-l}$ relative to that
bound. This is Taylor's formula with the low angular modes
absent. For $l$ greater than the vanishing order the bound
is still valid. The same argument works when differentiating
at the fixed vertex before setting it to the origin.

First transfer the $d_r$ derivatives. On an outer tree edge
write any endpoint derivative as a derivative in its own
difference coordinate plus a simultaneous derivative, using
the two endpoints as coordinates on that kernel. Move the
difference derivative by parts in $\xi_e$. On every other
tree edge this acts at most by simultaneous translation,
because its difference is fixed. It never acts on the
cycle, and $e_0$ tolerates derivatives at either end.
This works for repeated derivatives by expanding all single
difference derivatives first, then moving them in the
independent coordinates. No derivative is integrated by
parts in the fixed vertex. The cost is at most $C r^{-d_r}$.

Now rotate **only** the cycle differences about zero in their
independent coordinates. The centre stays fixed. The cycle
kernels have phase $e^{-\mathrm i(n+d_s)\alpha}$. On the
outer tree edges a change in these variables is only a
simultaneous translation. On $e_0$ it can differentiate
either endpoint. Thus the outer product including the averaged
smooth inputs has a further gain
$(s/r)^{n+d_s}$ after this second angular integration.
Precisely, its derivatives of order $l$ in the cycle
coordinates cost $C_l r^{-l}$ before averaging. Subtract
its Taylor polynomial of order $n+d_s-1$ in those coordinates.
At any point of the Taylor segment the outer differences
are unchanged. Along the segment the deleted-edge Gaussian
can still be discarded after paying each derivative, and
the outer tree Gaussians remain valid. Derivatives of order
$l\le d_s$ after averaging therefore cost $C_l s^{-l}$
relative to the improved bound.

Finally transfer the $d_s$ derivatives on cycle tree edges
by the same difference integration by parts. Only simultaneous
derivatives on other cycle tree edges, arbitrary derivatives
on $e_1$, and derivatives on the second averaged product can
occur. This costs at most $C s^{-d_s}$. All these manipulations
can first be made on positive cutoffs. Spatial cutoffs can be
smoothly extended by zero in the affine chart. More explicitly,
take the local kernels supported at distances below a fixed
small $\varepsilon$. On this support the tree differences
have size at most $C_m\varepsilon$, also ensuring the same
chart on all the rotations and Taylor segments by choosing
$\varepsilon$ small in advance. One can extend the exterior
coefficients by a centred cutoff identical to one there.

Integration of an independent tree difference with its
Gaussian costs $C\nu_e^6$, leaving a net $\nu_e$ from (1).
The remaining time integrations of those tree edges with
$d t_e/t_e$ therefore cost at most $C s^{n-1}r^{m-n}$.
Equivalently after dividing their time radii by $s$ or $r$
one has the product of integrable powers
$\prod \nu_e/a$ in the corresponding logarithmic measures.
Putting the factors together gives
$$
\begin{aligned}
 &r^{m+1-\delta+d} r^{-d_r}
   (s/r)^{n+d_s}s^{-d_s}
   r^{-5-\delta}s^{-5}s^{n-1}r^{m-n}
   r^{2(k-k_s)}s^{2k_s}\\
 &\hspace{30mm}=
   r^{2m-10-2\delta+2k}(s/r)^{2n-6+2k_s}.                               \tag{3}
\end{aligned}
$$
The ratio exponent is at least two. The exponent of $r$
is at least two for ordinary graphs and nonnegative for a
mark, by (2). In the ordinary case both remaining logarithmic
times are integrable. The proof is a bound on the time
integral **after** spatial testing, not absolute integration
of arbitrary differentiated kernels at a partial diagonal.
Dominated convergence gives the asserted independence of
the endpoints, including vanishing on collapse.

## Marked limit and a finite extraction rule

For a mark $r=\sqrt L$ is fixed before integrating, and
(3) gives zero if $m>6$. In the other cases scale all
noncentral positions by $r$ and all ordinary times by $L$.
The resulting ratios and normalized tree differences have
the integrable majorants just obtained. Consequently the
limit can be computed first at fixed positive time ratios.
At these ratios the Gaussian expansion and Taylor's formula
can be integrated termwise to the required finite order.
One may undo the derivative transfers there since they
are ordinary integrations of rapidly decreasing functions.
A direct rule for the surviving term is as follows.

1. Use the pure holomorphic homogeneous Taylor part of degree
   $m+d$ in the smooth insertions, in the centred frame.
   Terms with antiholomorphic derivatives at this same degree
   cannot have the required rotation weight.
2. In the line product, after removing the leading scale
   powers $\nu^{-5}$ per ordinary density, $r^{-6}$ for
   the mark and $r^{-d}$ for the differentiated lines, take
   relative degree $2(6-m)$ in $r$. Include the smooth
   coordinate measure factors in this expansion. Use the
   [ordinary recurrence](edges_uv.md#the-two-scalar-heat-equations)
   and the [mark recurrence](marked_uv.md#the-heat-mark-near-a-point)
   with derivatives taken before evaluation. All lower degrees
   in this expansion vanish by (1)–(2), so no higher Taylor
   term from the inputs is needed.
3. Integrate the resulting polynomial times Gaussians on
   the tangent variables, then the ordinary ratios in
   $(0,1)$ with logarithmic measure. The integrability of
   the resulting function of time ratios follows from (3)
   by taking the fixed-ratio limit of the spatial integrals.
   This can use the sum of the terms at a given ratio.

There is one group of point variables left, the chosen
centre. At each such point the leading inputs from step
one are exterior factors transported just by the affine
coordinate frame. In the exterior expansion they need not
in general combine with one another before all edge factors
are expanded. Nevertheless the **limit** uses only their
combined wedge. To see this, a surviving term must attain
the full deficit $6-m$ with exactly that many replacements.
Modulo the translation-invariant differences there are
three common generators. If a mark has an unrestricted
type-two term it can a priori change three generators.
We give the additional check needed in this case below.
With at most $6-m$ replacements the edge form of degree
$2m+3$ needs at least $3(m-1)$ difference generators.
These already exhaust their space. All external generators
may therefore be set equal at the several sites, since any
discrepancy is another difference.

The extra case matters only for $m=4$. At $m=3$ there are
no external generators and for $m>4$ the type-two term
cannot survive. For $m=4$ the mark at relative order four
changes at most **two** places. Here is a verification.
Write $T_0,T_1,T_2$ for its three transport coefficients.
After dividing by the leading $T_0$, a scalar times the
exterior action of parallel transport, the first correction
$T_0^{-1}T_1$ is a linear combination of products of at
most two infinitesimal exterior matrix actions, including
products of length zero. Indeed $T_0^{-1}\nabla T_0$ has at
most one, so $T_0^{-1}\Delta T_0$ has at most two by the
connection Laplacian expression with scalar potential.
The transport integral is taken back to the **same source
frame** and preserves this subspace. At coincidence
$T_0^{-1}T_1$ is scalar. Also $T_0^{-1}T_2$ at coincidence
has at most two such actions. In the recurrence differentiate
$T_1=T_0(T_0^{-1}T_1)$ twice at its source. The first
covariant derivative of $T_0$ is zero there, the contracted
second derivative is scalar, and derivatives in the output
point of the divided coefficient stay in the fixed source
subspace just proved. The integration along a ray at its
origin gives only a numerical factor. Finally $T_0$ itself
in the affine frame is scalar times the exterior power of
a matrix equal to the identity through first order. At
relative order four it changes at most two places. Multiplying
out $T_0+tT_1+t^2T_2$ with $t=r^2$ proves the assertion.
In this argument an infinitesimal exterior matrix action is
the derivation replacing one exterior generator by its matrix
image, so two actions indeed change at most two places.

Consequently the limit has the specified wedge property for
all $m$. The argument keeps smooth scalar labels within the
full local inputs, so their holomorphic derivatives enter
with the ordinary product rule. Returning to arbitrary
smooth frames does not introduce antiholomorphic derivatives.
The rooted input bounds show that a shrinking ordinary
branch kills the marked limit. Composition after cutting
a time interval holds by continuity from positive endpoints
and the same smooth-edge test used above.
