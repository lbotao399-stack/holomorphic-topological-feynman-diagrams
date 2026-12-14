# Short-time limits for every leading open loop

Consider the two leading vertices containing gauge fields in the
[forward prescription](forward.md), with any number of scalar
spectators, on the regular compactification. The following result
is about their **unmarked** one-loop amplitudes. All the cutoffs
of individual propagators may vary independently.

* Every open polygon has a continuous extension to all closed
  intervals of heat time, including endpoints $0,\infty$. If any
  interval collapses, its contribution tends to zero.
* This holds also with all leading trees attached, including
  sphere trees on closed lines, whenever the cycle itself is open.
  In particular it covers every one-loop graph in topology degree
  zero with at least one gauge cubic or disk vertex.
* The extension is computed by annular integrals on the complement
  of the full coincidence locus, with a summable bound at that
  locus. Along partial coincidences the prescription uses
  integration by parts. No extra functional supported on the
  full coincidence locus occurs in passing to these limits.

The operation replacing an edge by a heat pair in the master
equation has a different degree and a different short-time
analysis. This result alone does not give a local solution of
that equation. The [quadratic Ward calculation](ward_pair.md)
illustrates the distinction.

## Reduction to ordered loops

A connected one-loop graph with at least one open vertex in
degree zero has as many closed edges as sphere vertices by the
[degree count](forward.md#proof). Identifying all open vertices
gives a connected graph on the sphere vertices and one additional
vertex with just that many closed edges, hence a tree on those
edges. No closed line is therefore on the cycle. Removing the
cycle leaves trees which may be evaluated toward it. They give
smooth inputs, continuous in all intervals in every smooth norm,
by the rooted argument for forward trees. This includes the case
of a zero-length interval, where a tree using it vanishes.

Orient the open cycle. Use the ordinary Dolbeault supertrace of
the product of the kernel maps and the local insertions around
the cycle. The latter act in an affine holomorphic frame by
finite sums of
$$
                  \varepsilon(\alpha)\partial^I,                        \tag{1}
$$
where $\varepsilon$ is exterior multiplication on the left by
a smooth antiholomorphic form with any smooth coefficient or
colour factor, and $\partial^I$ is a product of **holomorphic**
coordinate derivatives. Indeed raising one of the two open
slots with the Serre pairing gives the multiplication for a
gauge cubic. For a disk the alternating derivative on the two
slots, after integrating by parts in one slot, is a vector field
on coefficients plus a divergence multiplier. Thus $|I|\le1$
suffices here. The proof also works for any fixed finite orders
in (1). All the field-dependent coefficients are smooth, also
at the two divisors, by the regular formulas.

The sign needed below is the alternating sign of the circulating
Dolbeault degree. Overall signs and graph divisors do not affect
convergence. To see this with arbitrary slot degrees, give each
insert of exterior degree $p$ an auxiliary coefficient of degree
$1-p$ so that the polarized interaction is evaluated on fields
of the indicated total degrees. Use independent graded parameters
and extract their ordered product. The Hessian is then an odd
map of the unshifted space through the odd Serre pairing, as is
the line map. Closing their even products in the shifted space
gives the supertrace there, the negative of the ordinary
supertrace up to the cyclic starting convention. Equivalently,
suspend the maps along each successive slot and cancel the
suspension with its inverse at the next one. Moving the auxiliary
coefficients to the front incurs only signs from the degrees of
the intervening maps, independent of the circulating basis index.
This leaves the alternating degree trace of the unshifted
exterior maps. It suffices to prove convergence of each such
ordered trace. In a cycle of size $n$ the sum of the exterior
degrees in (1) must be $n$.

For a one-vertex loop every pure holomorphic derivative of the
line at coincidence vanishes for positive cutoffs by the
[affine kernel](edges_uv.md). So this loop contributes zero.
Suppose henceforth $n\ge2$.

## Scales and rotations

Fix the first point, and take unitary affine coordinates centred
there, $z_1=0$. Choose these frames smoothly on each of a finite
number of base patches. Near the full diagonal put
$$
         r^2=\sum_{i=2}^n |z_i|^2,\qquad
         d_i=|z_{i+1}-z_i|,\qquad z_{n+1}=z_1.
$$
On smooth dyadic shells of $r$ small, choose a largest-scale
edge $e$ by a rotation-invariant smooth partition so that
$d_e\ge c_n r$ on each piece. For instance
$\max d_i\ge r/n^{3/2}$ by following the cycle from $0$.
Use cutoffs on $d_i^2/r^2$ equal to one above $1/n^3$ and
zero below $1/(2n^3)$, divided by their sum. Every derivative
of total order $j$ on the partition or shell cutoff costs at most
a constant times $r^{-j}$.

Keep the matrix components of (1) in the coordinate basis.
Denote by $s$ the total order of all holomorphic derivatives
on the lines. The full differentiated kernel product transforms
under simultaneous $z_i\mapsto e^{i\theta}z_i$ by
$e^{-i(n+s)\theta}$. Indeed (1) of the edge calculation has
invariant scalar factors and one contraction by an antiholomorphic
difference per edge. This remains true when a derivative at
$z_1$ is evaluated by differentiating before setting $z_1=0$.
Volume densities are rotation-invariant. Thus the integral
equals the one obtained by replacing the smooth product $f$ of
the external components by
$$
 \frac1{2\pi}\int_0^{2\pi}e^{-i(n+s)\theta}
                 f(e^{i\theta}z_2,\ldots,e^{i\theta}z_n)\,d\theta .
$$
This new coefficient and its derivatives of order $j\le s$
are bounded by constants times $r^{n+s-j}$. Every Taylor
monomial of total degree less than $n+s$ integrates to zero,
and Taylor's formula controls the differentiated remainder.
All bounds involve finitely many input seminorms. This averaging
is applied to the product in its given slots and does not
change its exterior contractions.

## Kernel bounds and the two small cycles

Write each scalar triple in (1) of the
[edge calculation](edges_uv.md) including its common prefactor,
and omit the affine contraction temporarily. Its size on edge
$i$ is bounded by $C d_i^{-6}$. It splits into the middle
coefficient, common to all degrees, and deviations in the first
and last entries. These deviations are bounded by
$C r^2 d_i^{-6}$, and their **sum** by $C r^4 d_i^{-6}$.
Indeed $1-x$ has bounded positive ratio to $d_i^2$, both
$R-1$ and $R^{-1}-1$ vanish to second order at $(z,w)=(0,0)$,
and $R+R^{-1}-2=(R-1)^2/R$. Use the four-power estimate for
$Q_1-Q_0$ in (2) of the edge calculation.

These same bounds cost at most $r^{-j}$ more after $j$
derivatives in either of the following situations.

* On edge $e$, the derivatives may act at either end.
* On any other edge they must be simultaneous translations
  $\partial_{z^a}+\partial_{w^a}$ of both ends, in any of the
  three complex directions.

For the first assertion differentiate the smooth factors and
use (2), noting the quadratic zero of $1-x$ on the diagonal.
For the second, every simultaneous derivative of $1-x$ remains
$O(d_i^2)$ by that same zero in the difference coordinate at
every base point. Derivatives on the other smooth factors use
at most one order of their zero at the origin per derivative.
The affine contractions restore one factor $d_i$ per edge,
since holomorphic derivatives never hit them.

For $n=2$ both edges have size $r$ and need no transfer of
derivatives. The only contributing exterior degrees are $1,1$.
If one degree is zero then successive contractions by opposite
directions multiply to zero. On a one-form pair, for contraction
by any one direction at both slots, the trace in degree $q+1$
is the product of the directional components times $\binom2q$
up to a common sign. This follows by taking the direction as
the first basis vector. The alternating trace thus takes the
second difference of the product of the two differentiated
scalar triples. For two triples $a,b$ this is
$$
 \begin{aligned}
 a_0 b_0-2a_1 b_1+a_2 b_2={}&
 (a_0+a_2-2a_1)b_1+a_1(b_0+b_2-2b_1)\\
 &+(a_0-a_1)(b_0-b_1)+(a_2-a_1)(b_2-b_1).
 \end{aligned}
$$
It gains **four** powers of $r$ uniformly. This argument also
handles holomorphic derivatives on both lines, extending the
[gauge bubble](radial_uv.md).

For $n=3$ the term using the common middle coefficient at
every factor vanishes. Indeed there are three exterior
multiplications by individual covectors in total after expanding
the inserts, and three contractions. Move all contractions to
the right by the exterior relations. A term using fewer than
three of each after a pairing has zero supertrace. To see this,
expand in a basis. A diagonal entry requires identical creation
and contraction index sets and their complement is nonempty,
so the two trace parities cancel. The three-contraction term
vanishes since the three difference vectors sum to zero.
Consequently at least one deviation occurs, gaining **two**
powers of $r$. This algebraic cancellation is made before
transferring any derivatives. For $n\ge4$ no such gain is needed.

## Proper subclusters and the summable estimate

A differentiated short edge need not have an absolutely integrable
bound by itself. The following transfer keeps all the preceding
gains. First use positive lower cutoffs so that the integrations
by parts are classical. Remove edge $e$ from the cycle. In the
remaining path direct both arms away from point 1 toward the
endpoints of $e$. Starting at point 1 and proceeding outward,
replace each holomorphic derivative at the inner end of the
current edge by the simultaneous derivative on that edge minus
the derivative at its outer end. Integrate the latter and any
existing derivatives at the outer end by parts in the outer
point. This point is never the fixed point 1. A transferred
derivative can hit the next edge, the coefficients, the volume
density or a cutoff. No other edge depends on that point.
Simultaneous derivatives already assigned to that edge commute
with these operations. After both arms the only remaining
arbitrary line derivatives are on edge $e$. This uses at most
$s$ derivatives in total, each costing at most $C/r$ by the
estimates above and the derivative bounds on the averaged
coefficient. The argument applies to each expanded term after
retaining the small-cycle gains.

The undifferentiated size bound on the path edges now requires
only $d_i^{-5}$ for each. Their successive differences form
independent real six-dimensional coordinates on the variable
points at fixed $z_1$, with absolute Jacobian one. A ball of
radius $2r$ costs at most $C r$ per edge upon integrating this
bound. Edge $e$ itself costs $C r^{-5}$. Thus on a shell of
size $r$ the integrated bound is
$$
       C r^{n+s} r^{-s} r^{n-1} r^{-5} r^{g_n}
              =C r^{2n-6+g_n},\qquad
 g_2=4,\quad g_3=2,\quad g_n=0\ (n\ge4).                              \tag{2}
$$
Here and in these estimates any radius comparable by fixed
constants to the shell size gives the same bounds.
All powers in (2) are strictly positive.

On the compact complement of a full-diagonal neighbourhood the
same transfer works without any gains. Around each configuration
declare the edges joining equal points short and the others
long. The short edges form disjoint paths, each contained in a
single affine chart on a sufficiently small neighbourhood, and
long edges stay separated. Integrate by parts along each path
toward a long edge. A smooth finite partition and coordinate
changes contribute only smooth factors with bounded derivatives.
In particular holomorphic coordinate changes on the open line
and antiholomorphic exterior frames preserve the derivative
form (1). Every residual $d_i^{-5}$ is integrable by the same
independent difference coordinates.

For each fixed shell and on the compact complement these bounds
give dominated convergence after transfer, using the off-diagonal
convergence of every line derivative. Summability of (2) proves
the continuous extension and its independence of all cutoff
ratios. If any interval collapses the pointwise limit after
transfer vanishes away from the partial diagonals, proving the
zero assertion. The same proof applies to smoothly varying
external coefficients converging in their required seminorms,
as needed for the attached trees. The construction is independent
of the partitions by agreement with the original positive
integrals and continuity. Additivity under subdividing any
individual interval also passes to the limit.

## Exact finite controls

The [script](polygons_uv.py) checks both orientations of exterior
contraction through the affine frame identity at twelve
degree-and-frame combinations, using complex rational unitary
frames. It checks the conjugated radial heat operator on the
first ten eigenpolynomials for each branch. In (3) of
[the edge calculation](edges_uv.md), the $r^2$ coefficient of
$U_{1,1}-U_{0,1}$ is $-1/288$ and the constant of
$U_{1,2}-U_{0,2}$ is $-1/72$. These are finite controls for
the four-power estimate.

The [record](polygons_uv.json) also contains four exterior tests
using explicit eight-dimensional matrices. They check the
three-line difference cancellation, the [marked box](marked_uv.md)
sign, the independence of the one-generator marked triangle trace
from the placement of two ordered exterior covectors, and the
degree weights of a two-edge loop. The code moves auxiliary
coefficients to the left and divides by the corresponding sign
on the exterior product of the inputs alone. At slot $i+1$ the
extra $i$ odd contractions give the factor $(-1)^{i(1-p)}$ for
exterior degree $p$. The final control computes the Gaussian
determinant and sums the eight time corners, giving $-1/24$
and $-1/192$ after removing $\pi^{-3}$ in the respective
conventions.

~~~sh
python3 -B polygons_uv.py | cmp - polygons_uv.json
~~~
