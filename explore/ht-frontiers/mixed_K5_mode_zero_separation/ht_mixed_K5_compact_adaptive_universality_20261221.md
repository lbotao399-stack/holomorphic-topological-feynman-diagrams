# Adaptive compact mode-zero selector: convergence and exceptional cells

This theorem is only for a compact Cartesian chart inside the disk and
away from angular coincidence, with finite integrals and no boundary
tail implied. It applies to the true canonical mixed scalar projected
mode-zero integrand \(F_{xy}F_{xu}G_{yu}\). It supplies a uniform
partition result instead of claiming a numerical gain at width 0.01.

Fix a compact union \(D\) of axis-aligned six-dimensional product boxes,
with positive distance from both the disk rim and the pair-equality
loci, and finite dyadic reparametrizations if needed. Subdivide into
equal Cartesian six-cubes of half-width \(h\), or use finitely many
fixed positive axis-scale ratios. For each cube \(V\) with center \(c\)
let \(A(c)\) be the centered physical integrand and put
\[
 G(c)=\tfrac12\sum_i
    (g_{ij,i}-g_{ik,i})^T\, \mathbb E[v_iv_i^T]\,
    (g_{ij,i}-g_{ik,i}),\qquad g_{ij,i}=\nabla_i\log k_{ij}(c).
\]
Here \(v_i\) is uniform on the scaled two-dimensional unit box and all
physical site measures remain in the integrand. Use the actual signed
quadratic logarithmic upper on each cube if its certified comparison
against the exact-Finner lower wins, or retain the smaller of the
available upper bounds. With sufficiently precise arithmetic and
uniform derivative envelopes the comparison wins wherever
\(G(c)>C h^2\), for fixed \(C\). In particular this is independent of
the number of positive Stieltjes nodes: one may bound the exact angular
kernel over complex line disks or by uniform real interval derivatives.

## Uniform total rates and nonzero leading slack

The joint and raw pair-square centered logarithmic series are even and
have uniform fourth-order remainders on \(D\). Compactness supplies a
common small complex line radius and magnitude bounds: denominators
and squared heights have a positive minimum on a slightly larger real
set, so continuity keeps their complex continuations away from zero,
uniformly in the exact compact angular variable. The separate squared
Finner expressions therefore satisfy, uniformly per cube,
\[
 F_V-I_V = |V| A(c)G(c)h^2+O(|V|h^4),
\]
where \(F_V\) is exact continuum Finner and \(I_V\) is the exact joint
integral. This follows by exponentiating the even log comparison.
A Cartesian midpoint sum then gives
\[
 \sum_V(F_V-I_V)
   =h^2\int_D A G+O(h^4).
\]
Indeed \(AG\) is smooth on a neighborhood of each chart, so using
centered uniform site coordinates the midpoint rule has \(O(h^2)\)
aggregate error. For boxes with different fixed aspect ratios the
same result holds piecewise with the corresponding \(G\).

The certified signed joint upper has total excess \(O(h^4)\) when
used on all compact cubes. If the **exact-Finner** bound is used
instead wherever the strict selector fails, its local excess on
those cubes is already \(O(|V|h^4)\), hence the same aggregate order.
A directed Finner implementation need not achieve this near tied
cells; one must keep the minimum with the signed joint upper or
otherwise certify its rounding/enclosure excess on fallback cells.
A typical fixed-precision implementation must increase precision or
allocate cell rounding budgets: \(O(h^4)\) refers to total **including**
any rounding controlled to that scale. In terms of number \(N\) of
compact six-cubes, upper excess \(O(N^{-2/3})\) replaces the order
\(N^{-1/3}\) of exact Finner. These are rigorous fixed-compact
asymptotic statements, not a wall-clock or global cost guarantee.

## Why the selector wins on almost all physical compact cells

On the connected open configuration space of three ordered distinct
points in the planar disk, physical kernels are positive and real
analytic. (Path connectivity follows by moving labeled points one
at a time along disk paths avoiding finitely many obstacles, via an
intermediate distinct configuration.) For every fixed positive axis
ratio, \(G\) is analytic and not identically zero: at the ordered
centers \(x=(0,0),y=(-1/2,0),u=(1/2,0)\) the ordinary incident
\(x\)-gradients differ by \((2,0)\) up to sign. Hence \(G\) cannot vanish
identically on any positive-volume compact box. More quantitatively,
there are fixed \(C_0,m<\infty\) on \(D\) with
\[
 |\{c\in D: G(c)\le s\}|\le C_0 s^{1/m}\quad(0<s<1).
\]
Proof: at every point in a compact neighborhood of \(D\), some
directional derivative of finite order of this nonzero analytic
function is nonzero (polarize the first nonzero homogeneous jet).
Cover by finitely many small flow boxes with that directional
derivative of order \(k\) bounded away from zero and apply the
one-dimensional sublevel bound \(O(s^{1/k})\) along directional
lines. For completeness, if a measurable sublevel subset of a line
has length \(\ell\), one can choose \(k+1\) points at mutual distance
at least \(\ell/(4k)\): greedily discard balls of radius \(\ell/(4k)\)
around at most \(k\) chosen points. The divided-difference mean-value
identity then bounds \(|f^{(k)}|\) somewhere by
\(k!(k+1)s(4k/\ell)^k\). A zeroth-order derivative means no sublevel
for sufficiently small \(s\). Fubini over line base sections gives the
claim with \(m\) the maximum positive derivative order (or \(m=1\)
if order zero suffices everywhere).

Since \(\sqrt G\) is the Euclidean norm of a smooth vector of
common-site gradient differences with constant positive weights,
it is Lipschitz on each enlarged compact local box. Therefore every
point of a fallback cube whose center satisfies \(G(c)\le C h^2\)
has \(G\le C' h^2\); fallback **volume fraction** and (for equal cube
sizes) count fraction are \(O(h^{2/m})\). With slightly smaller
precision budgets this applies to the actual finite selector,
not just to the set where \(G=0\). It makes conversion to matched
directed compact replacement meaningful in principle, and shows
why no uniformly favorable rank-one or rank-eight criterion based
on single-edge separation alone is required.

The collision locus, disk rim, and variable compact exhaustion
break uniform constants and must be handled by independent strip
bounds or a graded scheme. Neither this result nor the earlier
wide compact fixture may be added to an existing overlapping
whole-period archive. No claim is made of a threshold near .01,
nor of a better certified whole-period interval.
