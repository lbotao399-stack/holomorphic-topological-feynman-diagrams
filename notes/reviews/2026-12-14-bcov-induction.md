# From the primary identity to the flat local bulk equation

I checked the [induction](../../explore/iib-bcov/operator/fusion-general/induction.md)
using the [primary argument](2026-12-14-global-bcov.md) and the
[descendant and marked calculations](../../explore/iib-bcov/operator/README.md).
The hypothesis on effective Batalin–Vilkovisky consistency in the
flat, translation-invariant holomorphic local jet complex is used
throughout.

## Which vertices enter

The degree equations $E-V+1=h$ and $4E+1=5(V-1)$ give exactly
$E=5h+1$ and $V=4h+2$. At external descendant level $l$ the
interaction at a vertex of genus $k$ has arity $2k+3$ plus
its share of $l$. Only primaries propagate. Hence the defect has
$$
 \begin{aligned}
 \text{arity}&=2(g-h)+3(4h+2)+l-2(5h+1)=2g+4+l,\\
 \text{rank}&=5(4h+2)-4(5h+1)=6,\\
 \text{derivative degree}&=10(g-h)+5h+(5h+1)=10g+1.
 \end{aligned}
$$
A descendant in any lower vertex therefore cannot contribute at
the first arity. A free divergence at the same arity does use
one descendant. With the genus-$g$ interaction set to zero there
is no such term. There are two possibilities for the source.
With positive graph loop number all participating genera are lower.
At graph loop number zero there is exactly one edge and both
endpoints have positive genus. Omitting this latter term would
miss products of lower trace polynomials starting at genus four.

## Multiplicity of the current determinant

At a positive-genus vertex the trace polynomial sees signed incident
currents and external momenta. This follows by independent
holomorphic derivatives on the flags of the displaced Gaussian.
All pair contractions between holomorphic momenta vanish, and
the first derivatives give the electrical currents. Arbitrarily
many derivatives therefore amount to polynomial evaluation.
Conservation holds at each vertex, so no off-conservation
extension of a lower trace is being used.

For a check of the odd factor choose the grounded coordinates
before integrating the common translation. The product of the
edge four-forms has degree $4E=5(V-1)-1$. It is the contraction
of the grounded volume by a vector. Each difference of the
grounded potential along an edge is $t_e y_e$, so contraction
by that potential kills the product. For a nonzero product
the vector lies along this potential. To measure its coefficient
complete the four-form on a nonzero edge by a covector taking
value one on $y_e$. This evaluates on the potential to $t_e$.
In the resulting determinant the remaining edges each have
one auxiliary column supported on their five rows, with
entries $y_e$. The grounded incidence columns eliminate a tree
in each of the five copies. The determinant left on the
fundamental cycles is the maximal minor with the chosen
edge omitted. Its magnitude with orientation fixed is
the same cofactor times $t_e$ as in the heat numerator.
If any current is zero the product and cofactor both vanish,
since the time vector lies in the kernel and has no zero
component. This proves the second cofactor independent of
the vertex valences.

The common odd translation pairs the remaining five-vector
with volume. Moving the one contraction through the external
letters gives the signs of the potential cochain. All edge
four-forms have even parity. Thus a change of graph orientation
can only change a common factor. Changing ground adds a
common row. The two cofactors carry determinant weight $2h$,
the inserted traces $2(g-h)$, and the voltage is covariant
as a single momentum.

A bridge has zero cycle column and a self-loop has zero
current. For any other graph a classical cubic with an
external slot has two incident edges. Orienting the path
coherently makes the cycle columns equal. Delete a third
column and subtract these two. Each copy of the cofactor
acquires one factor of the external momentum. For an external
slot of a positive-genus trace, its own constrained Taylor
condition holds along the linearly varying currents and
provides both zeros directly. At zero graph loops both ends
of the single edge are lower traces, so this also supplies
their zeros. No disjointness or generic-position assumption
on the positive-genus vertices is used.

Finally one may bound the extra cofactor by deleting a
largest-time edge. The denominator from its time is at
most $E$ on the unit simplex. Currents are convex averages
of tree currents and each potential is a sum of at most
$V-1$ drops. This leaves one absolute heat cofactor to
integrate. In its tree expansion a nonzero determinant
uses affinely independent omitted-edge indicators spanning
the hyperplane of total degree $h$. No proper nonempty
subset sum is constant there, so the bound on that subset
is strict in at least one tree. This gives the integrable
sector exponents in the
[current Jacobian calculation](../../explore/circuit-general/twistor-wheel-periods/README.md).
Local coefficients can be recovered by finite interpolation.

## Consistency and descendants

At arity $2g+5$ and genus $g$, one application of consistency
leaves the classical cubic variation of the first residual
and the free variation of the next one. A graph contraction
with any positive genus or a loop on this residual raises
the genus. A classical vertex of higher valence raises the
arity by more than one. On the transverse primary tests the
free term vanishes, so the first residual is a cycle in
the complex of the polynomial theorem. Subtracting its
trace primitive leaves a primary term zero on generic
transverse waves.

To check the use of the free resolution, fix the sums of
rank and level in the individual external slots. The total
homological length at defect level $l$ is $6+l$. The number
of independent momentum components is $5(2g+3+l)$, strictly
larger. Localizing off the origin splits the resolution
of one live leg after eliminating its momentum, leaving
independent resolutions on the other legs. Positive homology
and any primary torsion could therefore only occur at the
origin. The length inequality excludes both by the depth
argument. Each primitive has one higher level, rank lower
by one and one fewer derivative. At fixed genus its nonlinear
variation enters only at larger arity. Consequently choices
made in the positive-level lifting do not alter later primary
source calculations.

For one scalar mark the same check gives length $1+l$
against $5(r+2g+2+l)$, including $r=0,g=1$. The first
defect has one vector and $r+2g+2$ scalar factors. The
bivector identity makes the vector coefficient a horizontal
gradient plus $f\,du$. The two-vector identity forces
self-adjointness of the derivative of $f$ by testing the
two divergence-free vector fields generated by independent
scalar functions in one coordinate plane. The resulting
operator is the composition of the skew part with two
nonzero scalar first-order operators, so its vanishing
forces the skew part to vanish by principal symbols.
The Euler derivative of $uf/(r+2g+2)$ is then $f$. This
cancels the transverse marked defect, and the same free
resolution applies. Rank $6-5j$ excludes all residual
terms with $j\ge2$ scalar marks.

## Consequence for the bilinear mark

For $F_0$ one can choose **zero positive-genus primary term**
at every genus. Inductively only the classical bilinear
can occur at the marked primary vertex. On a positive-loop
graph its one internal end would be a bridge. With two
internal ends its injection is zero, so the two oriented
current columns are identical, even in the presence of
several higher-genus trace vertices. At zero loops only its
tree with the genus-$g$ trace remains. For vector slot $i$
each other scalar slot $j$ gives the same conserved trace
polynomial, times the singleton momentum. Their sum is
$$
              \sum_{j\ne i} p_j C^{(g)}=-p_i C^{(g)}.
$$
The tree is therefore longitudinal. It can be absorbed at
one descendant, and all higher levels follow as above.
This extends the bilinear calculation at genus three.

The conclusion is existence and uniqueness of the normalized
primary bulk trace in the specified local problem, together
with existence of simultaneous scalar lifts. Descendant
representatives are not fixed by that uniqueness statement.
This check uses effective consistency as in the lower-genus
argument and proves no identification with a worldsheet
normalization or a punctured theory.
