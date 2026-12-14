# Ten simultaneous marked networks on the complete five-vertex core

Choose **any** of the [54 subdivisions](../README.md), including any
labelling. Independently replace **every** chain of length $d$ by a
two-terminal series–parallel network of $3r+d$ edges and $r$ loops,
using the [admissibility test](README.md#effective-lengths).
Prescribe a finite list of original edges in the new graph, with
any repetitions. The rational span of the pure holomorphic periods
at zero displacement over rational balanced sources and component
lists is precisely
$$
                   \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$
This includes the bare integral on every one of these graphs.
The sources may be restricted to have every three rows independent.

The same conclusion holds for a **fixed component list** under
the following conditions. They can be used together.

* Marked networks with disjoint sets of components are unrestricted.
  Within one network different marks may coincide in edge or component.
* Any number of additional marked networks can each be split in series,
  with all their marks on just one side of their respective split.
  On these networks components may be arbitrary and coincide with
  any others. A split inside an unreplaced chain suffices.
  Equation (8) below also permits marks on both sides when
  their components admit the stated common specialization.

For example, the representative with lengths $(1,2,2,2,2,2,2,2,2,2)$
allows a common component on **all ten** chains, marking one chosen
segment on each of the nine long chains any number of times and
marking the short one arbitrarily. The three-period conclusion
persists after arbitrary admissible replacements of all nineteen
individual segments by networks of effective length one.

The scalar inclusion is [known](../../../six-loop-source-polynomials/dipole.md).
The new step for the reverse inclusion is local. It applies even on
graphs for which the bare periods fail to exhaust the marked span.

## The general span identity

Use $H\ge2$ holomorphic components. Start from a loopless connected
core with at least two edges, no bridges and $n$ cycles. Allow
parallel edges. Give each edge $e$ a length $1\le d_e\le H$, such
that the graph with these chain lengths is admissible and
$\sum_e d_e=nH+1$. Independently replace these chains by admissible
networks, with $r_e$ added loops each. Prescribe the measured edges
in each network, say $m_e$ marks in it. Directions range freely
unless stated otherwise. Spans below always allow all balanced
rational sources.

**Theorem.** The span after replacement equals the span on the
original chains with $r_e+m_e$ measurements in each, even if these
parent measurements must all use the first segment of their chain.
It contains the bare parent span. It contains that bare span also
for a prescribed component list satisfying the conditions above.

The dimension and admissibility hypotheses persist under partial
replacements by the [effective length argument](README.md#effective-lengths).
All finite coefficient extractions, derivatives and evaluations at
special assignments below preserve rational spans. Indeed the
integrated expressions are polynomials with real coefficients.
Use rational interpolation, both for membership of coefficients in
the span and to justify moving extraction through the integral at
finite degree. Absolute convergence follows from the
[tree expansion](../../../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals).
Any fixed nonempty Zariski open condition defined by finitely many
nonzero polynomials on the balanced source space can be imposed by
the same interpolation. For the complete graph application this
includes all triple tests, since a fourth vertex can absorb the
balance of any three independent rows.

## 1. The first degree in each junction

Orient networks from input to output. Fixed signs from these
orientations, cycle coordinates and orders can be kept throughout
and do not affect the spans. Put independent vector sources
$v_{ej}$ at the $d_e-1$ junctions of each parent chain and compensate
them at its output. Take the coefficient linear in each junction
parameter, multiplying $v_{ej}$ by that parameter. Let $s$ denote
the balanced sources on the core before compensation. Write $R_e$
for total resistance, $g_e=1/R_e$ for conductance, and $Y_e$ for
the core current due to $s$.

By the [chain determinant](../../../series-fibres/DERIVATION.md)
this coefficient uses the fixed columns $v_{ej}\otimes C_e$ and
the averaged columns $Y_e\otimes C_e$, omitting one averaged
column on a chart fixing its resistance to one. Here $C_e$ is
the cycle column, with component index first in the tensor.
The determinant is divided by $U^H$, where $U$ is the core sum
of products of omitted resistances over spanning trees.
Each chain contributes the Jacobian and simplex volume
$R_e^{d_e-1}/(d_e-1)!$. Every marked segment of $e$ reads the same
$Y_e$ in this coefficient. Denote its integral with a monomial
$W$ in the currents by $P[W]$, leaving the $s,v$ arguments implicit.

Two facts will matter. First, the choice of omitted column can
always be made away from any one designated chain. Thus its
junction vectors enter alternately with $Y_e$. Second,
at nonzero junction parameters the exact answer uses this same
determinant with a shift of $s$ by
$\sum_{e,j} b_e\sigma_{ej}v_{ej}$, where $b_e$ puts $+1,-1$
at the input and output of $e$. Here $\sigma_{ej}$ is the
resistance fraction after junction $j$. At this shifted source,
add $\sum_j(\mathbf1_{j<k}-\sigma_{ej})v_{ej}$ to $Y_e$ for a
reading at segment $k$ counted from one. These shifts are
independent of $R$. Simplex averages of all their coefficients
are rational.

## 2. Removing one reading on a specified chain

Let $\partial_{e,a}$ shift the core sources by $b_e$ in component
$a$ and differentiate at zero shift. For a monomial with $k_e$
readings on $e$,
$$
 \boxed{\displaystyle
 \sum_{a=1}^H\partial_{e,a}P[Y_e^aW]=(H-d_e+1+k_e)P[W].}       \tag{1}
$$
In particular the span for any word with free directions contains
the span for each shorter subword, keeping all other edges.
By the preceding shifts this also proves that the full marked
parent span is exactly the first-degree span at that same list
of chain multiplicities.

To prove (1), scale $g_e$ by $c>0$ in a chart fixed away from $e$
and change $s$ to
$$
                         s+(c-1)b_eY_e.                          \tag{2}
$$
The potentials are unchanged. Only $Y_e$ changes, becoming
$cY_e$. Let $\rho$ be its scalar response to the unit terminal
dipole. The source Jacobian on the balanced space is
$(1+(c-1)\rho)^H$ by the rank-one determinant formula.
The tree sum $U$ scales by $(1+(c-1)\rho)/c$ since $\rho$
is the probability of including $e$. The column $Y_e$ contributes
$c$, the radial measure $R_e^{d_e-1}dR_e$ contributes $c^{-d_e}$
and $W$ contributes $c^{k_e}$. Thus after combining the source
and resistance Jacobians the multiplier is $c^{H-d_e+1+k_e}$.

Pair $P[W]$ with a smooth compactly supported function of $s$.
Changing both variables by (2) and the indicated conductance
scaling leaves the pairing invariant, with the test evaluated
at the shifted argument on the right. Differentiate at one
and integrate by parts in $s$. The spanning-tree formula
bounds the currents uniformly on bounded source sets. The inverse
change has the same formula with reciprocal scale, so the supports
stay uniformly bounded near one. The polynomial density on each
such bounded set is dominated by an integrable function by finite
interpolation at fixed sources. This justifies differentiation and
proves (1) as an identity of polynomials. When $d_e=1$ this
removes a reading on an individual original edge without summing
over edges or requiring any dipole among the assigned sources.

## 3. Which covectors suffice

Write the added $r_e$ readings as $\ell_e(Y_e)^{r_e}$ with
independently varying rational covectors $\ell_e$. The other
$m_e$ readings are unchanged. For the first-degree coefficient
it suffices to know the values with
$$
                           \ell_e(v_{ej})=0\quad\text{for all }j.   \tag{3}
$$
Indeed fix one $e$, write $p=d_e-1$, and view the expression as a
$p$-form $T(\ell)$ on junction vectors, homogeneous of degree $r_e$
in the covector $\ell=\ell_e$. In a component basis $u_a$, put
$\delta=\sum_a\iota_{u_a}\partial_{\ell_a}$, with $\iota$ contraction
in the first alternating slot. Then $\delta T=0$. Each term would
insert $Y_e$ in a junction slot of a determinant already containing
the identical averaged column there. The elementary exterior identity is
$$
 \delta(\ell\wedge T)+\ell\wedge\delta T=(H-p+r_e)T.               \tag{4}
$$
It follows by the product rule and the Euler identity for homogeneous
polynomials. The form $\ell\wedge T$ is completely known from
(3). For $\ell\ne0$ take one vector with value one and all others
in its kernel. These evaluations determine the form by alternation.
Polynomial interpolation then gives (4) over the rationals.
The argument includes $p=0$, and one may restrict the junction
vectors in (3) to independent tuples. Applying (4) on each chain
and polarizing recovers all added readings.

## 4. Replacing every chain

Use the [local network coordinates](README.md#local-coordinates-and-extraction)
simultaneously. For clarity write $I$ for the current entering a
node, $U_*$ for its voltage drop divided by equivalent resistance
minus $I$, and $S$ for its internal source sum. These shifts
depend only on the sources and internal shares. At a series node
of left resistance fraction $\tau$, junction source $J$ and children
$A,B$, and at a parallel node of left conductance fraction $\rho$,
respectively, the recursions are
$$
 U_*=\tau U_A+(1-\tau)(U_B+S_A+J),\qquad
 U_*=U_A+U_B,\quad I_A=\rho(I+U_*)-U_A.
$$
They start at zero shift on leaves. Use exterior chord currents
and a left incoming current at each parallel node. The integer
circulation coordinates are unimodular by routing a given input
on one branch and adding a free circulation for its split.
Subtract $\rho\,dI$ from the parallel rows, giving
$$
            (I+U_*)\,d\rho-(1-\rho)dU_A+\rho\,dU_B .             \tag{5}
$$
This uses earlier currents only. It makes these rows independent of
all exterior resistance differentials.

The degree using each series junction once is the lowest possible
simultaneous degree. Each series column in the volume determinant
needs a source at that junction or strictly below it. Consequently
for the square-free coefficient it uses its own source, starting
with the deepest junctions. All remaining columns and readings
then see zero internal sources. In (5) the first term is the root
current $Y_e$ times the product of parallel shares on the path
to that node, times $d\rho$.

Choose a determinant-one basis per network with first coordinate
$\ell_e$ and the junction vectors from (3) among the remaining
basis directions. When $p=H-1$ one junction vector may need
rescaling by a nonzero rational number. Its scalar can always be
restored by multilinearity. This basis is used within the network,
leaving all exterior coordinates in the original basis. Assign
the $p$ vectors downwards by the disjoint series sets and overlapping
parallel sets of the [local determinant](README.md#the-local-determinant).
The first parallel rows force the $d\rho$ terms. All surviving
series columns have the same factors as in that determinant,
independently on each network. This yields, up to a fixed sign,
$$
 \left(\prod_e B_e\right)
       P\left[\prod_e\ell_e(Y_e)^{r_e}\ W\right],               \tag{6}
$$
where $W$ uses the original measured components on their core edges.
For each network the factor is
$$
 B_e=(d_e-1)!
    \prod_{\rm series} B(a,b)
    \prod_{\rm parallel}
       B(H-a+1+r_A+m_A,\ H-b+1+r_B+m_B).                         \tag{7}
$$
Here $a,b$ are child lengths and $r_A,m_A$ count loops and
marks in the left child, likewise on the right. The beta factor
is $B(a,b)=(a-1)!(b-1)!/(a+b-1)!$.
In series the powers of the two shares are $a-1,b-1$ from the
free child shifts. In parallel a transverse direction present
in only one child gives the opposite share and a common one gives
a unit determinant. This yields powers $H-a,H-b$, with the
remaining powers counted once for each parallel descendant and
mark in the indicated branch. The leading factorial removes the
parent simplex volume. Every factor is a nonzero rational.
Thus (4) proves the lower inclusion, with the original measured
directions even held fixed.

For the converse keep the internal sources arbitrary. The core
electrical current is evaluated at $s+\sum_e b_e U_{*,e}$, with
each network's source sum compensated at its output. Its incoming
current is this electrical current minus $U_{*,e}$. Every reading
is therefore affine in the shifted core current of its edge.
Expand the determinant using (5). In network $e$ there are
$Hr_e+d_e-1$ internal coordinates and $Hr_e$ parallel rows.
The latter use only that network's coordinates, so exactly
$d_e-1$ internal columns there must be used by the exterior rows.

In those remaining columns the derivative of the exterior currents
is the response to $b_e\,dU_{*,e}$ minus the current $dU_{*,e}$
on the edge itself. This is exactly the chain response for one
junction vector in fraction coordinates, by the formula in §1.
The exterior resistance columns simply differentiate at fixed
shift. Thus each such minor gives the parent first-degree
determinant at the shifted sources and those $d_e-1$ vectors,
with its constant simplex factors restored as needed.
Each $d\rho$ can supply at most one factor of the shifted current
from (5), and there are $r_e$ such columns. All other coefficients
are polynomials in internal shares and sources by the recursions.
Integration over the independent unit intervals now uses rational
moments of polynomials with coefficients in parent spans of
subwords of multiplicities $r_e+m_e$. This expansion is separately
integrable by the parent bounds and finite interpolation at fixed
shifted sources and vectors. Apply (1) to recover the asserted
equality of spans.

## 5. Fixed component lists including coincidences

For components used in only one network each, use covariance under
a common invertible rational change of source coordinates. After
dividing by the determinant of the change to power $n+\sum_e r_e$,
the measured covectors become the rows of that change. By
interpolation one may use **arbitrary** rows. This follows from
density of the invertible matrices and polynomial dependence.
Within each network make all those rows equal to an independently
chosen covector. Equation (6), then (4) and polarization, allow
every symmetric moment of $Y_e$. This suffices since placement
within the chain no longer matters in $P$.

For coincidences between different networks suppose some marked
networks each admit a series split into two subnetworks of
effective lengths $a,b$, with $u,v$ marks. In each such network
require every coefficient of the following polynomial, from zero
to degree $u+v$, to be nonzero:
$$
 \int_0^1 \tau^{a-1}(1-\tau)^{b-1}
              (1-(1-\tau)x)^u(1+\tau x)^v\,d\tau.               \tag{8}
$$
This includes every split with $uv=0$. The remaining marked
networks must have pairwise disjoint sets of components.
When a tested split has marks on **both** sides, make one extra
requirement. Identify the labels used on that network, taking
the transitive closure for all such splits. No resulting class
may meet two of the remaining marked networks. Splits with
$uv=0$ require no such identification. By the same covariance
we can therefore take independent common covectors on the
remaining marked networks, and one common covector per two-sided
test, possibly coinciding with others.

For one tested split retain its joining vertex as a core vertex,
so the two sides are separate networks. The new core with lengths
$a,b$ in those slots has the same parent chain after subdivision.
Apply (6) and (4) to all networks and remove all the $r_e$ extra
readings by (1). This works for any fixed readings and covectors.
The joining source $h$ is an arbitrary vector and remains a variable
in this extracted polynomial. Regroup the two simple chains.
With $\tau$ the resistance fraction on the left, the two simplex
Jacobians give the beta weight in (8) up to a nonzero rational
constant. This is the usual grouping of fractions in a simplex.
The new joining column in the unsplit determinant is $h$.
The core argument shifts by $(1-\tau)b_e h$ and the two readings
are now $Y_e-(1-\tau)h$ and $Y_e+\tau h$, respectively.
Here $Y_e$ uses the shifted argument. All other junction vectors
and all other marks are untouched except for the argument shift.

For a common measured covector $\xi$ on the split, the coefficient
using $h$ once recovers the unsplit moment of $\xi(Y_e)^{u+v}$.
Suppose the moments with fewer than $j$ readings removed have been
recovered as polynomials for **all** external sources and joining
vectors. In degree $1+j$ subtract their complete shifted
contributions, integrating polynomials in $\tau$. What remains
is the moment with $j$ readings removed multiplied by
$\xi(h)^j$ and coefficient $[x^j]$ of (8), up to the same
normalization. This determines the moment by polynomial
interpolation. At $j=u+v$ it has no marks on this network.
The procedure may be iterated on the other tested splits.

If all marks are on the left one can instead keep arbitrary
covectors $\xi_i$. At degree $1+j$ recover the **whole** coefficient
of $x^j$ using the insertion
$\prod_i(\xi_i(Y_e)+x\xi_i(h))$. The common multiplier of this
coefficient under the integral is $(-(1-\tau))^j$.
Hence the same subtraction works even with different covectors.
At top degree divide by $\prod_i\xi_i(h)$ on the dense set where
it is nonzero. The right-only case uses $\tau^j$.
All recoveries leave the remaining covectors independent once
the tested marks have been removed. Polarize and use (1) to
obtain the bare span. This proves the fixed-list claims, including
the stated all-ten example. The beta test is sufficient only.
For $a=b=1$ and $u=v=1$ its linear coefficient is zero.

For the complete five-vertex application the
[54 first-degree determinants](../README.md#the-three-simultaneous-witnesses)
have full rank over the rationals. Those computations take precisely
the lowest junction degree by dividing by the prime to the ninth
power before reduction. They furnish the required parent lower bound.
Together with the scalar inclusion this proves equality and uses
no arithmetic independence conjecture.


For three components the
[independent split calculation](../../../../../notes/reviews/2026-12-14-simultaneous.md)
makes the two-sided case explicit. With $u,v>0$ the split
$a=b=1$ fails the test. For $a=2,b=1$ the condition is exactly
$u=1$, and the reflected statement holds for $a=1,b=2$.
No necessity of the test for full rank is claimed.

## Direct checks

[Replay](simultaneous.py) · [Exact residues](simultaneous.json)

Use modulus $1000003$ and the 54 length lists in the parent
receipt. Check each recorded determinant from its three rows.
For every parent replace the ten chains in parallel pairs whose
branch lengths are $(2,2),(2,3),(3,3)$ according to parent length
one, two or three. Use three sets of sources, shares and marks.
Each original child has 49 edges and 16 loops. Each network has
one to three marks. At total resistance $R$ and left conductance
share $\rho$, the branch totals are $R/\rho$ and $R/(1-\rho)$.
The Jacobian of the pair is $R/(\rho^2(1-\rho)^2)$ times the two
ordinary simplex Jacobians. This is also the projective change
on fixing one effective total to one, by contraction with the
Euler vector on all times.

The replay solves the grounded Laplacians of the unsuppressed
parent and child. It scales every junction source by a common
parameter and interpolates the full marked cofactors using
$3n+m+1$ evaluations for $n$ loops and $m$ marks. In these graphs
the internal junctions are on simple paths, so their differences
supply separate factors even with this common parameter.
The 14,256 full determinants give zero below the prescribed degree.
At the prescribed degree the ratio, before integrating fractions,
is the product of the ten factors
$$
 \rho^{3-a+m_A}(1-\rho)^{3-b+m_B}\,\ell_e(Y_e)
$$
up to the current-volume orientation sign, constant for each
combinatorial pair over its three tests. The parent in this test
carries the same readings, using the common currents at lowest
degree. The replay also tests the finite scaling and source Jacobian
in §2 on 1,620 assignments, including the resistance differential.
These are checks of the transformations, independent of the proof of
the period span.

~~~sh
python3 -B simultaneous.py | cmp - simultaneous.json
~~~
