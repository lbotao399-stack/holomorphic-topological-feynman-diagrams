# Minimum cuts and exact support in the trivalent formula

The [three-point recursion](README.md) reduces the bare sixth-order
calculation for arbitrary rank to **1,303 trivalent graphs**. On
each we have a common measure and linear dependence on an inserted
velocity. The following ranks are exact **as functions of all positive
resistances on that graph**. No independence of integrals is used.

| Rank powers in the first detector | $N^2$ | $N^4$ | $N^6$ | Union |
|---|---:|---:|---:|---:|
| Nonzero graphs | 1,303 | 1,288 | 39 | 1,303 |

| Directions retained | Rank 1 | Rank 2 | Rank 3 | Rank 4 | Rank 5 | Rank 6 | Sum of ranks |
|---|---:|---:|---:|---:|---:|---:|---:|
| Three powers above | 32 | 1,239 | 32 | 0 | 0 | 0 | 2,606 |
| Both detectors, all powers | 9 | 188 | 141 | 705 | 240 | 20 | 4,948 |

In particular 2,606 scalar integrals in dimension 17 suffice for
the entire new bare part of (2) of the recursion. This count includes
the contributions of graphs from the original problem that have
already been integrated by other methods. The sum counts independent
directions separately on each trivalent graph. There may be more
relations after integration or between graphs.

## A minimum cut restriction

Here is a support theorem valid at every even loop number $h>0$.
It extends the [disk criterion](../planar/triangle/support.md)
without assuming a planar embedding. Attach the three external slots
to a common new cubic vertex, called the root. A region is the vertex
set on the side away from the root of a three-edge cut, excluding a
singleton and excluding the full side opposite the singleton root.
The region is taken with all its induced edges.

Only three-edge-connected completions are needed. Indeed we start
from a tight four-point graph with a chosen bivalent soft slot,
suppress it and attach the root. Any cut of at most two edges would
have a side away from the root containing at least two vertices.
Lift that side to the original graph by including the suppressed
vertex if both ends of its edge are present. Counting external
slots as outgoing, there are then at most three outgoing slots.
This contradicts [tightness](../census/README.md), which requires
at least four on every nonsingleton side of the original graph.
The argument also rules out loops and parallel edges of the
completed cubic graph at these sizes.

**Support theorem.** Allow any array of two-vectors $w_e$ in
place of $\lambda_e v$ in (3) of the recursion. The density is zero
if there is more than one region, or if any region has even loop
number. If there is exactly one region, only velocities on edges
strictly inside it can contribute. If it contains an original
external slot, only the components transverse to that slot's
momentum contribute.

Every region and its complement are connected, since otherwise
the cut would have at least six edges. The region of loop number
$r$ has $2r+1$ vertices and $3r$ edges. A proper region has at most
one external slot, since the opposite side with the root removed
would otherwise have at most one edge joining it to the region.
Three-edge minimum cuts with a common root are nested or disjoint.
Indeed for two overlapping incomparable sets the four cells are
nonempty. The cuts of the intersection and union each have size at
least three, and their sum is six minus twice the number of edges
joining the two differences. Thus that number is zero. The cuts
of the differences analogously exclude edges from intersection to
the outside of the union. The remaining graph on four cells is a
four-cycle of bundles, each cell of degree three. The original two
cuts require opposite bundles to sum to three, whereas the cell
degrees imply opposite bundles are equal. This is impossible.

We justify passing to generic momenta at each cut, starting with
any two independent prescribed external momenta. Contract the
region to a terminal. Every cut between it and the root has size
at least three. To recall the elementary path argument, assign unit
capacities to edges and send integral unit paths, cancelling reverse
traversals. Failure to augment before value three gives the reachable
set in the residual network with fewer than three outgoing edges.
Thus there are three edge-disjoint paths after removing cycles.
By cubicity they are internally vertex-disjoint, and use all the
root slots. Put resistance $\delta>0$ on those paths and throughout
the region, keeping other resistances one. Within the region route
the three incoming vectors on a tree. The trial energy is bounded
by a constant times $\delta$, hence so is the minimum energy. Currents
outside the indicated paths and region therefore tend to zero.
The three terminal currents tend, up to order and orientation, to
the prescribed ones. This argument allows a direct root edge as
one path. By rationality the cut currents span the plane on a dense
open set simultaneously at all cuts.

### The scale tangent

Take the cycle rows inside the region first. At a fixed metric
orthogonalize all remaining cycles against this inner block. In
these frozen coordinates the metric splits into the inner cycle
metric and the metric on the contracted graph with the region's
response added. Indeed, for each scalar current with prescribed
incoming values on the three cut flags, minimization inside
adds the unique harmonic extension. This is precisely the
orthogonal lifting of the outer cycles. The inner minimum energy
is a quadratic form on $s_1+s_2+s_3=0$, hence uniquely of the form
$\sum_i g_i s_i^2$ since the three squares are a basis. The three
real $g_i$ need no positivity assumption.

Infinitesimally scale all inner lengths at unit rate. Subtract
$g_i$ from the derivative of each available crossing length.
No resistance is needed for a flag going directly to the root,
since that current is prescribed and its energy constant in the
minimization. The inner harmonic extension is unchanged, and the
change in effective outer energy is constant at fixed external data.
Thus all physical currents are fixed. For this tangent $a$,
$$
 M=\begin{pmatrix}M_I&0\\0&M_O\end{pmatrix},
 \qquad dM(a)=\begin{pmatrix}M_I&0\\0&0\end{pmatrix}.            \tag{1}
$$
The tangent is nonzero modulo common scale, since both cycle
blocks are nonempty.

Allow a formal column $du$ for the variation in (3). At any
point extend the two blocks of $dY$ by $\dot Y\,du$. We can test
the resulting top form on the $3h$-dimensional space of projective
tangents plus this one column. If the $2h$ extended rows are
dependent there is nothing to prove. Otherwise restrict the Euler
form to their common kernel of dimension $h$. The tangent $a$
belongs to it. On that kernel a tangent $b$ with $du(b)=0$ fixes
every physical current to first order. In particular the inner
harmonic extension map is fixed to first order on the actual
two scalar terminal inputs. Since these span the balanced
three-terminal space, the whole map is fixed. It follows that
$dM(b)$ is block diagonal in the same frozen coordinates.

For more detail with a general column, let $P_e$ be the harmonic
momentum at the tail with the incoming convention in (3).
Differentiating the voltage equation and imposing the kernel
condition gives
$$
 C\operatorname{diag}(dt(b))P
       = -C\operatorname{diag}(t)w\,du(b).                         \tag{2}
$$
For its inner rows only the inner edges occur. If $w$ vanishes
there, the left side says that each physical inner scalar flow
is stationary as a harmonic extension **at fixed terminal inputs**.
This is just the differentiated inner voltage equation, since
the unknown change of the extension solves the invertible inner
cycle system. Thus the mixed block of $dM(b)$ vanishes for all
such $b$, including with $du(b)\ne0$. If there is one external
slot in the region and all inner $w_e$ are parallel to its
momentum, apply a linear functional killing that momentum to (2).
The two remaining terminal inputs then give a nonzero balanced
pair. This one pair already spans the inputs of all outer cycles
at the cut, since no cycle current passes through an external flag.
The mixed block again vanishes. This proves the two velocity
restrictions because the expression is linear in $w$.

In general, by (1) the curvature matrix
$dM\,M^{-1}\wedge dM$ on $(a,b)$ has only off-diagonal blocks
and vanishes for $du(b)=0$. Two distinct regions have independent
scale tangents modulo common scaling. The endomorphism
$M^{-1}dM(a)$ is identity on the inner cycles and zero on their
orthogonal complement. For nested regions these subspaces are
strictly nested. For disjoint regions they are orthogonal and
their sum is proper, since contracting both still leaves a
three-edge-connected cubic graph with at least the root and two
other vertices, hence at least four. Thus no nonzero combination
of the two endomorphisms is scalar. Both tangents would have to
pair with the single $du$ direction in the Pfaffian, giving zero.
With one region the scale pairing consumes one row from each block.
All other pairings may be evaluated in $\ker du$, so both block
sizes must be odd. This proves the theorem on the dense set and
then everywhere by regularity.

### A second zero test

Direct a group of equal cycle columns in the same direction.
Differences of their physical momenta are constant in the
resistances, obtained from the particular routing since cycle
terms cancel. Vary the length of one edge up and another down
at equal rate. This tangent kills $dM$, and its $dY$ is
$-M^{-1}C_e$ times the difference of the two momenta. In (3) a
velocity on any member along this difference therefore gives
zero. Indeed the extra column is a multiple of the column of an
ordinary tangent, including the metric rows, so the extended top
form vanishes. Three equal columns with independent differences
remove both components on all three edges. The same argument
works for opposite columns after reversing the relevant momenta.
For a single region it suffices to use groups of edges inside it.

## Explicit six-loop formula

To generate the 1,303 rows, run from this directory

~~~sh
python3 -B soft.py --rows /tmp/cartan-six.jsonl | cmp - soft.json
~~~

Each line is $[j,g,m,D,W]$. The index $j$ is the zero-based order
among all 2,148 representatives. Use the 15 directed core edges
of core $g$ from the [original census](../census/receipt_10.json).
Subdivide them in order with $m_i$ marks on edge $i$, assigning
vertices 10,11,12 in order, directed along the path. Give these
vertices the momenta $(1,0),(0,1),(-1,-1)$, respectively. Order
all 18 edges along the paths. Use incoming tail momenta, and a
cycle basis with positive incidence determinant. For a power $d$
the value $W[d]$ is a flat list of 18 consecutive pairs. Use
these as the $w_e$ of (3), with missing powers giving zero. Then
$$
 [N^d]U_{6,6}^{(i)}
  =\frac{1}{\pi^3}\sum_{[j,g,m,D,W]}\frac1D
      \int\rho_6\wedge\iota_{\dot Y(W[d])}\Theta_6 ,
 \qquad
 i=\begin{cases}1&d\text{ even},\\2&d\text{ odd} .\end{cases}   \tag{3}
$$
No additional sign or automorphism divisor enters (3).
Equivalently one can use outgoing tail currents solving positive
incidence against the prescribed momenta, reversing the sign of
$\dot Y$ too. Both holomorphic blocks then have their signs reversed
in every row.

### Recovering the signed rows

Use every graph of [the original list](../census/graphs_10.json)
and every one of its four possible soft labels. Take the negative
derivative in the [soft-leg proof](README.md#proof-by-one-soft-external-leg),
using the [signed colour archive](../census/six_loop_colors.json)
which already contains the half-edge permutation. If $w$ sends
the four ordered marks to the four labels $H,X_0,X_1,X_2$ numbered
$0,1,2,3$, include $\operatorname{sgn}w$ from alternation.
The partner of $H$ is $X_1$ across the cyclic trace for the first
detector, and $X_0$ in the paired trace for the second. Exactly
one directed cyclic trace survives and its value is one.
The two reverse coefficients agree. For a paired trace the only
surviving matching also has value one. This explains the matching
lookup in `vector` and `velocities`.

Suppress the soft vertex and minimize the sorted triples of
endpoints and mark count over the core automorphism group.
Retain every realizing transport including switches of equal
parallel paths. Their number $a$ depends only on the representative,
since they are all isomorphisms between the two graphs. Average
over them. If $p,q$ are the two assigned momenta at the first two
marks in representative order, the full change from the fixed
momenta is the matrix with columns $p,q$. Its determinant is
$\pm1$ so the sixth determinant power is one. The assigned
velocity $v$ at the split edge is thus replaced by
$([v,q],[p,v])/[p,q]$.

The remaining sign equals the sign of the permutation of the
14 vertices into representative order with the suppressed vertex
last, times $(-1)$ for each reversed segment of the **original**
19. To see this, reorder and reorient the split graph first.
A vertex permutation acts through the reduced incidence determinant,
and reversing an edge has the same sign cost. An edge permutation
acts twice, on the determinant sign and the projective orientation.
At the split the repeated cycle column has determinant ratio $-2$
as in the soft-leg proof after moving the two segments to the end.
The negative derivative, the final-fraction insertion sign and
the minus in (3) of that proof cancel this sign. Thus if a path is
reversed one must count its full length after suppression plus one
if it bore the soft vertex. The script uses $D=16a$ and includes
$16/|\operatorname{Aut}|$ of the original graph in $W$, integral
for all 4,420 graphs.

### Exhaustive support and rank check

The 17,680 suppressions give 2,148 representatives. For $r=1,\ldots,5$
the code tests every subset of $2r+1$ vertices away from the root
for exactly $3r$ internal edges. The cut theorem removes 758
representatives with multiple regions and 80 with a single region
of even loop number. For the others restrict velocities to the
region if any, discard the redundant components proved above,
and take rational column ranks. Seven more graphs vanish at
this step.

For the lower bounds, [soft.py](soft.py) uses the original
[exterior calculation](../color-spans/values.cpp) with the
[trivalent driver](soft_main.cpp). At seven positive integer
resistance settings per graph it uses a zero cycle column for
the extra direction, so $dM$ vanishes there. With outgoing tail
currents the ordinary holomorphic rows after multiplication by
$-M$ are $C\operatorname{diag}(y)dt$. The inserted column in
these same rows is $-\sum_e C_e t_e w_e$. The last actual edge
is omitted with sign $(-1)^{17}$. The seven tests evaluate every
unreduced velocity vector, omitting only the common square root
and other nonzero constants. All pivots are units modulo
$1,000,000,007$. The resulting field ranks match the rational
upper bounds on every representative for both sets of powers in
the table, and likewise for every single power. The
[receipt](soft.json) records the hashes of the exact row stream
and the evaluation stream. These tests prove nonvanishing of
densities where asserted. They do not evaluate the integrals
or assert that a modular zero implies an exact zero.

## Checking the sign by interpolation in the four-point graphs

[soft_check.py](soft_check.py) keeps the original 19 edges and
uses a fresh fundamental tree in reverse order. For each of
22,902 transports to the 2,148 representatives it assigns the
actual original lengths from the first positive test point,
splitting the chosen total in proportions $1/3,2/3$. The
positive Jacobian of the split is that total. No additional
orientation correction is used on this side. If $P(x)$ is
the raw four-point density with soft momentum $xv$ and one other
momentum adjusted by $-xv$, it has degree at most six, since only
one of the two blocks of six rows changes for a coordinate
velocity. The code checks $P(0)=0$ and calculates
$$
 -60 P'(0)=-360P(1)+450P(2)-400P(3)+225P(4)-72P(5)+10P(6).
$$
For each assignment of the three hard labels to the representative
slots the first detector's velocity is the momentum at the slot of
$X_0$ and the second detector's is minus the momentum at the slot of
$X_1$, after changing back to the fixed momenta. Both are linear
combinations of the coordinate velocities. The program tests
the oriented cyclic and paired products by their actual adjacency
in the trace strings. All 320,628 evaluations use the same prime
as above. The resulting signed sums agree with the direct
trivalent calculation for every graph and every rank power,
including the terms omitted by the cut argument. The
[recorded test](soft_check.json) takes the inner derivative of
the original density, before integrated vanishing or shifts
between powers.

~~~sh
python3 -B soft_check.py | cmp - soft_check.json
~~~
