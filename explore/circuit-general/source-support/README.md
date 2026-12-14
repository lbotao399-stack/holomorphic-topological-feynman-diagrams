# How few edges can carry the sources?

Fix the loop number $n\ge1$, holomorphic dimension $H\ge2$, and
$1\le k\le H$. Consider connected purely holomorphic graphs with
$nH+1$ edges and balanced sources. To **route** $k$ independent
source components on $s$ edges means to realize them as divergences
of $k$ flows supported on the same set of $s$ edges. Constant
invertible changes of source basis are allowed. These routing flows
need only satisfy conservation.

**The minimum possible $s$ for a nonzero bare integral is**
$$
 \boxed{\begin{cases}
 k,&n=1,\\
 \max\{k,(k-3)n+4\},&n\ge2 .
 \end{cases}} \tag{1}
$$
The minimum is attained with integer sources, on simple admissible
graphs with nonvanishing current Jacobian at **every** positive
resistance. Below this minimum the entire oriented density vanishes,
hence so does every original current insertion. In particular,
for $n\ge2$ **three simultaneous independent edge dipoles always
give zero**, even when the remaining source components are free.
For two such dipoles we give nonzero examples at every loop order,
including a closed formula for all four endpoint current moments in
dimension two.

For insertions involving arbitrary original edges the
[conductance identities](words.md) eliminate every direct dipole
factor in any order. The [independent check](../../../notes/reviews/2026-12-13-source-words.md)
covers the dimension formula and all 8,680 tested physical moments.

## First nonzero words

In dimension two [diamonds](diamonds.md) give exact first length $m$
at $2m$ loops and a criterion for any prescribed list of directions.
The [shared edge formula](glue.md) determines full spans by products
in every dimension. At $3m$ loops the [independent calculation](../../../notes/reviews/2026-12-13-glue.md)
realizes every first length from half the number of blocks rounded
up to the full count. Already at that length the integrated words
over the indicated sources span all powers of $\zeta(3)$ through $m$.

The [entire shortest tensor](mixed.md) on diamonds has its first
cancellation at 26 loops, with infinitely many examples and an
[independent interval test](../../../notes/reviews/2026-12-13-mixed-diamonds.md).
On the shared tetrahedra [one fixed integer source](fixed.md)
already attains all powers at length $m$ for every $m$.
See the [independent computation](../../../notes/reviews/2026-12-13-fixed-branch.md).

## Prescribed sources and six-loop coverage

The [finite completion test](universal.md) decides whether given balanced
charges can be extended to give a nonzero integrated current word.
An [independent construction](../../../notes/reviews/2026-12-13-universal-frame.md)
uses cycle bases. [One prescribed charge](../../../notes/reviews/2026-12-13-plane-rigidity.md)
always extends on an admissible graph if it is nonzero.
[Two prescribed charges](../../../notes/reviews/2026-12-13-theta-charge.md)
can require nonuniform conductances even to detect the first nonzero moment.

On 76 simple three-connected six-loop cores the
[common source calculation](../../../notes/reviews/2026-12-13-source-support-weight.md)
and [independent enumeration](../../../notes/reviews/2026-12-13-spatial-cores.md)
give physical witnesses and an upper bound on the first nonzero word length.
Deleting two hubs gives ordinary multiple zeta values for every finite
word on 30 cores. [Moving the three terminals](changing.md) reaches
46, with an [independent calculation](../../../notes/reviews/2026-12-13-changing.md).
[Seven ordered integrations](orders.md) bring the union to 53.
[Signed alphabets](signed_orders.md) give five more nonplanar cores
with alternating Euler sums of weight at most seven or nine.
See the [independent order calculation](../../../notes/reviews/2026-12-13-orders.md).
On the pentagonal prism, [two heavy faces](prism.md) and the
[adjacent-square calculation](../../../notes/reviews/2026-12-13-prism.md)
give weight bounds for further bare and first moments. This covers
specified placements on core 75. Its general period bound stays open.

The [sharp first-word theorem](minimal.md) gives a family whose
first nonzero inserted integral requires exactly one current per loop.
A matching decides every list of directions. An [independent calculation](../../../notes/reviews/2026-12-13-minimal-words.md)
checks the signed numbers and tests a smaller set of placements.
The [local obstruction](subsets.md) determines vanishing orders
and accounts for all 25 zero frames among the 625 historical plane
and twistor examples. The [second derivation](../../../notes/reviews/2026-12-13-subsets.md)
strengthens the coefficient bound and transfers current minors.

## Why a small support forces a zero

Use the [cycle conventions](../../../code/htk/CONVENTIONS.md).
Let $C$ be the $n$ by $nH+1$ cycle matrix, $t$ the positive
resistances, $F$ any matrix of routing flows and $Y$ the electrical
currents with the same divergences. Put
$$
 M=C\operatorname{diag}(t)C^{\mathsf T},\qquad
 U=\det M,\qquad Y=F+C^{\mathsf T}A,\qquad
 A=-M^{-1}C\operatorname{diag}(t)F.
$$
For a nonzero density the columns $C_e\otimes Y_e$ must have rank
$nH$, with $C_e$ a cycle column and $Y_e$ the vector of currents on
edge $e$. Their relation with coefficients $t_e$ then spans the
kernel, so **every proper subset is independent**. In particular
there are no bridges. Conversely, full rank at a positive point
implies the strict subgraph inequalities. For a nonempty proper
edge set $J$, the cycle columns outside $J$ have rank $n-n_J$
where $n_J$ is the number of independent cycles in $J$. Hence
$nH+1-|J|\le H(n-n_J)$, or $|J|>Hn_J$.
The [convergence theorem](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
then applies.

For $n\ge2$, suppress every bivalent path. The core has at most
$2n-2$ vertices by the degree sum and thus at most $3n-3$ edges.
Along a suppressed path all cycle columns agree up to sign.
Outside the $s$ marked edges the first $k$ components of $Y_e$
are $C_e^{\mathsf T}$ times the first $k$ columns of $A$.
Their contributions to the volume matrix are therefore linear
images of $C_e C_e^{\mathsf T}$, with rank at most $3n-3$.
The other components add at most $n(H-k)$ to the rank. It follows
that
$$
 nH+1-s\le 3n-3+n(H-k).
$$
Also $s\ge k$ by independence of the routed sources. This proves the
lower bound, including $n=1$ where only the latter inequality is
needed. This argument is related to the
[resistance variation test](../fiveloop/source_rank/README.md).
Here the estimate is uniform over all graphs, flow choices and
unrestricted source components.

## Dimension two and all endpoint moments

Take vertices $0,\ldots,n+1$. Order first the path edges
$j\to j+1$ and then the skips $j\to j+2$, each group by increasing
$j$. Put a unit dipole in the first direction on the first path
edge and a unit dipole in the second on the last path edge. Denote
the currents on these two edges, in that order, by the rows of
$$
 \begin{pmatrix}a&l\\r&b\end{pmatrix}.
$$
With $K_n$ the oriented integral,
$$
 K_n[l^i r^j]=
 \frac{(-1)^{n(i+j)} i!(i+1)!\,j!(j+1)!}
 {(n+i)!(n+j)!(n+1+i+j)!},\qquad
 K_n[1]=\frac{1}{n!^2(n+1)!}.                                    \tag{2}
$$
The [single sum](../../../notes/reviews/2026-12-13-dipole-determinant.md)
with $p=n+2+i+j$, $u=2+i$, $v=2+j$ now gives all
$K_n[a^m b^k l^i r^j]$ by substituting (2) for each cross moment.

For one loop take resistance fractions $u,v$ on the two path
edges. The currents are $1-u,1-v,-v,-u$ in order $a,b,l,r$,
and the oriented density is $du\,dv$ on $u,v>0$, $u+v<1$.
This gives (2). For the step from $n-1$ to $n$ denote parent
currents by a subscript $*$. Replace the resistance $R$ on the
last parent path edge by three resistances in order
on the old edge, the new path edge and the new skip.
$$
 \frac{R}{y},\qquad \frac{xR}{1-y},\qquad
 \frac{(1-x)R}{1-y},\qquad 0<x,y<1 .
$$
These coordinates cover all positive lengths uniquely, with
$x$ the series fraction of the new path edge and $y$ the parallel
conductance share of the old edge. In the parent the second source
is now $-x$ times the previous dipole. The new skip carries
$(1-y)(r_*,-x b_*)+(0,x)$, by conservation and equal voltage.
Thus
$$
 a=a_*,\quad l=-x l_*,\quad r=-(1-y)r_*,
 \quad b=1-x+x(1-y)b_*.
$$

The density in the parent coordinates and $dx\,dy$ is the parent
density times $x^{n-1}y|r_*|$. To check the sign, use the path as
tree and the skips as chords. In component-first order the oriented
form equals the wedge of the chord current differentials. Indeed
differentiating the voltage equations gives $-M^{-1}$ in each
of the two blocks, with positive product determinant $U^{-2}$.
Extracting the two new chord rows to the end contributes
$(-1)^{n-1}$. The old second-component rows contribute $(-x)^{n-1}$.
Keeping all transformed old chord currents fixed, the derivative
of the last parent tree current in the second direction with respect
to $x$ is $-1$ by conservation. The two new rows against $x,y$
therefore have determinant $y r_*$. The resistance coordinate
change has absolute Jacobian $R^2/(y^2(1-y)^3)$ and sign
$(-1)^{n-1}$, from moving the new path edge over all old skips.
The same sign holds after contraction with the radial field. Since
$r_*$ has sign $(-1)^{n-1}$, the resulting multiplier is positive.

It follows in particular that the density never vanishes.
For $l^i r^j$ the absolute multiplier on the parent moment with
powers $i,j+1$ integrates to
$$
 \int_0^1 x^{n-1+i}\,dx\int_0^1 y(1-y)^j\,dy
 =\frac{1}{(n+i)(j+1)(j+2)}.
$$
The sign follows from the two cross recursions. This proves (2)
by induction.

## Dimension three with four marked edges

For $n\ge2$ put $d=n-1$. Take three paths between $P$ and $Q$,
oriented towards $Q$,
$$
 (P,a_0,\ldots,a_d,Q),\qquad (P,b_1,\ldots,b_d,Q),
 \qquad(P,c,Q),
$$
and rungs $a_i\to b_i$ for $1\le i<d$. Mark the first and last
edges of the first path, the last edge of the second path and the
first edge of the third path. In that order assign them the three
coordinate vectors and the negative first vector, with all other
routing flows zero. The second and third directions separately are
unit edge dipoles. The three divergences are independent.

Use a cycle basis consisting of the first path minus the third
and the $d$ consecutive faces between the first two paths, each
running forward on the first path. Write $h_0,\ldots,h_d$ for its
coordinate columns. The $d$ unmarked segments on the first and
second paths have cycle columns $h_0+h_i$ and $-h_i$ respectively.
The last edge of the third path has column $-h_0$ and the rungs
have columns $h_i-h_{i+1}$. The four marked columns are
$$
 h_0+h_1,\qquad h_0+h_d,\qquad -h_d,\qquad -h_0 .
$$
Write $x,y_1,\ldots,y_d$ for the rows of $A$. Let $p_1,\ldots,p_4$
be the marked resistances. In block form write
$$
 M=\begin{pmatrix}m&w^{\mathsf T}\\w&D\end{pmatrix}.
$$
Here $D$ is positive definite tridiagonal with strictly negative
adjacent entries, the negatives of the rung resistances. Let
$e_1,e_2,e_3$ denote the source basis and put $z=p_2 e_2-p_3 e_3$.
The equations for $A$ give
$$
 \begin{aligned}
 m x+\sum_i w_i y_i&=-(p_1+p_4)e_1-p_2e_2,\\
 y_i&=-(D^{-1}w)_i x
      -(D^{-1})_{i1}p_1e_1-(D^{-1})_{id} z .
 \end{aligned}                                                     \tag{3}
$$
Substituting the second equation into the first leaves a positive
coefficient $m-w^{\mathsf T}D^{-1}w$ on $x$. Thus $x,e_1,z$ are
independent, since the right side modulo $e_1,z$ is $-p_2 e_2$,
which is nonzero in the quotient.

The first and last columns of $D^{-1}$ are strictly positive.
For example their cofactor formulas contain products of the
positive rung resistances and positive leading or trailing
principal minors, divided by $\det D$. Their minors on consecutive
rows are nonzero for $d>1$. In fact if $u,v$ are these columns
and $r_i=-D_{i,i+1}$, then
$$
 r_i(u_i v_{i+1}-u_{i+1}v_i)=v_1>0 .
$$
This follows by subtracting the two tridiagonal equations times
the opposite column along rows $1,\ldots,i$. Consequently
$x,y_i,y_{i+1}$ are independent at each adjacent pair. Also
$x,y_1,e_1$ are independent even at $d=1$ by (3).

Suppose a vector of resistance variations $\delta t$ gives a
relation among the volume columns. With
$\delta M=C\operatorname{diag}(\delta t)C^{\mathsf T}$ this means
$$
 \delta M\,A+C\operatorname{diag}(\delta t)F=0.                     \tag{4}
$$
Multiply on the left by $A^{\mathsf T}$ and take the antisymmetric
part. The four marked variations therefore give a relation between
four exterior products in marked order.
$$
 (x+y_1)\wedge e_1,\qquad (x+y_d)\wedge e_2,\qquad
 -y_d\wedge e_3,\qquad x\wedge e_1 .
$$
The first and fourth span the plane of products with $e_1$.
The second is outside this plane. Indeed $(x+y_d)_3$ is the
third current through $a_d\to Q$. The third source is a single
injection at $b_d$ and sink at $Q$. With $Q$ grounded all other
potentials are positive by the maximum principle, since they
are connected to $b_d$ without visiting $Q$. Hence this current
is strictly positive. The four products have rank three, so the
marked variations are proportional to their actual resistances.
Subtract a radial variation to make them all zero.

Now $\delta M A=0$. The lower block of $\delta M$ is tridiagonal.
For $d>1$ its first row in (4) uses only $x,y_1,y_2$, so all
three coefficients vanish. By symmetry, each next row up to
$d-1$ uses only $x,y_i,y_{i+1}$ and vanishes in turn. The last
row uses just $x,y_d$, also independent when $d=1$. The remaining
upper left entry vanishes since $x\ne0$. Finally, the unmarked
outer products $C_e C_e^{\mathsf T}$ are independent. Read the
adjacent entries in the lower block for the rungs, then the
entries $0,i$ for the first path, then the diagonals for the
second and third paths. Thus $\delta t=0$ after the radial
subtraction, proving full rank.

For $n\ge3$ this graph contains a $K_4$ minor. Keep the first rung
and both of its endpoints. Shorten the two paths on either side
of each endpoint to single edges and the third path to one edge
between $P,Q$. This separates these examples from the
[series–parallel four-corner family](../../six-d-Q3/README.md#four-corner-box-ladder).

The density has constant nonzero sign on the connected positive
domain. Absolute convergence then gives a nonzero bare integral.
This realizes (1) for all $k$ at $H=3$, taking directions in order
$2,3,1$.

The [signed integrals through seven loops](ladder.md)
evaluate this spatial family. The [weight theorem](weight.md)
also applies to every prescribed current word on this source frame.
See the [two-forest calculation](../../../notes/reviews/2026-12-13-support-period.md),
[real six-loop integrals](../../../notes/reviews/2026-12-13-source-support-six.md),
[reflected seven-loop calculation](../../../notes/reviews/2026-12-13-support-seven.md),
[real seven-loop integrals](../../../notes/reviews/2026-12-13-source-support-seven.md)
and [independent check of the dimension shift](../../../notes/reviews/2026-12-13-support-weight.md).

## Adding further source components

In the preceding graph a cotree disjoint from the marked set is
given by the $d$ second-path unmarked edges and the last third-path
edge, since their cycle columns form a basis. Split each cotree
edge into two in series. Put one new source component with routing
one on each first half and zero elsewhere. Keep the old routing
unchanged, with zero on both halves. This construction repeats on
the second halves. Each step adds $n$ edges, and independence
follows from the nonzero new divergence at each added midpoint.
The first $k$ components now use precisely (1) edges.

For completeness, let $I$ be the cotree, $R_j$ its old resistances
and $u_j$ the fractions on the first halves. All old currents are
unchanged. In the new component the response on the second halves
is
$$
 -C_I^{\mathsf T}M^{-1}C_I\operatorname{diag}(R_j)u .
$$
The determinant in the $u$ variables has magnitude $\prod R_j/U$,
as $|\det C_I|=1$. This block gives the added chord differentials
in the current Jacobian. The change of resistance variables has
Jacobian magnitude $\prod R_j$. Thus the absolute projective
density in edge coordinates is the previous absolute density
divided by $U$, everywhere nonzero. This specializes the
[cotree construction](../../ht-families/dimension_raise.md)
to a routing disjoint from the edges being split.

For $n=1$ in any dimension take an oriented cycle with $H+1$ edges
and one unit dipole on each of the first $H$. The current on the
last edge in each component is the negative of its marked
resistance fraction. These are full simplex coordinates, giving
bare magnitude $1/H!$ and $s=k$. This completes sharpness.

The [independent calculation](../../../notes/reviews/2026-12-13-dipole-support.md)
also gives a closed signed spatial density, checked through twenty
loops. The full-rank argument above proves nonvanishing without
evaluating its integral.

## Exact checks

The [replay](verify.py) solves grounded potentials and computes
oriented volume minors independently of the recursions. Its
[receipt](verify.json) checks 36 squared paths through twelve
loops and 108 ladder charts with $2\le n\le10$, $3\le H\le6$.
At fixed resistances it also checks all 1,970 triples of marked
edges on the three-dimensional ladders through six loops.
Direct expansion of all four endpoint currents against the split
variables checks 4,950 moments, all monomials through degree eight
at every loop number one through ten. For example
$$
 K_5[ab]=\frac{41}{5225472000},\qquad
 K_5[lr]=\frac{1}{5225472000},\qquad
 K_5[a^2b^2l^2r^2]=\frac{1}{29035857715200}.
$$
Run in this directory with Python and python-flint.

~~~sh
python3 -B verify.py | cmp - verify.json
~~~
