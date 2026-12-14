# Sharp order at the grounded minor for every elementary disk

Use the [active period denominator](active_poles.md), with
$b=2k+1$ interior vertices, root $r$, full grounded Laplacian
$L$, nonroot minor $M$, and $U=\det L$, $D=\det M$. A disk is
elementary if it has no separating triangle. Mark the three
exterior vertices and the root, called the four anchors below.

**Theorem.** For every elementary disk of odd size $b>1$ and
every root, $D$ is irreducible and the bare numerator $P$ of
(1) there is nonzero modulo $D$. In particular the exact
exponent of $D$ in the denominator is $k-3/2$, with negative
exponent denoting a numerator factor. The resummed form on this
rooted disk is nonzero somewhere on positive lengths.
For general disks [the full support criterion](rooted_chains.md)
decides nonvanishing by the position and parity of separators.

The test uses a signed equilibrium at which the root and
exterior vertices are coplanar in the three-dimensional lift.
Allowing an indefinite bilinear form with a null vector in
the row construction is essential to this proof. We first
derive the test, then construct such a point.

## The initial coefficient

For $b>1$ the sphere is 4-connected and has at least six
vertices. Its nonroot interior vertices induce a connected
graph. Here are details for deletion of the four anchors.
The interior graph before deleting the root is connected by
following adjacent faces. The link of the root is a cycle.
The exterior neighbors on it form a single interval, possibly
empty, of at most two vertices. Indeed two exterior neighbors
are consecutive by absence of separating triangles, and
three would force the tetrahedron. Hence interior neighbors
remain connected along the link and one can bypass the root.
After grounding the four anchors each other vertex can also
be deleted without disconnecting the graph by 4-connectivity
before grounding. This proves irreducibility of $D$ by the
[tree argument](active_poles.md#the-pole-along-the-spanning-tree-polynomial).
Also $U$ and $D$ are coprime, by irreducibility of $U$.

Use the notation $A,R,B,a,p$ in
[the partial pairings](active_poles.md#partial-pairings-in-unnormalized-coordinates).
At $D=0$ with $U\ne0$ put $w=L^{-1}e_r$ where $e_r$ is the
root column of the identity. Its root entry is zero by Cramer's
rule. Write $v$ for the other entries. Thus $Mv=0$ and
$p^{\mathsf T}v=-1$. The Schur determinant expansion gives
$\operatorname{adj}(M)=-Uvv^{\mathsf T}$, since $M$ has
corank exactly one. With $\ell=dM\,v$ we obtain
$$
          A_{ij}=-U\ell_i\wedge\ell_j,\qquad R_i=-U\ell_i.
$$
In (2) there the replacement terms disappear after clearing
$D^{3/2-k}$. A matching with $2j$ singles contributes the same
ordered wedge as every other such matching, since restoring
row order cancels the permutation sign. After inserting the
scalar factors, the coefficient of $\bigwedge_i\ell_i$ is
$$
 \frac{6a\,(-1)^k U^{k-2}}{2^{2k-2}}\,
 \sum_{j=0}^k(-2)^j(j+1)!
    \frac{(2k)!}{(2j)!\,2^{k-j}(k-j)!}.                        \tag{1}
$$
The sum divided by $(2k-1)!!$ equals
$$
 \sum_{j=0}^k (-1)^j\binom kj
       \frac{(2)_j}{(1/2)_j}
       =\frac{(-3/2)_k}{(1/2)_k}
       =\frac{3}{(2k-1)(2k-3)} .
$$
Here $(x)_j$ is the rising product, empty product one.
The finite identity follows by taking the beta average of
$(1-t)^k$ with parameters $2,c-2$ for $c>2$, expanding and
continuing the rational identity in $c$ to $1/2$.

The needed wedge also contains the two blocks of planar
position rows. Up to invertible transformations these are the
planar force rows at the positions $Y$ by $U\ne0$. The other
rows $\ell$ are exactly the nonroot height force rows at
heights $w$, with the exterior heights set to zero. Consequently
it suffices that the [force matrix](rooted_rigidity.md#the-force-matrix-and-the-inverse)
at $(Y,w)$ be invertible. Its last row reads one on the radial
vector, and all the other rows read zero there.

We may test the area separately by irreducibility. Choose three
paths from the root to the three exterior vertices disjoint
except at the root, by the disjoint paths theorem. At least
one path has two or more edges. On it choose nonzero signed
lengths with reciprocals summing to zero, and on both other
paths take positive lengths. Extend their union to a spanning
tree, attaching branches at just one vertex each, with positive
lengths on the branches. Set unused lengths to zero. The
harmonic solution along a path has constant current, equal to
the length times the position difference on each edge. The
zero reciprocal sum fixes the root to that exterior corner.
The other two paths carry linearly independent currents, and
the first path balances them. All attached branches have zero
current. This gives a unique solution including for zero
boundary data, so $U\ne0$. A unit source at the root also
has root height zero with zero exterior data, proving $D=0$.
The three nonzero polygon increments give $a\ne0$ in either
cyclic order. Thus the area is generically nonzero on this
divisor.

## Coplanar equilibrium by adding an apex

Add one auxiliary vertex $o$ adjacent exactly to the four
anchors. We will construct a real three-dimensional placement
of this enlarged graph with these properties.

1. Every quadruple of vertices is affinely independent except
   for the four anchors. Every triple is independent.
2. The space of equilibrium stresses has dimension one. A
   generator has matrix rank $b$.

An equilibrium stress assigns signed edge lengths making all
three forces zero at every vertex. Its matrix is the ungrounded
Laplacian. Affinely normalize the three exterior positions to
their usual values at height zero and the apex to height one
directly above the root. This is possible by the first property.
Write the rank-$b$ stress matrix as
$\operatorname{diag}(s)G J G^{\mathsf T}\operatorname{diag}(s)$
where $G$ has $b$ columns, $J$ is real symmetric nonsingular
and all $s_i\ne0$. The rows corresponding to the $b$ interior
vertices are independent by complementary minors, since the
other four are the apex and the exterior triangle. The
corresponding principal determinant is therefore nonzero.
The row for $o$ pairs nontrivially with the root. Otherwise it
would be orthogonal to this entire basis by the nonedges,
forcing a zero row, impossible by the first property and
complementary minors.

Scale the stress so the edge from the root to $o$ has weight
one. Remove the apex. At the interiors this leaves zero planar
forces and the height force $e_r$. The heights on the nonroot
interiors are not all zero, so $M$ is singular by the nonroot
height equations. Adding back the apex changes only the root
diagonal of $L$, with cofactor $D=0$. Hence $U$ equals the
nonzero principal determinant above. This identifies the
positions and heights with $Y,w$ used in (1).

Finally a kernel vector of the force matrix would give a
stress on the original sphere by balancing forces on the
exterior triangle, as in the [force argument](rooted_rigidity.md#nonzero-determinant-by-adding-one-bar).
It would extend by zero on the apex edges, contradicting
uniqueness and the nonzero root edge. Thus the force test
holds.

## The initial placement

For the octahedron take exterior labels $0,1,2$, and let
$3,4,5$ be their respective opposite vertices, with root
$3$. Give the three interiors and the apex the coordinates
$$
       (2,3,0),\quad (-1,-4,3),\quad (-5,-2,2),\quad(2,3,1).
$$
Only the four anchors are coplanar. In order
$04,05,13,15,23,24,34,35,45$ the solution with unit vertical
root force is
$$
       \frac1{86}(-56,-88,48,86,29,86,-26,-4,-12).
$$
The force determinant with planar blocks followed by heights
$4,5,3$ is $-1032$, and $U=1/43$. Add the unit apex-root
edge. The remaining loads on the exterior triangle and apex
balance and can be cancelled uniquely by the six edges between
those four vertices. Indeed these are an affinely independent
tetrahedron with six independent edge constraints. The resulting
stress is unique up to scale since subtracting a multiple to
kill the apex-root edge leaves zero by the force determinant
and independence on the tetrahedron. Its rank is three by the
same principal minor as above and the four independent affine
kernel columns.

## Induction with a null row

Use the [protected contractions](rooted_gale.md#protecting-a-face-and-a-vertex)
in reverse, adjoining the same apex at each step. We give the
changes needed to the [row construction](rooted_gale.md#rows-for-a-stress).
There are $b+4$ vertices. Represent the stress as above, or
equivalently start with the rows $g_i$ of $G$, pairing by
$J$, with nonedges orthogonal. The four homogeneous position
columns form a kernel basis for $G^{\mathsf T}$.
By complementary minors every $b$ rows are independent except
$$
            W=\{o\}\cup\{\text{nonroot interiors}\}.
$$
Every smaller set is independent since it extends to a
nonexceptional set. The $b-1$ nonroot interior rows span the
orthogonal complement of $g_o$, so the exceptional dependence
says exactly $\langle g_o,g_o\rangle=0$. Its coefficients
are all nonzero. We keep $g_o$ fixed throughout a split.
Small perturbations respecting these conditions preserve
stress uniqueness by the same nonedge minor test as in the
row construction.

Split $p\ne r$ into $p',q$ with $q$ unmarked, common neighbors
$u,v$ and exclusive arcs $A_0,B_0$ in the old triangulation.
The first arc stays with $p'$. If $p$ is exterior, include
the apex in its exclusive neighbors, writing the resulting
set as $A_1$. Otherwise $A_1=A_0$. Let $I$ consist of all old
vertices except $p,u,v$. On these $b+1$ rows let $c$ denote
the unique relation up to scale. Its support is either all
of $I$ or $W$ if $I$ contains $W$.

We can perturb $g_p$ respecting all its nonedges so that
$$
             \sum_{i\in B_0}c_i\langle g_p,g_i\rangle\ne0.     \tag{2}
$$
Indeed the possible inner products on $I$ form the
hyperplane with normal $c$ before imposing the nonedge zeros.
Both $A_1$ and $B_0$ meet the support. The only case to check
is $I\supset W$. Then $p,u,v$ are anchors, $o\in A_1$,
and $B_0$ contains a nonroot interior vertex. Otherwise all
neighbors of $q$ would be anchors, forcing adjacency to all
three exterior vertices by degree at least four, impossible
in the new elementary disk. As a result two entries suffice
to make (2) nonzero. Small perturbation within the permitted
subspace gives the claim.

Extend $J$ by one positive square. Use the rows
$$
  (g_p,1/t),\qquad (0,-1/t),\qquad (g_i,t y_i)\quad(i\ne p)
$$
for $p',q$ and all the others, respectively. On $B_0$ put
$y_i=-\langle g_p,g_i\rangle$, on $I\setminus B_0$ put
$y_i=0$, and choose $y_u,y_v$ generic. In particular $y_o=0$.
Correct old rows analytically by $O(t^2)$ to impose exact
nonedge orthogonality as in the [ordinary split](rooted_gale.md#an-extra-coordinate),
always keeping $g_o$ fixed and using the corrected products
in $y$. The implicit function argument still applies. At
each vertex other than $o$ there are at most $b-1$ nonneighbors,
an independent set, so a relation of gradients read at these
vertices has all coefficients zero. All nonedges have such
an endpoint. The null condition is maintained exactly.

Here are the minor details for this split.

* If $p$ is exterior we need in addition
  $\sum_{i\in W} c_i^W y_i\ne0$ for a dependence $c^W$ on
  $W$. If either shared vertex belongs to $W$ use the free
  choice there. Otherwise $I\supset W$ and this is (2).
* On $b+1$ rows containing both new vertices add their rows
  and expand at the split column. The old test is the
  $b$-row minor using $p$ and the other $b-1$ rows. Failure
  is possible only for the new exceptional set. On rows
  containing just $q$ expand along it, with the same conclusion.
  On rows containing just $p'$ the leading term uses the
  other $b$ old rows. If these are $W$, which requires $p$
  exterior, the rows over $W$ have independent lifts by the
  extra condition. Their first $b$ coordinates span
  $g_o^\perp$ whereas $g_p$ pairs nontrivially with $g_o$
  by the minor on $p$ and all nonroot interiors.
* On old rows alone the last column divided by $t$ must pair
  nontrivially with the unique old relation. For support $W$
  this was just ensured. For full support one uses a free
  shared entry, or (2) if neither shared vertex occurs.

The new exceptional set is indeed dependent because the
apex row is null and orthogonal to all the nonroot interiors.
All smaller sets are independent. These minor conditions give
exactly the required affine dependencies by taking a kernel
basis and normalizing with a nowhere-zero first column.

For uniqueness use [the divided split constraint](rooted_gale.md#uniqueness-after-splitting).
The determinants on $p,u,v,i$ for $i\in I$ give a nonzero
multiple of $c_i$, even when one is zero. The triple
$p,u,v$ is independent. Thus (2) still gives transversality,
and the limiting constraint rank grows by three, precisely
the number of new edges. This proves stress uniqueness, finishing
the induction. Together with the two tests on $D=0$ it proves
the theorem. Generic nonvanishing on positive lengths follows
from the nonzero rational numerator. No sign of the integral
follows from this algebraic continuation.

## Exact checks

In chord order and with root first among interiors let $S$
denote the force matrix in the row order above. For odd $b$,
the explicit congruence tested by the [program](rooted_minor.py)
is
$$
 P\equiv
 \frac{18(-1)^k(2k-1)!!}{2^{2k-2}(2k-1)(2k-3)}
           a\, U^{b+k+1}\det S\pmod D .                       \tag{3}
$$
Interpret the right hand side in the fraction field of the
divisor. The two position determinants cost $U^2$, and their
$2b$ force signs cancel. Moving the radial column past the
$3b-1$ others has even parity. This gives (3) directly from
(1) and the defining denominator of $P$.

The [receipt](rooted_minor.json) checks the stress on the full
seven-vertex seed over the rationals, including the exceptional
row dependence, the scalar sum for $1\le k\le40$ and (3) against
the exact unpaired and paired expansion on the twelve size-five
representatives. That comparison varies the last chord to
put $D=0$. It also checks $U\det S\,a\ne0$ with $D=0$ modulo
$1000003$ at every elementary root through size seven. There
are $3,12,60,312,1687$ trials at sizes three through seven,
including even sizes for this geometric check. In each case
the first interior edge incident to the root suffices to set
$D=0$ by a linear solve with nonzero slope. The digest records
disk index, root, trial index, varied edge, signed length,
$U,\det S,a$ in that order. As the solve and all subsequent
denominators are units at the prime, these give actual rational
nonvanishing witnesses.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B rooted_minor.py | cmp - rooted_minor.json
~~~
