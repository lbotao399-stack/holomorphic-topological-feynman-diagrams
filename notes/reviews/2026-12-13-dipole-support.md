# Independent support check and a signed Jacobian for the spatial ladder

The [support bound and constructions](../../explore/circuit-general/source-support/README.md)
pass. Here is also an explicit scalar density for the extremal
three-dimensional family.

## Support and the planar case

Outside the union of the marked edges, the restricted $k$ components
in each volume column factor through $C_e C_e^{\mathsf T}$, even if
the unrestricted currents have nonzero loads at suppressed vertices.
The span therefore has dimension at most the number of paths through
bivalent vertices plus $n(H-k)$. The positive radial relation forces
every proper subset of columns to be independent if the full rank
is attained. Counting degrees at the remaining vertices gives the
claimed bound. The one-loop cycle must be treated separately.
In the dimension-raising construction the second halves again form
a cotree and the new midpoint loads separate the new component.
Thus the support counts are attained simultaneously for the displayed
order of the components.

For the planar construction the [independent replay](2026-12-13-dipole-support.py)
uses the general series and parallel integrator on the original
edges. It agrees with all 80 signed cross moments through five loops
and exponents $0,1,2,3$ separately. In the inductive calculation,
replacing $R$ by the three resistances has Jacobian magnitude
$R^2/(y^2(1-y)^3)$. Moving the new path edge over the old skips
accounts for the sign of the previous cross current. The resulting
two independent integrals give $1/((n+i)(j+1)(j+2))$, so the
induction also checks symbolically.

## A closed signed density

Keep the spatial ladder, notation and orientations of the
[three-dimensional construction](../../explore/circuit-general/source-support/README.md#dimension-three-with-four-marked-edges).
Number the vertices $P,Q,a_0,\ldots,a_d,b_1,\ldots,b_d,c$
in this order. Order the three paths successively, then the rungs
in increasing order. Put
$$
 R=\prod_{i=1}^{d-1} r_i,\qquad
 N=U\big((M^{-1})_{dd}+(M^{-1})_{0d}\big),
 \quad d=n-1,\quad U=\det M.
$$
Here $r_i$ is the resistance of rung $i$. The empty product is one.
Then the density with respect to the radial contraction of the
ordered resistance volume form is
$$
 \boxed{\displaystyle
 (-1)^d\,(p_1 p_2 p_3 R)^{d-1}\,p_2p_3\,
 \frac{N}{U^{d+4}} .}                                          \tag{1}
$$
The polynomial $N$ is positive on the open domain since
$(x+y_d)_3=p_3 N/U$ is the terminal current of the third source
on the first path. Both $N$ and $U$ are unchanged on redistributing
resistance between segments of any one bivalent path. In particular,
for $d=1$ the polynomial $N$ is the total resistance of the third
path.

### Calculation of the minor

Omit the third marked edge, at even zero-based position $2d+2$.
Compute the determinant with the remaining three marked columns
last, in their original order. The unmarked columns are exactly
the map $X\mapsto X A$ on symmetric matrices $X$ whose lower
$d$-square block is tridiagonal. The change from unmarked
resistance variations to these coordinates has absolute
determinant one. Thus one can subtract the $X A$ part of each
marked column. What remains on those three columns is
$C_e F_e^{\mathsf T}$, treating the routing vector as a column.

Use input coordinates
$(X_{0i},X_{ii},X_{i,i+1})$ successively for $1\le i<d$,
then $(X_{0d},X_{dd},X_{00})$. Order outputs by rows
$1,\ldots,d,0$, each with three components. Eliminating the first
$d-1$ rows gives one factor per row,
$$
 \det(x,y_i,y_{i+1})
 =-\frac{p_1p_2p_3 R}{r_i U}.
$$
Indeed, with $S=m-w^{\mathsf T}D^{-1}w$, the block equations give
$p_3 x_2+p_2 x_3=-p_2p_3/S$. The adjacent minor of the first
and last columns of $D^{-1}$ equals $R/(r_i\det D)$ by the
tridiagonal identity in the construction. Multiply these factors
using $S\det D=U$.

In the last two rows write $y=y_d$. The three remaining symmetric
columns are $(x,y),(y,0),(0,x)$. For any other three columns
$(v,w)$ their six-row determinant is minus the determinant of
the three vectors $y\wedge v+x\wedge w$ in exterior coordinates
$12,13,23$. To verify the sign use $x=e_1,y=e_2$ and remaining
columns $(0,e_2),(0,e_3),(e_3,0)$. Both determinants transform
by the square of the basis determinant, proving the identity for
every independent pair. The exterior map on the full row array
is $Z\mapsto\sum_j A_j\wedge Z_j$. It kills $X A$ for symmetric
$X$, so the eliminated rows do not alter the three exterior
vectors. In marked order they are
$$
 (x+y_1)\wedge e_1,\qquad (x+y_d)\wedge e_2,\qquad x\wedge e_1.
$$
Their determinant is
$$
 (x+y_d)_3\big((y_1)_2 x_3-(y_1)_3 x_2\big)
 =\frac{p_3 N}U\frac{p_2p_3 R}U .
$$
Here $(D^{-1})_{1d}=R/\det D$ also for $d=1$. Dividing by the
omitted resistance $p_3$ and $U^3$ proves (1) subject to the
orientation check.

### Orientation check

The cotree of the $d$ unmarked second-path edges and the last
third-path edge gives cycle determinant $-1$. Moving these edges
to the end has sign $(-1)^{d-1}$. In the complementary incidence
minor with $c$ grounded, expand the first third-path edge along
the column for $P$. The expansion sign is $(-1)^{d+3}$.
The first-path block with remaining columns $Q,a_0,\ldots,a_d$
has determinant $-1$. The last second-path edge followed by the
rungs gives determinant one in the $b$ columns. The product is
$(-1)^d$ for the tree minor, hence positive for the stacked
incidence and cycle matrix as required.

Moving the three marked columns to the end costs $3d+2d+d$
swaps. In the unmarked change of coordinates, start with the
groups $X_{0i}$, $X_{ii}$ for $i=1,\ldots,d$, then $X_{00}$,
then $X_{i,i+1}$. The determinant is $(-1)^{d-1}$ from the
rung entries. Interleaving the first two groups costs
$\binom d2$ swaps. Each rung crosses $X_{00}$ and an even
number of other entries. The net input sign is
$(-1)^{\binom d2}$. The output conversion from component-first
order has sign $(-1)^{3\binom{d+1}2+3d}$, cancelling it.
Thus the $d-1$ negative tridiagonal factors and the single
negative exterior determinant sign give $(-1)^d$.

The [receipt](2026-12-13-dipole-support.json) tests (1) by a
different fundamental cycle basis and direct potential solution
on 57 exact resistance charts, through twenty loops.

~~~sh
python3 -B 2026-12-13-dipole-support.py | cmp - 2026-12-13-dipole-support.json
~~~
