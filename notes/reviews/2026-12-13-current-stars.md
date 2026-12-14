# Exact dimensions when three source chains meet

[Replay](2026-12-13-current-stars.py) · [Certificate](2026-12-13-current-stars.json) ·
[Grounded lower bounds](2026-12-13-share-ranks.md)

Seventeen graphs have four distinct marked chains, three of which
meet at one trivalent vertex. Their four-share ranks are as follows.

| Rank | Indices |
|---:|---|
| 150 | 176, 183, 212, 254, 308, 364, 395 |
| 117 | 77, 88, 271 |
| 65 | 116, 220, 270, 282, 322, 335, 370 |

## Separating the three spokes

Use the [compressed determinant](2026-12-13-share-ranks.md) on the
twelve chains. Orient the three marked spokes from the common vertex
$o$ to tips $v_1,v_2,v_3$. Put a unit vector $e_i$ at share $s_i$
on spoke $i$, and the negative sum $-\mathbf 1$ at share $t$ on the
fourth marked edge, in the interior graph obtained by deleting $o$.
This graph has seven vertices and nine edges, with three independent
cycles. Its connectedness and all incidences used below are checked
in the replay.

Let $R_{ij}$ be the current in direction $i$ entering tip $j$ from
the last segment of its spoke. The three rows of the matrix $R$ sum
individually to one. At fixed $t$ and spoke shares the currents on the
interior graph are the images under $R$ of the reference currents
with unit vectors on the tips and the same fourth source. This follows
by linearity since the tip sources are the columns of $R$ and
$R\mathbf 1=\mathbf 1$.

Take a tree of the interior graph with one additional spoke. Omit
one interior length from the projective coordinates. In the three
interior cycle triples, only the eight interior length columns and
the fourth share column can contribute. Their determinant is
$\det(R)^3 M(t)$ where $M$ is their reference determinant. The
fourth share column is invariant under $R$ because its source is
$-\mathbf 1$. The scalar $M(t)$ has degree at most two. All
derivatives of the reference mean currents in $t$ travel in the
$\mathbf 1$ direction, giving at most three varying rows, one
of which the constant fourth share column already uses.

In the two remaining cycle triples the three spoke columns of
the cycle matrix are $(1,0),(0,1),(-1,-1)$ after choosing the
third spoke in the tree. Each spoke gives two determinant columns
with this common cycle factor. Their direction vectors are $e_j$
and the mean current, which differs from column $j$ of $R$ by
$-s_j e_j$. Adding the corresponding multiple of the share column
replaces the mean by column $j$ of $R$. The first two spokes each
use two entries of their own triple. Expanding the two columns of
the third spoke over the remaining slots gives, up to orientation,
$$
 L=R_{12}R_{23}R_{31}-R_{13}R_{21}R_{32}.
$$
Thus the full polynomial in the four shares, up to a nonzero
factor depending only on the lengths, is
$$
 M(t)\det(R)^3 L .                                                     \tag{1}
$$

## Reciprocity and degree counts

Let $W_j(t)$ be the spoke current to $v_j$ for a unit injection at
$o$ against a sink split between the two endpoints of the fourth
edge with weights $1-t,t$. Write $g_j$ for the conductance of
spoke $j$. Let $V_{ij}$ be the voltage from $o$ to $v_j$ under
a unit dipole from $o$ to $v_i$ on the compressed graph. Symmetry
of the inverse grounded Laplacian gives $V_{ij}=V_{ji}$.
Moving the mark along spoke $i$ subtracts $s_i$ times that dipole
and adds $s_i$ to its own last segment. Hence
$$
 K_{ij}=\delta_{ij}-g_j V_{ij},\qquad
 R_{ij}=W_j(t)+s_i K_{ij},\qquad
 \sum_j K_{ij}=0,\quad \sum_j W_j=1.
$$
The vector $W$ is affine in $t$. In the determinant of $R$ the
terms of degrees zero and one in $s$ vanish by repeated rows and
the cubic term vanishes by $K\mathbf 1=0$. The remaining terms
are independent of $t$, since the derivative of $W$ lies in the
same plane of rows summing to zero as the two rows of $K$.
Thus $\det R$ is a linear combination of
$s_1s_2,s_2s_3,s_3s_1$.

In $L$ the constant terms cancel, and the coefficient of
$s_1s_2s_3$ is zero by
$K_{12}K_{23}K_{31}=K_{13}K_{21}K_{32}$, using reciprocity.
The remaining terms are single shares with coefficients of degree
at most two in $t$, or products of two different shares with
coefficients of degree at most one. Multiplication by the cube
of the quadratic above gives 18 distinct monomials of degree
seven and 15 of degree eight, as counted directly in the replay.
With the quadratic $M(t)$ the upper dimension is
$$
 18\cdot 5+15\cdot4=150 .
$$

## Two endpoint restrictions

For 77, 88 and 271 a tip has as its two interior neighbors another
tip and an endpoint of the fourth edge. Orient that edge to start
at the latter endpoint. Delete the first tip from the interior
graph. The remaining connected graph has two independent cycles
and at $t=0$ is harmonic off the other two tips and the endpoint.
The internal currents therefore lie in a space of dimension at
most two. On the six cycle rows, the length columns have rank at
most four and the fourth share adds at most one. Thus $M(0)=0$.
The common factor $t$ removes one degree from each group,
giving $18\cdot4+15\cdot3=117$.

On the seven rows of rank 65 the fourth edge starts at a tip,
say $v_1$. At $t=0$ the whole interior graph is harmonic outside
its three tips. The nine interior cycle rows receive at most six
independent length columns and one share column. Thus $M(t)$ is
a scalar multiple of $t^2$. At this endpoint $W_j(0)+K_{1j}$
equals $\delta_{1j}$, since moving the first source completely
to its sink cancels their compressed injections. Both $R_{12}$
and $R_{13}$ at $t=0$ are divisible by $1-s_1$. The multilinear
$L$ at $t=0$ therefore has the form
$$
 (1-s_1)(a s_2+b s_3),
$$
since it has neither a constant nor a cubic term. Multiplying
$s_2,s_3$ by the cubic power of the quadratic gives 14 distinct
monomials. After removing $t^2$, the first coefficient of (1)
has dimension at most 14. The successive two have dimensions
at most $18+15$ and 18. Their sum is 65.

## Verification

The [independent finite-field minors](2026-12-13-share-ranks.json)
attain these upper dimensions in every case. The present replay
also tests (1) with three resistance assignments per graph and
three share tuples at each assignment. All 153 comparisons are
nonzero with one fixed ratio over the three tuples. The interior
determinants use a separate cycle basis and the full determinants
use a grounded voltage solve.

These rows reduce the [local support upper sum](2026-12-13-share-faces.md)
by 340. Combining with the separate
[triangle calculation](2026-12-13-current-triangles.md) gives
319 exact ranks and upper sum 49,305 before further refinements.
Run from this directory.

~~~sh
python3 -B 2026-12-13-current-stars.py | cmp - 2026-12-13-current-stars.json
~~~
