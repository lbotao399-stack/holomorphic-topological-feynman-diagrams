# Exact disk support in every even size

Take the [unrooted disk integral](README.md#disk-formula) on a
simple triangular disk with $h>0$ even interior vertices.
A directed side $AB$ means that the exterior vertex $A$ moves
with velocity $P_A-P_B$, away from the exterior vertex $B$.

**Theorem.** The [support rule](support.md) is necessary and
sufficient for the individual density to be nonzero somewhere
at positive lengths. In fact, as functions of the lengths the
six directed motions have the following ranks over the constants.

* With no separating triangle the rank is six.
* With one separating triangle enclosing an odd number of
  vertices there is one nonzero column per choice of
  $A$ on that triangle and $B$ off it. These columns are
  linearly independent.
* In every other case the rank is zero.

In the second case the count is two when the triangle meets
the exterior, zero otherwise. Throughout we test the original
densities before integrating any variables.
On elementary disks [the six motions remain independent](disk_marginal.md)
after one chord integral, including polynomial moments.

## An interior contraction

We need a variant of the
[protected contraction](rooted_gale.md#protecting-a-face-and-a-vertex).
For a 4-connected spherical triangulation with more than six
vertices and fixed exterior face $F$, an edge **with both ends
outside $F$** can be contracted preserving 4-connectivity.

At an interior vertex of degree four, the earlier link argument
gives two opposite available spokes. Their ends cannot both
belong to $F$ since the link is induced. Otherwise all degree-four
vertices are on $F$, so there is an interior vertex of degree
five by Euler. Suppose every available spoke there ends on $F$.
At most two neighbors belong to $F$, and two must be consecutive.
Hence at least three consecutive link vertices have obstructed
spokes. Exactly three obstructed link vertices is impossible
since among three consecutive vertices just one pair is a
diagonal. Four or more obstructed vertices give the two
interlacing pairs from the earlier argument and a common
exterior-to-the-link neighbor. If it sees the whole link the
graph is a pentagonal bipyramid with five degree-four vertices.
Otherwise the two middle vertices of the four consecutive ones
have degree four and must be on $F$. But then the only available
spoke goes to the remaining link vertex, which is adjacent to
neither of those two and so lies outside $F$. This proves
the claim. We can therefore build the disk from the octahedron
without splitting any of the three designated vertices.

## Six nonzero loads on one singular realization

Use the [stress construction](rooted_gale.md) on that sequence
of splits. Let $Q_i$ be the three-dimensional positions,
$\Omega$ the full stress matrix, and put $t_{ij}=-\Omega_{ij}$
for $i\ne j$. An infinitesimal flex is a set of velocities
$w_i$ with
$$
                (Q_i-Q_j)\cdot(w_i-w_j)=0
$$
on edges. After requiring zero velocities on $F$ the flex
space has dimension one. Indeed the full edge constraint
matrix has one row dependence, with $3N-6$ rows and $3N$
columns for $N=h+3$. Pinning a noncollinear face removes
exactly the six rigid motions.

The construction can be made with all six scalars
$$
            c_{AB}=(Q_A-Q_B)\cdot(\Omega w)_A                 \tag{1}
$$
nonzero for a nonzero pinned flex. For the octahedron take
opposite pairs $03,14,25$ and exterior $012$. Use stress
$\Omega=GG^{\mathsf T}$ with rows
$$
 (1,0),\ (1,1),\ (1,2),\ (0,-3),\ (3,-3),\ (-6,3).
$$
They sum to zero and are rescalings of the
[initial six rows](rooted_gale.md#rows-for-a-stress).
Take $Q_0=0$ and $Q_1,Q_2,Q_3$ the standard unit vectors,
$Q_4=(1,5/3,-2)$ and $Q_5=(2/3,1,-1)$.
Then $\Omega Q=0$. A pinned flex at $3,4,5$ is
$(3,3,3),(2,0,1),(0,1,1)$, respectively. The values of (1)
in order $01,02,10,12,20,21$ are
$$
                          -6,6,-9,3,-18,6 .
$$

Under a split the small preliminary perturbation of the old
rows preserves these inequalities by continuity. For the
subsequent limit, the divided constraint on the new edge
gives precisely the old flex with the same velocity at both
new vertices, by the [rank proof](rooted_gale.md#uniqueness-after-splitting).
Choose a nonzero flex coordinate as normalization and solve
using a nonzero minor, obtaining convergence of the flex.
No exterior vertex is split. Consequently even though the
split-edge stress may be unbounded, the two stresses to a
shared exterior neighbor are bounded and converge in sum
to the old one. This follows by adding the split rows in
[the extra coordinate](rooted_gale.md#an-extra-coordinate)
and using the common limiting affine denominator of the
split vertices. The same holds for an exclusive neighbor
with a single entry. Thus all six values converge to their
old values, completing the induction.

## Independence by changing the affine chart

Write $q_i=(Q_i,1)$, $u_i=(w_i,-Q_i\cdot w_i)$ as rows.
The flex equations say $q_i u_j^{\mathsf T}+q_j u_i^{\mathsf T}=0$
on each edge and $q_i u_i^{\mathsf T}=0$ at every vertex.
For an invertible matrix $R$ let $d_i$ be the last entry of
$q_i R$, always chosen nonzero. Use transformed rows
$$
 q'_i=q_iR/d_i,\qquad u'_i=u_iR^{-\mathsf T}/d_i,\qquad
 \Omega'_{ij}=d_i d_j\Omega_{ij}.
$$
These give a stress, positions and a pinned flex with all
the original ranks. The inverse transformation acts by the
same rule. For an exterior $A$ one has $q_Au_i^{\mathsf T}=0$
at every neighbor since $u_A=0$. Therefore
$$
   c'_{AB}=\sum_i\Omega_{Ai}
      (q_A-d_A q_B/d_B)u_i^{\mathsf T}
                  = (d_A/d_B)c_{AB}.                          \tag{2}
$$
The three exterior denominators vary over an open set since
the three exterior rows are independent. The six Laurent
monomials here are distinct. Thus no nonzero constant
combination of the six scalars vanishes throughout these
charts.

## The leading term of the curvature

Affinely normalize the exterior positions to the unit triangle
at height zero, using a generic planar projection to avoid
collinear triples. This keeps (1) unchanged by (2).
Let $Q=(Y,v)$ with $v$ the heights, and write $M$ for the
interior principal block of $\Omega$. It has corank one,
with kernel generated by the interior $v$, by independence
of the Gale rows. The full interior force matrix $S(Q)$ on
chord weights, with two planar blocks and one vertical block,
has rank $3h-1$ by stress uniqueness. Indeed zero interior
forces extend to a stress by balancing on the exterior
triangle. Its left kernel is the pinned flex.

Consider a planar motion $AB$ and the extended space of
weights with that motion parameter, as in the
[internal scale argument](support.md#an-internal-scale-direction).
At fixed planar positions a tangent of unit motion has
planar force equations
$$
        \sum_j dt_{ij}(Y_i-Y_j)=t_{iA}(P_A-P_B).
$$
The two blocks of planar force rows have full rank $2h$
by triangle propagation, so this tangent exists.
The last block of $S(Q)$ on a weight variation is $dM\,v$.
On the $h-1$ shape directions its image has dimension $h-1$
by the full rank $3h-1$ just established, after omitting
the radial stress. The functional on this last block given
by the vertical flex entries annihilates that image. It is
nonzero since a planar pinned flex alone would be zero by
the planar rank. On the unit motion tangent it gives exactly
$c_{AB}$, by the force equations and the definition of
$\Omega$.

Put $h=2k$. After multiplying the restricted curvature
Pfaffian by $(\det M)^k$ its entries can be computed with
$\operatorname{adj}(M)$ in place of $M^{-1}$. At the signed
stress the adjugate is a nonzero multiple of $vv^{\mathsf T}$.
The resulting top form is therefore a nonzero common scalar
times the determinant of $dM\,v$ on the motion and the
$h-1$ shape directions, by the $(2k-1)!!$ pairings.
The determinant depends on the motion precisely through (1).

These are polynomial tests on the planar equilibrium charts,
using the same [signed test argument](rooted_chains.md#using-signed-tests).
In detail, away from $\det M=0$ one can use the positions
as coordinates alongside shapes and the motion parameter.
The two harmonic differential blocks then supply the common
position volume, so testing the restricted Pfaffian suffices.
All motions use the same orientation and the shape frame
may be the same for all of them. A relation on positive
lengths would persist after clearing the common factors at
every signed test. Equations (1) and (2) rule this out.

## One separating triangle

By [necessity](support.md#consequences-for-the-pfaffian), it
remains to consider exactly one separating triangle $S$ with
odd interior size, containing $A$ and excluding $B$. Both
pieces are then elementary of odd size. The inner metric is
$M_i$, the outer effective metric $M_o$. Write $L$ for
the inner interpolation matrix on $S$. Use inner residuals
equal to a test vector minus its harmonic extension from $S$,
and all outer values. This is the same triangular change
of basis as in the support argument.

On the motion tangent keeping interior positions fixed,
write $P_A-P_B=\sum_{j\in S}\xi_j Y_j$ with $\sum\xi_j=0$,
using $Y_j=P_j$ on exterior vertices. Then
$$
                        dL=-L_A\xi^{\mathsf T}
$$
because $L$ preserves constants and interpolates the fixed
inner positions. Use only the interior components of $\xi$
when pairing with outer test vectors. Differentiating the
metric in the frame frozen at the given point gives upper
right block $-M_i\,dL$. On compensated inner dilation the
metric derivative is the inner block alone. Thus the mixed
curvature on that dilation and the motion has upper right
block $M_i L_A\xi^{\mathsf T}$ up to a fixed nonzero scalar.
All remaining pairs use the separate shape directions of the
two pieces, since the interpolation is constant along them.

The top form is therefore, up to common nonzero factors,
$$
               (W_i^{\mathsf T}M_i L_A)
                          (\xi^{\mathsf T} W_o),               \tag{3}
$$
where $W_i,W_o$ are the respective columns of signed Pfaffian
minors. Indeed the one cross pair leaves the two matching
minors with their cofactor signs. The
[odd-piece proof](rooted_chains.md#odd-pieces-without-a-designated-interior-root)
gives a nonzero first factor and $W_o$ generically nonzero
in the direction of the freely chosen outer height column.
The piece weights can be chosen independently on an open
set by taking the inner scale small and compensating the
effective weights on $S$.

If $A$ is the only exterior corner of $S$, the two choices
of $B$ give independent columns of interior components of
$\xi$, since the directions are independent. Thus (3) gives
independence by varying the outer heights at fixed positions.
If two exterior vertices lie on $S$, the off-triangle corner
$B$ is fixed. The interior coefficient of $\xi$ is the same
nonzero number for either choice of $A$, by the component
normal to the common exterior side. It suffices to distinguish
the two inner columns. For a single inner vertex their factors
are its two freely varying weights to these corners. Otherwise
each corner meets an interior neighbor not adjacent to the
other. Indeed the shared exterior side has just one common
interior neighbor by absence of separators and the degree of
each corner is at least four. Put the inner height on such
a vertex only, after removing the common nonzero scalar
relating $W_i$ to the heights. The selected corner then
gives a nonzero factor by the single-height test, and the
other gives zero. Interchanging them proves independence.

## Enumeration

Use $E$ for the elementary disk series and $H^E$ for its
marked exterior incidence series from the
[rooted enumeration](rooted_chains.md#counting-the-exact-support).
For each even $h>0$ the exact number supported for one
specified directed side is
$$
       [x^h]\left(E(x)+
       (H^E(x)-E(x))\frac{E(x)-E(-x)}{2}\right).
$$
In fact the elementary outer disk needs a marked face
incident to $A$ but not $B$. Exactly one incidence per disk
is excluded, the face along $AB$. This face selection is
multiplied by an odd elementary filling, and no other cuts
are possible.

## Checks

The [program](disk_support.py) starts from the octahedron and
splits only interior vertices, deduplicating by oriented
breadth-first labelling from the side $01$. It checks the sizes
of the resulting sets against the elementary series. The counts
for one directed side begin as follows.

| Size | Elementary | Split by increasing odd interior size | Total |
|---:|---:|---|---:|
| 2 | 0 | 1 | 1 |
| 4 | 3 | 2, 1 | 6 |
| 6 | 52 | 31, 2, 12 | 97 |
| 8 | 1,173 | 713, 31, 24, 241 | 2,182 |
| 10 | 30,880 | 19,125, 713, 372, 482, 5,929 | 57,501 |

For all 1,482 elementary disks of sizes three through eight the
program also constructs independent stress tests by sequential
orthogonality modulo $1000003$, with the same lifting argument
as in [the rooted controls](rooted_chains.md#separate-terms-and-exact-controls).
It solves for the pinned flex directly, checks all six nonzero
pressures, applies six actual projective transformations with
exterior denominators $1,j,j^3$ for $j=1,\ldots,6$, checks
(2) on each component and verifies the determinant of the six
new pressure vectors. The [receipt](disk_support.json) records
the counts through size 30 and a digest per tested size of
triangulations, trial indices, original pressure vectors and
determinants. All stress tests pass on the first construction.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B disk_support.py | cmp - disk_support.json
~~~
