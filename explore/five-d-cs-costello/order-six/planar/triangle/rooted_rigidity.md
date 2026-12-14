# Harmonic height as a rational coordinate

Take **any** simple triangular disk with $b\ge1$ interior vertices,
one designated as root. Use the planar harmonic positions $Y$ with
corners $(0,0),(1,0),(0,1)$, and the scalar harmonic height $H$
equal to one at the root and zero on the three exterior corners.
All internal edge weights are positive, up to common scaling.
There are $3b$ such edges. No parity restriction is needed.

Delete the strict interiors of all separating triangles which
do **not** have the root in their strict interior. This includes
triangles with the root on their boundary. Retain the three sides
of each outermost deleted region. Suppose the remaining disk has
$a$ interior vertices, including the root.

**Rank theorem.** At fixed $Y$ the generic rank of $dH$ on the
projective fibre is $a-1$. When $a=b$ the combined map to all
$2b$ planar coordinates and the other $b-1$ heights is birational.
Thus the rank observation in [rooted support](rooted_support.md)
extends to all sizes, including disks excluded from the Pfaffian
support. This is a statement about harmonic coordinates. It does
not assert that the full Pfaffian survives at arbitrary size.

## The force matrix and the inverse

Lift each vertex to $Q_i=(Y_i,H_i)$ in three dimensions.
Let $S(Q)$ be the square matrix taking the $3b$ internal weights
$t$ to the forces
$$
                     \sum_j t_{ij}(Q_i-Q_j)
$$
at the interior vertices. Order the rows by first planar coordinate,
second planar coordinate, nonroot heights and finally root height.
Write $F$ for the grounded planar Laplacian and $M$ for its minor
omitting the root. Put $g=\det F/\det M$, taking an empty determinant
as one. By the Schur complement,
$$
 S(Q)t=g\,e_{3b}
$$
with $e_{3b}$ the last unit column. Hence wherever $S$ is invertible
the inverse in projective coordinates is $[S(Q)^{-1}e_{3b}]$.

For any order of edges and the last coordinate fixed we also have
$$
 \boxed{\displaystyle
 \det\frac{\partial(Y,H_{\rm nonroot})}{\partial(t_1,\ldots,t_{3b-1})}
    =(-1)^{3b-1}\frac{t_{3b}\det S(Q)}{(\det F)^3}.}             \tag{1}
$$
Indeed implicit differentiation multiplies the first $3b-1$
rows of $S$ by $-\operatorname{diag}(F^{-1},F^{-1},M^{-1})$.
Replace the last column of $S$ by $S t$ and expand in that column.
This gives (1) since $g\det M=\det F$. The same argument gives
combined rank $\operatorname{rank} S-1$, including at singular $S$.
The planar coordinates alone have full generic rank $2b$ by the
triangular propagation argument in
[the support proof](tail_pfaffian.md#rooted-support-theorem).
Thus the rank of $dH$ on the fixed-position fibre equals
$\operatorname{rank} S-1-2b$.

## Nonzero determinant by adding one bar

Assume first $a=b$. Every separating triangle strictly encloses
the root. Work with the spherical triangulation, including the
outer face. For $b=1$ fixing the three incident weights to have
sum one makes them precisely the barycentric coordinates, proving
the assertion. Let $b>1$. Add an edge from the root to an outer
corner as follows.

* If there are separating triangles, these are nested. Choose
  an outer corner outside the largest closed triangle. Such a
  corner exists since the triangle differs from the exterior
  one. The new edge is absent from the old graph and joins the
  two sides of every separator.
* Otherwise choose any outer corner nonadjacent to the root.
  There is one, since adjacency to all three would divide the
  disk into three triangles, one containing another vertex.

The augmented graph is 4-connected. Indeed a spherical
triangulation is 3-connected, and a three-vertex cut is a
triangle with two complementary components, one on either side.
See Jordán and Tanigawa, [*Global rigidity of triangulations with
braces*](https://doi.org/10.1016/j.jctb.2018.11.003), §5,
Lemmas 5.1 and 5.2. Such a cut in the augmented graph would
also cut the old graph, contrary to the choice of edge.

We use two rigidity results precisely in the following form.

1. For a spherical triangulation augmented by one new edge,
   4-connectivity implies generic global rigidity in dimension
   three. This is [Jordán and Tanigawa, Theorem 7.1, p. 278](https://www.sciencedirect.com/science/article/pii/S0095895618301060/pdf#page=30).
   Global rigidity means that the specified edge distances
   determine a generic realization up to Euclidean isometry.
2. For a generic globally rigid framework of $N$ vertices in
   dimension three, $N\ge5$, there exists an equilibrium stress
   matrix of rank $N-4$. This is the necessity direction of
   [Gortler, Healy and Thurston, Theorem 1.14](https://arxiv.org/abs/0710.0926),
   also stated in the preceding paper as Theorem 2.1. A stress
   is an assignment of signed weights giving zero force at
   every vertex. Its matrix is their ungrounded Laplacian.

Here $N=b+3\ge5$. Start from a generic three-dimensional
placement, with coordinates algebraically independent over
the rationals, before making any coordinate changes.

For clarity the unbraced graph has no nonzero stress at such a
placement. One direct proof uses the edge constraint matrix with
row $(Q_i-Q_j)\cdot(\dot Q_i-\dot Q_j)$ on edge $ij$.
Its row dependences are stresses. The tetrahedron has full
row rank. Inductively contract an edge having exactly the two
facial common neighbors. Such an edge exists by taking one
incident to a vertex strictly inside an innermost separator,
or any edge when there is no separator. Contraction gives a
smaller triangulation. At a full-rank generic realization of
the latter, split the contracted vertex into two points
separated by $\epsilon v$, with $v$ transverse to the plane
through the contracted point and the two common neighbors.
Divide the constraint on the split edge by $\epsilon$.
At zero the difference of the two velocities is perpendicular
to the two common-neighbor vectors and to $v$, hence zero.
The remaining constraints give only the six infinitesimal
Euclidean motions by induction. Full row rank follows at the
limit by the edge count $3N-6$, thus also generically by a
nonzero minor.

In particular the stress of rank $N-4$ has **nonzero** weight
on the added edge. Apply a nonsingular affine change of coordinates
taking the outer triangle to the prescribed one at height zero
and the root to height one directly above the chosen corner.
All equilibrium identities and stress dimensions are unchanged,
since every force vector transforms by the same invertible
linear map. The four anchors are affinely independent.

Remove the new edge. Its force at the root was vertical, so the
remaining weights solve all planar equilibrium equations and the
nonroot height equations. The minor $M$ is invertible. Indeed the
kernel of the original stress matrix consists precisely of the
constant column and the three position columns. If $M$ had a
null vector, extend it by zero at the four anchors. Its image
would be supported on them and orthogonal to all four kernel
columns, hence zero by affine independence. But no nonzero
affine function vanishes on all four anchors. Removing the added
edge leaves $M$ unchanged. The remaining root force is nonzero,
so $g\ne0$ and $F$ too is invertible.

Finally $S(Q)$ is invertible here. A vector in its kernel would
give forces only on the three exterior vertices. These forces
have zero sum and zero total moment about the origin, as for
every collection of internal edge forces. They can be cancelled
by weights on the three exterior edges. Indeed the vertical
components vanish by the two horizontal moment equations and
vertical balance, using noncollinearity. In the plane the
balanced space has dimension three and is spanned by the three
independent edge loads of the triangle. Extending the vector in
this way gives an unbraced stress, which must be zero.

The constructed weights can have mixed signs. They exhibit a
regular point of the rational map with $\det S(Q)\ne0$. A
nonzero polynomial cannot vanish on the open positive orthant,
so all required determinants are nonzero generically there as
well. This proves birationality by (1) and the explicit inverse.
No geometric embedding property at the auxiliary signed point
is required.

## Reinserting the deleted disks

On each outermost deleted region, elimination replaces its
internal weights by three effective conductances added to its
boundary edges. Ignore additions between exterior corners.
Both $Y$ and $H$ on the retained vertices solve the reduced
problem. On the removed vertices they extend by the same
harmonic interpolation from the three corners. At fixed $Y$
this interpolation is fixed, since its coefficients are the
barycentric coordinates of the removed positions. The three
corners are generically noncollinear, as in the
[compensated scaling proof](support.md#an-internal-scale-direction).
The rank is therefore at most $a-1$.

Conversely hold the removed internal weights fixed and vary the
retained edges. The change of the reduced weights is an ordinary
translation by a fixed vector. Thus the generic full-rank set of
the reduced problem is attained with positive weights. Every
reduced tangent fixing its planar positions lifts, keeping the
removed planar positions by the same interpolation. One may
work before dividing by scale, since the radial tangent acts
trivially on both $Y$ and $H$. This proves the reverse inequality.

## Distribution at every size

Count disks with ordered exterior vertices, unlabelled interior,
and a specified interior root when indicated. Let $D(y)$ count
all unrooted fillings by interior size, including the empty one.
Define $z$ by $z=y(1+z)^4$ and $z(0)=0$. Then the number of
rooted disks of size $b$ with height rank $a-1$ is
$$
 \boxed{\displaystyle
 \frac1{2a+1}\binom{3a}{a}\,[y^{b-a}]D(y)^{2a+1},\qquad
 D(y)=(1-z)(1+z)^2 .}                                           \tag{2}
$$
Indeed, deleting as above leaves precisely a rooted disk with
only strict ancestors as separators. Conversely fill its $2a+1$
faces independently with arbitrary disks. All inserted vertices
are removed on reduction, and every old separator is retained.
The face decomposition is unique by nesting and the ordered
exterior determines every interior labelling by propagation.
If $C(t)$ counts the possible reduced rooted disks, we obtain
$$
                  yD'(y)=D(y) C(yD(y)^2).
$$

For a direct derivation of $D$, let $D_p$ count fillings of
the $p$-gon, $D_2=1$, $D_3=D$. Put
$B(x,y)=\sum_{p\ge2}D_p(y)x^{p-2}$.
By [peeling one face](rooted_support.md#independent-enumeration),
$$
      D_p=\sum_{j=2}^{p-1}D_jD_{p-j+1}+y(D_{p+1}-DD_p)
                      \qquad (p\ge3).
$$
The subtracted fillings use the old diagonal, cutting off a
triangle with an arbitrary filling. Therefore
$$
             x^2 B^2+(y-x(1+yD))B+x-y=0 .
$$
Substitute the unique series $x=y+O(y^2)$ annihilating
$2x^2 B+y-x(1+yD)$, which exists since the linear coefficient
in $x$ at the origin is $-1$. Write $r=x B$ on this solution.
The equation and its $x$ derivative yield
$r^2=x-y$ and $2r B-(1+yD)B+1=0$. Combining with the vanishing
linearization gives $y=x^2/r$. Thus $z=x/y-1$ gives exactly
$z=y(1+z)^4$ and $D=(1-z)(1+z)^2$. Now
$$
 t=yD^2=z(1-z)^2,\qquad C(t)=yD'/D=z/(1-z).
$$
Lagrange inversion gives
$[t^a]C(t)=\binom{3a}{a-1}/a$, proving (2).

## Exact checks

The [program](rooted_rigidity.py) constructs the force matrix
directly modulo $1000003$ at positive integer weights. It checks
all grounded solves, the planar ranks, the force equations and
the predicted rank for every root, including excluded disks.
All 136,248 cases through seven interior vertices pass on the
first settings. At seven the counts in increasing rank order are
$$
           (12180,14568,18732,22935,24024,18564,7752).
$$
They agree with (2). The [receipt](rooted_rigidity.json) also
gives the distribution at size 47 using Lagrange inversion.
For $h=2a+1$ and $d=b-a>0$ the coefficient in (2) is
$$
 \frac{h}{d}[z^{d-1}](1-3z)(1-z)^{h-1}(1+z)^{2h+4d-1}.
$$

The tower checks repeatedly insert a new vertex inside a face
incident to the previous vertex, and use the last vertex as
root. In this family at twelve sizes through 47 the program
recovers the full edge list by the spatial inverse and checks
(1) against the direct derivative using the two Laplacian
solves. At 47, in the order $\det S$, Jacobian, $\det F$, $g$,
the residues are $169667,148189,975361,907284$.
The largest unreduced matrix products use fewer than 150 terms
bounded by $1000003^2$ and the final scalar checks use Python
integers. These finite checks are independent of the argument
by generic rigidity.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B rooted_rigidity.py | cmp - rooted_rigidity.json
~~~
