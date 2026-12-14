# Exact support before integrating the triangle

Use the [oriented disk integral](README.md) at even $h>0$, with
velocity $D$ moving $P_1$ along $P_1-P_0$. In a simple triangulation
a separating triangle is a three-cycle other than a face or the outer
triangle. Count only the interior vertices strictly inside its disk.

**Support rule.** A necessary condition for a nonzero density is

* no separating triangle, or
* just one, containing 1 and excluding 0, with an odd number of
  vertices strictly inside it.

This applies to every scalar insertion multiplying the form.
The [pinned flex argument](disk_support.md) proves the converse for
the unweighted form at every even size and gives the rank of the
six directed motions as functions of the lengths.
For $h=2,4,6$ it is also sufficient for the unweighted form to be
nonzero at some positive point. These are statements before integrating
over times and before adding different graphs.

| $h$ | All | Multiple separating triangles | One with wrong corners | None | One allowed, by inner size $1,3,5$ | Nonzero |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 0 | 2 | 0 | 1, 0, 0 | 1 |
| 4 | 68 | 55 | 7 | 3 | 2, 1, 0 | 6 |
| 6 | 2,530 | 2,303 | 130 | 52 | 31, 2, 12 | 97 |

## An internal scale direction

Work modulo common scaling and allow one additional variable $u$
for the change of the exterior corner. This gives dimension $3h$.
The top form is $\rho_h\wedge\Theta_h$, and inserting $\partial_u$
gives the desired form on the projective variables since $h$ is
even and the metric is independent of $u$. If the $2h$ rows of
$dY$ are dependent, the top form is zero. Otherwise it suffices
to restrict $\rho_h$ to the $h$-dimensional common kernel of these
rows. Call this kernel $H$. Subtracting a common scale tangent has
no effect, since $dY$ kills it and $dM=M$ on it gives zero in
$dM\,M^{-1}\wedge dM$.

Fix a separating triangle with corner set $S$ and strictly inner
vertex set $I$. Its harmonic interpolation is a matrix $L$ with
three columns, so $Y_I=LY_S$ and $L\mathbf1=\mathbf1$.
The three corner positions are generically affinely independent.
Indeed the spherical triangulation obtained by adding the exterior
face remains connected upon removal of two vertices. One can
detour around a removed vertex along its cyclic link, which remains
connected if one further vertex has already been removed. The
vertex-disjoint paths theorem gives three disjoint paths from
$S$ to the three exterior vertices, including paths of length zero
for shared vertices. Take the conductances on these paths to
infinity with the others fixed. The Dirichlet energy has a bounded
competitor constant along each path. The harmonic minimizer
therefore sends the three corners to distinct prescribed vertices
in the limit. Noncollinearity follows on a dense open set by
rationality, simultaneously for all separators.

For a scalar test function on vertices vanishing at the three
exterior points, use the coordinates $z_I-Lz_S$ and the remaining
interior coordinates. In these coordinates the energy splits into

1. the inner Dirichlet matrix $M_I$ acting on $z_I-Lz_S$,
2. the outside energy with the Schur complement of the inner disk
   added on $S$.

The Schur complement has zero row sums and is a sum of three
side energies $g_{ab}(z_a-z_b)^2$. Scale all edges strictly inside
the triangle, leaving its sides out. This scales $M_I$ and these
three effective conductances, preserving $L$. Compensate on each
available side by taking $\delta t_{ab}=-g_{ab}$. If a side joins
two exterior points, it is absent and its energy has no effect
on the grounded metric or interior equations. The resulting
tangent $v_I$ fixes all $Y$, with $du(v_I)=0$, and
$$
 M=\begin{pmatrix}M_I&0\\0&M_{\rm out}\end{pmatrix},
 \qquad
 dM(v_I)=\begin{pmatrix}M_I&0\\0&0\end{pmatrix}
$$
in the fixed coordinates at the point. This tangent is nonzero
modulo common scaling, since $I$ has positive size and at least
one interior vertex lies on the separator.

For $w\in H$ with $du(w)=0$ all three positions on $S$ are fixed.
Differentiating the affine interpolation shows $dL(w)=0$.
Thus $dM(w)$ in these same coordinates is block diagonal too.
Consequently
$$
 (dM\,M^{-1}\wedge dM)(v_I,w)=0 .
$$
On any $w\in H$ the same matrix has only off-diagonal blocks,
by the displayed form of $dM(v_I)$.

## Consequences for the Pfaffian

Two distinct separating triangles have nested or disjoint interiors
by planarity. Their two scale tangents are independent modulo common
scaling. To see this, the image of $M^{-1}dM(v_I)$ is precisely the
space of functions supported on $I$, and this map is the identity
there. A nested pair has strictly nested supports, because at least
one corner of the smaller triangle is strictly inside the larger
one. A disjoint pair has nonempty disjoint supports. In either case
the union omits an interior vertex, namely an interior corner of an
outermost triangle. No nonzero linear combination of the two maps
can be a multiple of the identity. Hence in any top-degree term on
$H$, both scale directions would have to pair with the single
exterior variation, which is impossible. Formally, contracting
each with a metric two-form gives a multiple of $du|_H$, and a
single metric two-form also vanishes on the two scales together.

With one separator, a nonzero Pfaffian requires the pairing of the
inner scale with some vector of nonzero $du$. It uses one row of each
block. Every other pair of tangents can be taken in $\ker du$, giving
only block-diagonal entries. The two block sizes must therefore be odd.
If 1 is absent, the three corners stay fixed even for the exterior
variation, so all entries on the inner scale vanish. If both 0 and 1
belong to $S$, sliding $P_1$ along the line $P_0P_1$ preserves the
barycentric coefficient of the third corner in every row of $L$,
since $Y_I$ and the third corner are fixed. This is the only column
of $L$ used by a grounded scalar function. The derivative of the
change of coordinates again vanishes, and so does the whole
Pfaffian. This proves necessity on the dense set above, hence
everywhere by regularity for positive times.

## Positive witnesses

The [script](support.py) uses the [enumerated triangulations](tri.py)
and tests the rule on every disk through $h=6$ in the table.
The integer weights, between 1 and 99,999 inclusive, are derived
deterministically from the disk and edge indices. The modulus is
the prime 1,000,003. All grounded determinants are units. The
matrix of $dY$ is multiplied in each coordinate block by $M$,
and the final edge column is replaced by the exterior variation,
fixing the final edge as projective section. After finding a basis
of its kernel, for basis directions $a,b$ put $Z_a=dM(a)$ and
form
$$
 Z_a M^{-1} Z_b-Z_b M^{-1} Z_a.
$$
The code sums the Pfaffian over row pairings and all ordered
pairings of the tangent basis. The common $(-1/2)^{h/2}$, positive
metric denominator and invertible volume changes can be dropped for
testing zero. Each [listed residue](support.json) proves nonvanishing
at a rational positive point, since the kernel calculation has full
row rank and all pivots are units. The omitted disks are covered
by the preceding geometric vanishing proof. No modular zero is
used to infer a rational identity.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B support.py | cmp - support.json
~~~
