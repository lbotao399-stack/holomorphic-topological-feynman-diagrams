# A uniform denominator for the active periods

Consider the [resummed density](tail_pfaffian.md) on an active
disk with $b=2k+1$ interior vertices. Use positive chord lengths
$t_e$ before fixing the root total. Wedge with the two blocks
of position differentials, as in the [three-vertex calculation](small_tail.md#three-active-vertices-in-length-variables).
Write $L$ for the interior Laplacian grounded at the exterior
triangle, $M$ for the minor deleting the root, $U=\det L$,
$D=\det M$. Take the root first. Use the unit coordinate triangle
and the radial orientation. The following includes neither the
disk sign nor the constant position density.

**Theorem.** In projective length coordinates the coefficient
against radial volume is
$$
               \frac{P(t)}{U^{b+5}D^{k-3/2}},                 \tag{1}
$$
where $P$ is a homogeneous polynomial over the rationals of degree
$b(b+2)+(b-1)(k-3/2)$. A polynomial insertion homogeneous of
degree $j$ in the face area fractions can be included by increasing
the exponent of $U$ by $j$ and the numerator degree by $bj$.
Every nonzero numerator monomial after collection has an
absolutely convergent integral on its own.

Thus at five active vertices the bare integrand is a polynomial
of degree 37 divided by $U^{10}\sqrt D$. At three the bound
recovers the largest pole eight in the exact calculation.
The denominator at five is sharp on **all twelve** rooted
elementary orbits, as proved below. At the minor $D$,
[the coplanar force calculation](rooted_minor.md) now proves
sharpness on every elementary disk of odd size greater than one.

## Partial pairings in unnormalized coordinates

Write $p$ for the column of lengths from the root to the
other interiors, $T$ for its total including edges to the
exterior, and $a$ for twice the polygon area with length
increments, before dividing by $T^2$. Put
$$
 A=dM\,\operatorname{adj}(M)\wedge dM,\quad
 R=D\,dp-dM\,\operatorname{adj}(M)p,\quad
 B=2a\,dp-p\,da.
$$
Differentiate the area at fixed positions. For $0\le r\le k$
let $F_r$ be the sum over partial matchings of the $2k$ rows
with exactly $2r$ unpaired. A pair $i<j$ contributes $A_{ij}$,
each singleton $i$ contributes $R_i$, with exterior signs
restoring row order. Let $G_r$ be the same sum replacing
one $R_i$ by $B_i$ in all possible ways, with $G_0=0$.

The length form before wedging with positions is
$$
 D^{3/2-k}\sum_{r=0}^k
 \frac{2^{r+2-2k}(r+1)!}{U^{r+2}}
        \left(6aF_r+\frac D2G_r\right).                      \tag{2}
$$
To check, the normalized curvature and two one-form columns
become $A/(4DT)$, $R/(2DT)$, $B/(4T^3)$.
The determinant gives $T^k/\sqrt D$ and the inverse Schur
complement $DT/U$. The $(2r-1)!!$ counts of pairings on
the singles cancel the identical divisor in the Pfaffian
formula. All powers of $T$ cancel, giving (2).

## The pole along the spanning-tree polynomial

Contract the three exterior vertices to a common ground.
The resulting graph remains connected on deletion of any one
vertex. For an interior vertex this follows from the original
triangulation remaining connected after that deletion. For the
ground it follows by following a path of adjacent interior faces.
Each face contains an interior vertex and each common chord
has an interior endpoint. Thus $U$ is irreducible. Indeed the
spanning-tree expansion is multiaffine and any factors would
partition its variables. By homogeneity every tree would then
have the same count from each part. All edges of a cycle must
belong to one part, by extending a cycle minus one edge to a
spanning tree and exchanging edges. Any two incident edges
belong to a cycle since deleting their common endpoint preserves
connectivity. This includes a pair of parallel edges. So all
edges would be in the same part.

The harmonic position columns $Y_x,Y_y$ solve
$LY_c=b_c$, where $b_c$ lists lengths to the exterior vertex
of coordinate $c$ equal to one. Use
$$
 E_c=db_c-dL\,Y_c,\qquad dY_c=L^{-1}E_c.
$$
The two wedges thus contribute $U^{-2}$ times the two wedges
of $E_c$. We can calculate orders at $U=0$ by inverting any
polynomial coprime to $U$. Put
$$
 v=\binom{1}{M^{-1}p},\qquad
 z_c=\binom{0}{M^{-1}(b_c)_{\rm nonroot}},\qquad
 N_c=D v^{\mathsf T} b_c,\qquad Y_c=z_c+vN_c/U .
$$
All $z_c,v$ are regular along this divisor by $\deg D<b$.
The polynomial $N_x$ has degree $b$ and is not a multiple
of $U$. Setting just the edges to the first coordinate vertex
to zero gives $N_x=0$ with $U>0$, and $N_x>0$ for positive
lengths. In particular we may divide by $N_x$.

Use the $2b$ regular rows
$$
 C=U E_x,\qquad F=E_y-(N_y/N_x)E_x.
$$
This costs another $U^{-b}$ in the position wedge. Every area
determinant is regular after multiplication by $U$, since the
coordinate change to $(U Y_x,Y_y-(N_y/N_x)Y_x)$ has determinant
$U$ and regular entries when applied to the positions. Use the
same change on the exterior positions. This treats $a$ and $B$
as well since only the length factors in $a$ are differentiated.

The important further cancellation occurs on the singles. Since
$C=U(db_x-dL\,z_x)-N_x dL\,v$, modulo these rows,
$$
 R=-D(dL\,v)_{\rm nonroot}
    \equiv -\frac{DU}{N_x}(db_x-dL\,z_x)_{\rm nonroot}.
                                                               \tag{3}
$$
Each $R$ can therefore be counted as one factor of $U$ in
the full wedge. The largest pole orders in the $r$th term are
$$
 \begin{array}{c|c}
 \text{summand}&\text{order at most}\\ \hline
 a F_r & (r+2)+2+b+1-2r=b+5-r\\
 G_r,\ r\ge1 &(r+2)+2+b+1-(2r-1)=b+6-r .
 \end{array}
$$
In the original formula with $D^{3/2-k}$ removed the only
possible poles were at $U=0$, by Cramer's rule. After clearing
$U^{b+5}$ the resulting polynomial form is horizontal for
common scaling. Its coefficients are proportional to the signed
list of the $3b$ lengths, hence their common scalar multiplier
is polynomial because these lengths have no common divisor.
This is $P$. Scale invariance against radial volume gives its
degree. The area observation gives the assertion for insertions.

## From absolute convergence to individual periods

Absolute convergence for (1) follows from the
[active estimate](split_boundary.md#absolute-convergence-of-the-active-series)
by summing before integration. The usual change to positive
lengths uses the harmonic solution and the linear fibre
coordinates. It is regular for generic lengths by the same
triangular rigidity argument as in the [support theorem](tail_pfaffian.md#rooted-support-theorem).
Face fractions are bounded.

Fix one length to one. Partition the remaining orthant into
dyadic boxes and rescale each box to the same unit product
$[1,2]^{3b-1}$. The two positive tree polynomials vary by at most
a fixed factor on each box, independent of its lower corner.
The integral of the absolute value of a polynomial on the unit
product is a norm on a fixed finite-dimensional space. Hence it
bounds the absolute value of each coefficient there with a
uniform constant. Distinct original monomials remain distinct
after fixing one length by homogeneity. Undoing the box changes
therefore bounds the absolute integral of each monomial by a
constant times the integral of the absolute combined density.

Take $a_0=b+5+j$ and $q=a_0+k-3/2$. For a single numerator
monomial $\prod t_e^{m_e}$ identify parallel edges at the
ground and let $\alpha$ on each bundle be the sum of $1+m_e$
over that bundle. As in the [two-variable evaluation](small_tail.md#evaluation-with-the-root-fixed),
hold ground and root at zero and a unit vector, respectively,
now in dimension $2q$. The resulting ordinary position integral is
$$
 \frac{\prod_e m_e!}{\Gamma(a_0)}
 \int\prod_{\text{bundles }ij}|x_i-x_j|^{-2\alpha_{ij}}
        \prod_{\text{nonroot }i}\frac{d^{2q}x_i}{\pi^q}.
$$
Indeed the common scale has gamma shape
$\sum\alpha-(b-1)q=a_0$, with exponential rate $U/D$.
The Gaussian integrations leave $D^{-q}$ before taking that
scale integral. All interchanges for a single unsigned term use
positivity, and the result is finite by the box argument.
In particular the five-vertex bare case gives four integrations
in dimension 21.

## Sharpness at five and the two grounded graphs

Order the exterior corners first and assign label three to the
root. The [program](active_poles.py) marks every interior label
of every elementary disk of size five. Group by the six exterior
permutations and the 24 orders of the other interior labels,
reversing faces on odd exterior permutations. There are 60
rooted disks before this grouping, giving twelve orbits. Each
entry in the [receipt](active_poles.json) records the original
disk and root labels, the representative chords in order, the
orientation, and a nonzero numerator value on a positive list.
The permutation sign of the four rows, the fifth power of the
exterior sign on the position blocks and the edge permutation
sign combine to give the disk sign change in all 1,728 tests.

For each representative set the lengths in order to
$1+((7i+3i^2)\bmod 17)$ starting with $i=0$. The program checks
(2) by two formulas and compares with the independent normalized
Pfaffian, using a radial vector and a basis of the position
kernel modulo this vector. In the two formulas for $P$ the
exterior product of the four-form with the ten displayed rows
is computed by restricting to their kernel and multiplying by
a complementary determinant, dividing by the determinant of
the full basis with the radial vector first.

* At $U\ne0$ use $E_x,E_y$ and the unmodified $A,R,B,a$.
  Extract $U^{-4}$ from (2). The remaining multiplier in the
  numerator is $U^4$, since the position determinants cost $U^2$.
* At $D N_x\ne0$ use $C,F$, the transformed areas, and the
  right side of (3) divided by $U$ in place of $R$. The remaining
  powers multiplying $F_r,G_r$ in the numerator are $U^r$ and
  $U^{r-1}$ respectively, omitting $G_0$. This works even
  at $U=0$.

Now vary any one edge on which the tested determinant depends.
For that edge set the length to $-a_0/a_1$ for determinant
$a_0+a_1t_e$. The other determinant is nonzero in every test.
The program evaluates $P$ directly there, using the second
formula for the 180 tests on $U$ and the first for the 162
tests on $D$. **Every value is nonzero.** Any nonconstant
common factor would involve at least one edge, and the tested
determinant is linear in that variable. Its specialized slope
is nonzero, so its root would force $P=0$ as well. This proves
sharpness including possible individual factors of $D$. The
negative lengths here are algebraic evaluations only.

~~~sh
python3 -B active_poles.py | cmp - active_poles.json
~~~

## Three exact integrations and five reduced densities

Identify the exterior vertices as one ground. After consolidating
parallel lengths only two graphs occur.

* The join of an edge and a four-vertex path has one universal
  vertex grounded. The root is the other universal vertex,
  an endpoint of the path or an internal path vertex.
* In the octahedron the root is opposite or adjacent to ground.

The [bundle calculation](active_bundles.py) obtains exactly these
five possibilities by trying the 24 orders of the nonroot
vertices. Label the root zero and ground five. Use the least
lexicographic sorted list of simple edges, then the least
permutation of the four labels realizing it. This fixes the
transport when different disks with the same graph are added.

In each case exactly three bundles have two edges and nine
have one. For each pair of total $s_i$ use lengths $s_i z_i$
and $s_i(1-z_i)$ in the order of the representative. Neither
$U$ nor $D$ depends on $z$. The Jacobian in radial measure
is $s_1s_2s_3$ since all three ratios are scale invariant.
Thus the signed numerator in each class is the polynomial
of degree 40
$$
 \sum_T 24\,m_T\,\epsilon_T\,s_1s_2s_3
           \int_{[0,1]^3} P_T(t(s,z))\,d^3z .                  \tag{4}
$$
Here $m_T$ counts the original disk and root pairs in the orbit
and $\epsilon_T$ is its representative disk sign. This is the
labelled sum, with the position density and overall tail factors
still outside. The other nine lengths are unchanged. The
projective dimension is now eleven.

**Exact cubature.** The degree in each ratio is at most six
and total degree in the three is at most ten. To prove this,
fix the simple lengths and use the $E_x,E_y$ version of (2).
Take the radial section by fixing one of the nine singleton
lengths. The harmonic positions are affine in the three ratios.
Altering one ratio separately moves all positions parallel to
its exterior side. Each position area determinant has total
degree at most two, at most one in each separate ratio. If a
ratio belongs to the root, the determinant for its two exterior
neighbors does not change along that ratio.

In the ten equilibrium rows the three ratio columns are
constant in the ratios. A column for one ratio has just the
corresponding exterior displacement times its total in the
two rows for its interior vertex. All other columns are affine.
The curvature and $R$ have constant coefficients and vanish on
ratio directions, since $M,p$ depend only on totals. This
leaves two possibilities in the full determinant.

1. All three ratio columns go to equilibrium rows. At most
   seven further entries there depend on ratios. In the direction
   of a single ratio the varying part lies in the five-dimensional
   space of displacements parallel to its exterior side. Since
   one of the constant columns already belongs to this space,
   at most four powers of that ratio can occur. The factors
   $a,B$ contribute at most three powers in total and two in
   each ratio. Indeed only the root pair can introduce an
   extra varying length into a polygon increment. When both
   lengths occur, the determinant of their two displacements
   uses the fixed exterior side.
2. One ratio column goes to $B$, necessarily from the root pair.
   The ten rows now contribute degree at most eight, at most
   five for the missing ratio and four for each other one.
   Only the explicit length derivative of $a$ contributes
   on this column. It has degree at most two in total and one
   in the missing ratio, by the same exterior-side observation.

This argument for positive totals is polynomial, so it also
applies to the two divisor tests. Center each ratio by
$u_i=2z_i-1$ and average independently over sign changes.
It suffices to integrate the monomials $\prod u_i^{2p_i}$
with $0\le p_i\le3$ and $\sum p_i\le5$. Their moments are
$\prod(2p_i+1)^{-1}$. Interpolate on $\lvert u_i\rvert=q_i/4$
with $q$ in the same index set. The tensor Newton basis with
nodes $0,1/16,4/16,9/16$ in the squared variables is triangular
on this downward closed set with nonzero diagonal. The program
solves and rechecks all the moment equations over the rationals.
After restoring signs the formula uses 195 points.

**Results.** In each graph take total lengths
$1+((13i+5i^2)\bmod 37)$ in the indicated order starting with
zero. In the last two columns change just edge $01$ to kill
the specified determinant as in the preceding tests. The entries
are signs of the complete polynomial (4) at these lists. The
[exact values](active_bundles.json) include all individual
summands before addition.

| Graph and root | Representative disk and root pairs | Positive list | On $U=0$ | On $D=0$ |
|---|---|---:|---:|---:|
| Join, universal | (113,4), (115,4) | + | + | − |
| Octahedron, opposite | (206,6) | + | + | + |
| Join, internal | (113,5), (115,5), (115,7) | − | − | − |
| Octahedron, adjacent | (206,3), (206,4), (206,5) | − | − | + |
| Join, endpoint | (113,3), (115,3), (115,6) | − | + | − |

In all five graphs deleting ground leaves a connected graph
and deleting any other vertex preserves connectivity. The same
holds after identifying ground and root and omitting any loop.
Indeed the remaining four vertices induce a connected graph and
each is adjacent to the identified vertex. Thus $U,D$ remain
irreducible by the tree argument above. The last two tests
prove that **both denominator exponents remain sharp after all
three integrations and the specified signed grouping**. These
are statements about the reduced functions. Their remaining
integrals and the full signed six-point coefficient are open.

~~~sh
python3 -B active_bundles.py | cmp - active_bundles.json
~~~
