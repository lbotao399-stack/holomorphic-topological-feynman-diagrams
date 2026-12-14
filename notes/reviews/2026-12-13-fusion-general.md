# Independent review of the single-configuration fusion complex

I checked the [generic proof](../../explore/iib-bcov/operator/fusion-general/README.md)
and tested both maps on additional configurations. The result applies
to one generic conserved tuple at a time. It does not give a polynomial
primitive common to configurations sharing some final momenta.

## Dual lift and signs

In the notation of the proof, a reciprocal array with $P^t A$
symmetric comes from a symmetric matrix of pair weights by a left
inverse of $P$. Diagonal weights have no effect on transverse
motions. The common and longitudinal shifts vanish on the sum-zero
motions. The ten skew motions exhaust the kernel of the edge tests
by pairing a momentum relation against every momentum in turn.
In particular the local dimension after one fusion is $4n-19$,
and the original one is $4n-15$.

The dimension check on formal edges subtracts $n$ independent row
relations and $\binom{n-5}{2}$ additional relations. To check the
intersection, a symmetric matrix with columns in $K$ and off-diagonal
entries $b_i+b_j$ sends $P$ to zero. After removing
$\mathbf1 b^t+b\mathbf1^t$, its diagonal entries times the respective
momenta must all equal the same covector. Nonparallel momenta force
that covector and all remaining diagonal entries to vanish. Thus
polarized quadratics modulo the row sums have exactly the stated
dimension.

For a functional killing the trace map, the three merged evaluations
at a triangle sum to zero. Filling a skew three-by-three block with
these row sums leaves one oriented circulation. The endpoint
residuals $r_{ij}$ are opposite on reversing $ij$. Summing at $i$
cancels terms in pairs by skewness. The free circulation on $ijk$
changes $r_{ij},r_{jk},r_{ki}$ by equal amounts. Triangles through a
single vertex therefore remove every residual. No division by the
number of slots is necessary.

After imposing all row constraints,
$x(ij,Q(z))=(z_i-z_j)B_{ij}(z)$. Polarization of
$B(z)z=z\cdot c(z)$ gives
$B(z)w+B(w)z=z\cdot c(w)+w\cdot c(z)$ with entrywise products.
Contracting with $z\cdot w$ gives equation (1) with the plus sign.
Equivalently the coefficient of $t^2$ in
$\sum_i(z_i+t w_i)^3 c_i(z+t w)$ equals three times that expression.
The square-independence argument works at $n=10$ already, with nine
squares among the ten coordinate and pair-sum squares in four variables.
The argument uses simultaneous nonempty open conditions, permissible
on the irreducible space of all $K$ containing $\mathbf1$.

Once $c$ vanishes, the trilinear tensor extends by alternation because
its prescribed entries agree whenever two slots belong to $K$.
The corrective circulation at $(ij,ik)$ contributes
$+z_i z_k\omega(e_i,e_j,e_k)$ and the one at $(ij,jk)$ contributes
$-z_j z_k\omega(e_i,e_j,e_k)$. Thus subtraction kills exactly the
remaining quadratic relations. The circulation ambiguity after descent
is precisely an alternating three-form on the five-dimensional slot
quotient, of dimension ten. This proves the stated exactness and both
rank formulas.

## Independent finite-field calculation

The [replay](2026-12-13-fusion-general.py) uses no fusion code from the
construction. It evaluates a form on motions supported on two slots
$i,j$ with velocities $v,-v$ for $v\in\ker p_i\cap\ker p_j$.
The only nonzero entries are $+p_k(v)$ at $ik$ and $-p_k(v)$ at $jk$.
On each configuration and every first fusion, the replay finds enough
independent rows to span the full dual to the reciprocal space. It
indexes the second fusions by their complete partitions. For the
exterior map it wedges each first edge with the sum of all original
edges joining the two further blocks. For every partition the sum of
these columns is checked to be zero. The two map ranks are then
computed separately by ternary elimination.

The tests are over $\mathbb F_3$. All individual momenta on each
tested configuration and its first fusions are nonzero and span five
dimensions. The motion constraints therefore have full row rank.
A chosen modular motion lifts by solving these constraints on any
invertible pivot minor. The lift may use other slots, even if the
tested motion had only two. Thus the modular witnesses are valid lower
bounds on the generic characteristic-zero ranks. The opposite bounds
follow from the product being zero and the two observed ranks summing
to the intermediate dimension.

| Waves | Partitions | Intermediate dimension | Trace rank | Exterior rank | Scalar freedom |
|---:|---:|---:|---:|---:|---:|
| 10 | 750 | 945 | 655 | 290 | 95 |
| 12 | 1,705 | 1,914 | 1,396 | 518 | 309 |
| 14 | 3,367 | 3,367 | 2,557 | 810 | 810 |
| 17 | 7,820 | 6,664 | 5,296 | 1,368 | 2,524 |

The script also verifies the independence of the restricted squares at
every label. Run `python -B notes/reviews/2026-12-13-fusion-general.py`
to reproduce the [recorded ranks](2026-12-13-fusion-general.json).

## Prescribing a star of faces

I also checked the [sharp star threshold](../../explore/iib-bcov/operator/fusion-general/star.md).
The reduction to unprescribed columns uses exactness on the full
configuration twice, first to subtract a common solution, then to
lift any class with zeroes on the missing faces. Every disjoint pair
retains at least one face. For edges avoiding the centre the two extra
sums in $\sum_k h_{ijk}$ cancel by exchanging the other two labels
in the disjoint-pair entries. This forces the only potentially nonzero
triangle sum, the one containing the centre, to vanish. The same
identity gives the missing merged rows. Hence the full row lift exists.

In the notation there, the residual $F(z)=B(z)z$ is unchanged by
triangle circulations by alternation in the two copies of $z$.
The total edge relation gives $\sum F_i=0$, and skewness gives the
cubic and the polarized fourth-degree equation. For an independent
base check I evaluated these three identities on 128 pairs of points
of a different five-plane in ten coordinates over the field with
1,019 elements. The [short replay](2026-12-13-fusion-star.py)
uses the values of $z_iw_i(a_j b_k+b_j a_k)$ on those points for
the polarized test on the coefficient of $a_j a_k$ in $F_i$.
The ranks in [the receipt](2026-12-13-fusion-star.json) are 105
on that test, 140 adding the cubic, and 144 adding the quadratic
sum. These are lower bounds in characteristic zero. The skew-matrix
families killing the plane, then also killing the unit column, give
the matching kernel dimensions ten and six.

For the induction, only the last two equations descend automatically
on deleting coordinate $l$ after setting $z_l=0$. At the first step
$d=6$ the pairwise intersections carry nine remaining squares on
four variables, within the ten-dimensional quadratic space. The
inequality improves thereafter. Thus the section matrices agree
on common indices. Each residual quadratic vanishes on at least
three distinct linear hyperplanes, so vanishes globally. Restoring
the sum relation gives the unit-column condition. The remaining
squares on a single section are independent already at $d=5$.
Consequently the skew matrix has support on the prescribed labels
and factors through a space of dimension $\max(0,k-n+5)$.
The exhibited $B_{ij}=A_{ij}(z_i+z_j)$ realizes every such matrix
by skew completion on the independent quadratic relations. This
proves the claimed binomial codimension, with the first failure
of universal extension at $k=n-3$. The result concerns linear
prescriptions on a single configuration only.
