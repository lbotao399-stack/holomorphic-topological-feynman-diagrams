# A joint upper bound for matchings and stars

For the [matching sum](matching.md) and the
[two star sums](star_bounds.md) in the sixth Hermite mean,
the following estimate includes every allowed multiplicity.
$$
                     H+H_3+H_5<\frac{34}{25}.
$$
It strengthens the previous sum of separate upper estimates. The
change is to impose [residual hulls](paths.md#counting-possible-positive-contributions)
at the same time as the flip tests and to bound a single weighted
sum over the three families.

## One possible active set

For a matching choose as pivot any of the six labels. For either
star take the center as pivot. Use [one positive offset](offsets.md)
at the pivot. An inactive group in an active face consists of
whole remaining components.

For a fixed expanded disk and pivot the active labels are uniquely
determined. Delete the union of the strict interiors of separating
triangles whose strict interior misses the pivot. Every inactive
label is deleted since it lies strictly inside its insertion face.
Conversely, any triangle enclosing an active vertex has only
active or exterior corners. Indeed a triangle using an inactive
vertex is contained in the closed face of its insertion. On the
active disk, a triangle with $u>0$ strictly interior vertices but
no strictly interior pivot gives a singular block. Its $3u$ local
edge weights satisfy $3u$ homogeneous equations with a nonzero
scale vector in their kernel. Here all nonpivot active vertices
have just one required neighbor in the support. Hence no active
label is deleted, as claimed.

As in the [center calculation](star_bounds.md#removing-the-center-thresholds),
use the active gauge $m_{\rm pivot}=1$. For a matching this just
means treating the pivot pair as a one-leaf star. Either the
pivot inequalities are impossible, or the positive normalized
solution rescales to the required pivot offset. This does not
affect the determinant sign. The inserted equations have unit
offsets in their own faces. In particular two pairs inserted in
the same face are treated together as a four-label problem.
Keeping the gauge and giving every other expanded label offset
$\epsilon$ continues each regular solution with the same sign
to all sufficiently small positive $\epsilon$. Indeed the
inserted weights scale by $\epsilon$, and the active block has
a unique affine perturbation by invertibility. Consequently
the forest tests with all incident active gauges from the
[star calculation](star_bounds.md#necessary-signs-and-counts)
apply to every pivot here.

## Three incompatibilities

At fixed positions and thresholds, two expanded disks cannot
both contribute positively in any of the following cases.

1. **A single flip of expanded disks.** Use the common gauge and
   a common sufficiently small $\epsilon$ as above. Both expanded
   linear systems restrict the same system on their union. The
   [flip argument](matching.md#packing-opposite-signs) applies.

2. **Identical or flipped active disks with only single-pair
   insertions.** Require each insertion face of both disks to
   have at most two inserted labels. With the same active disk
   the [two-label calculation](hermite.md#all-integrated-coefficients-at-two-positions)
   gives at most one positive inserted solution across its disks
   per occupied face. With a flip on the active disk use the flip
   argument there. The products of inserted signs agree, since the
   two-label sign is constant independent of the oriented face, and
   the number of inserted pairs is the same. This uses the
   [product orientation](offsets.md#passage-to-zero-offsets) in
   the insertion law. To recognize this test compare the two
   active edge masks including the exterior sides. Their symmetric
   difference of size at most two implies identical active label
   sets because each active label has degree at least three.
   The size condition on insertions holds precisely when each
   of the deleted interiors used above contains at most two labels.

3. **Separated residual hulls.** For a leaf $i$ with unique
   required neighbor $k$, the fixed threshold gives
   $X=(Y_i-p_{ik}Y_k)/(1-p_{ik})$. For an active nonpivot leaf
   this is strictly inside the convex hull of its active-disk
   neighbors other than $k$. The three-neighbor case is excluded
   by genericity as in the [path bound](paths.md). For an
   inserted label use the expanded neighbors other than $k$,
   and add $Y_i$ itself. Indeed at its unit offset
   $$
      X=\frac{Y_i+\sum_{j\ne k}t_{ij}Y_j}
              {1+\sum_{j\ne k}t_{ij}} .
   $$
   This convex combination has at least three noncollinear
   points. For a matching pivot the same formula holds on the
   active disk before rescaling. Enlarging that hull by including
   all expanded neighbors except $k$ preserves strict interior.
   Ignore the center in each larger star. A weakly separating line
   through any two of the nine positions at any tested leaf
   therefore excludes simultaneous contributions. For a matching
   the pivot threshold here is held fixed along with all others.
   For the larger stars the test is independent of all outgoing
   center thresholds.

Use the incompatibilities as edges of a graph on positive candidates.
Start a class with the candidate of smallest remaining degree.
Extend by the candidate of smallest remaining degree incompatible
with every current member. Remove each chosen candidate as it is
added, updating all degrees. Break ties by increasing expanded edge
mask, with bit $\binom j2+i$ for $i<j$. Start the next class
when no further extension is possible. This gives a partition
with at most one positive contribution per class. For a matching
take the least class count over the six pivots. The
[offset independence](offsets.md#invariance-and-splitting)
applies to the signed sum at the fixed thresholds. Each resulting
bound is uniform in those thresholds.

## One finite certificate

For $r=1,3,5$ write $S_r$ for the sum over supports of the
squared class counts above, with $r=1$ denoting the matchings.
The [checker](hulls.cpp) with the [prices](hulls.txt) verifies
on every one of the 55,239 [corner orbits](ternary.md#exact-certificate)
$$
 1000(120 S_1+26 S_3+29 S_5)
 \le -99999883 + L_{\rm area}+V_{\rm tree}.
$$
The first price is constant, followed by 11 area and 244 tree
prices. Their two statistic means are respectively
$-3542087242937/2100$ and $27223818104/15$. Thus
$$
 \mathbb E(120 S_1+26 S_3+29 S_5)\le\frac{59247537323}{2100000}.
$$

Let $J$ be the [matching box second moment](matching.md#averaging-the-target-boxes)
and $B_r$ the [star upper bound](star_bounds.md#integrating-the-star)
with $r$ leaves. Apply the same Cauchy–Schwarz estimates as there
and then weighted Cauchy–Schwarz over the three sums. This gives
$$
 H+H_3+H_5\le\sqrt{\frac{59247537323}{2100000}
   \left(\frac{15J^3}{120}+
   \frac{60 J\,\mathbb E B_3^2}{26}
   +\frac{6\,\mathbb E B_5^2}{29}\right)}
 <\frac{34}{25}.
$$
Here one may use $10^9 J<61396825$ and upper bounds
$254986024,2361833$ for $10^{12}\mathbb E B_r^2$.
Together with the [four-vertex paths](paths.md) this implies
$$
 46080 k_6^{\rm top}
   <R_{\ge5}-\frac{33756543083}{15445382400}.
$$
Indeed substitute $34/25+5/3$ and $\pi<355/113$ in the
[chamber identity](chambers.md#order-six). The remaining signed
sum $R_{\ge5}$ omits the five-leaf stars and includes all other
supports of size at least five. Its upper bound $109/50$ would
suffice for strict negativity. The [two-center estimate](two_centers.md) handles another 210
trees, leaving the sufficient condition $36/25$ for the reduced sum.

Reproduce the [receipt](hulls.json) with the dependencies used
for the [path calculation](paths.md).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B hulls.py | cmp - hulls.json
~~~
