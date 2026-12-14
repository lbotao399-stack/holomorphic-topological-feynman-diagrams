# The sharp threshold for prescribing first-fusion faces through one label

Use the [primary fusion spaces and maps](README.md) at a generic
configuration of $n\ge11$ conserved waves. Select $k$ first fusions
sharing a label $a$. On each selected face prescribe all scalar values
of the second fusions. Assume that the values agree at common
partitions and give the desired potential on each selected face.
The desired potentials on the entire configuration are reciprocal
and satisfy the two-form consistency equation.

**Theorem.** The codimension of the extendible prescriptions in the
space of these locally compatible prescriptions is
$$
 \boxed{\binom{\max(0,k-n+5)}{2}} .
$$
Thus every prescription extends if and only if $k\le n-4$. For
thirteen waves the last four sizes give the following result.
The rank is that of the trace map after deleting the columns of
the prescribed scalar values.

| Selected faces | Remaining columns | Rank | Compatibility equations still needed |
|---:|---:|---:|---:|
| 9 | 1873 | 1621 | 0 |
| 10 | 1816 | 1587 | 1 |
| 11 | 1760 | 1552 | 3 |
| 12 | 1705 | 1516 | 6 |

These are possible linear incompatibilities of arbitrary local
choices. No incompatibility of the physical graph sum follows.
In particular the theorem does not address polynomial dependence on
the final momenta.

## 1. The restriction problem

Call the selected faces missing and all other faces retained. Subtract
one global scalar assignment found by the [exactness theorem](README.md).
It now suffices to study zero prescribed potentials and local scalar
choices in the kernel on the selected faces. Let $D_0$ use just the
unprescribed columns and retained faces, and let $J_0$ be consistency
on the retained faces with zeroes elsewhere. The desired codimension
is $\dim(\ker J_0/\operatorname{im}D_0)$. Indeed extend the prescribed
scalars arbitrarily, take their image under $D$ and keep its
class in this quotient. It vanishes exactly when an adjustment of
the unprescribed entries gives a global kernel element. Surjectivity
to the quotient follows by global exactness applied with zeroes on
the missing faces. Local choices for any initial potentials exist
since on each missing face the disjoint pairs alone generate its
space and no disjoint pair of edges is missing on both sides.

Dualize as in the exactness proof. Every disjoint pair still has
an evaluation $x_{e,f}$ on at least one side. Extend these skewly
to both sides. For every triangle define
$y_{ij,k}=-\sum_{l\notin\{i,j,k\}}x_{ij,kl}$, and write $h_{ijk}$
for the sum of its three $y$'s. On retained rows the merged row
sum $\sum_k y_{ij,k}$ vanishes. On triangles avoiding $a$ the
triple column forces $h_{ijk}=0$. For $i,j\ne a$,
$$
 \sum_{k\ne i,j} h_{ijk}=\sum_{k\ne i,j}y_{ij,k}=0
$$
since the two other sums cancel by skew symmetry on disjoint pairs.
Hence also $h_{ija}=0$. The same summation identity for a missing
edge now gives its merged row sum. The triangle construction from
the exactness proof therefore supplies a skew form $x$ respecting
all formal vertex row sums. The only untested conditions are the
quadratic relations on missing faces.

## 2. Residual quadrics

Eliminate the edges through $a$ by the row sums. On the other
$m=n-1$ vertices the only remaining linear relation before the
momentum relations is that the sum of all edges is zero. Put
$V=\{z\in K:z_a=0\}$, of dimension $d=n-6=m-5$, and omit
coordinate $a$. This is a generic $d$-plane in $m$ coordinates.
Every edge $ij$ avoiding $a$ is retained, so
$$
 x(ij,Q(z))=(z_i-z_j)B_{ij}(z),\qquad F_i(z)=(B(z)z)_i
 \quad(z\in V).
$$
Here $B$ is a skew matrix of linear forms. In particular
$$
 x(ai,Q(z))=F_i(z)-z_i\sum_j B_{ij}(z).
$$
Thus $F_i$ is divisible by $z_i$ at every retained $ai$.
The quadrics $F_i$ satisfy three identities, with
$F_i(z,w)$ denoting symmetric polarization normalized by
$F_i(z,z)=F_i(z)$:
$$
 \sum_i F_i(z)=0,\qquad \sum_i z_i F_i(z)=0,\qquad
 \sum_i z_i w_i F_i(z,w)=0. \tag{1}
$$
They follow respectively from the total edge relation, skewness of
$B$, and skewness of $x$ on $Q(z),Q(w)$. The quadrics are independent
of the choice of lift. Indeed the difference vanishes on disjoint
edges, and the row relations make it a triangle circulation from
a three-form killing $\mathbf1$. Its contribution to $F_i$ inserts
$z$ twice. A functional coming from $J_0^*$ has a lift descending
through $Q$, so has $F=0$. Conversely if $F=0$, every missing
row also satisfies the required divisibility. A relation with
$z_a=z_i$ can be shifted to $z_a=z_i=0$ by subtracting a multiple
of $\mathbf1$. The complete exactness argument now produces a lift
on $W$, proving injectivity from the dual obstruction space to (1).

## 3. Solve the three identities

For every generic $V$ with $d\ge5$ their complete solution is
$$
 F_i(z)=\sum_j A_{ij}z_j^2,\qquad A^t=-A,\quad A V=0,\quad A\mathbf1=0.
 \tag{2}
$$
Here $\mathbf1$ has length $m$. Substitution verifies (1): the
last equation pairs the skew matrix with the same column
$(z_iw_i)_i$ twice. The squares of all $m$ coordinate forms are
independent on $V$, by the individual-coordinate and pair-sum
construction. Thus (2) gives $\binom{m-d-1}{2}=6$ dimensions.

For $d=5,m=10$ the [exact matrix](star.py) of (1) has 150 columns
and rank 144 over $\mathbb Q$. A column is a monomial $u_b u_c$
in $F_i$ in coordinates $u$ on the supplied plane. For the third
equation form the two quadratics $z_i u_b,z_i u_c$ and multiply their
coefficient lists in the symmetric square of the space of quadratics.
This is precisely the polarized product, with the harmless factor
two in off-diagonal coordinates. The other blocks use the cubic
$z_i u_bu_c$ and the original quadratic. The [receipt](star.json)
gives the integer coordinate matrix of the plane. The verified
rank gives a lower bound generically, and the six solutions above
make it sharp.

For induction first keep only the last two identities.
Setting $z_l=0$ and dropping the $l$th index preserves both of
them, irrespective of $F_l$. At $d=5$ their rank alone is 140, leaving exactly
the ten-dimensional space (2) with $A\mathbf1=0$ omitted. These
two identities restrict without a hypothesis. For $d\ge6$ the
forms on every coordinate section are generic by the same
coordinate parameterization. The matrices obtained on any two
sections agree on their common indices, since the remaining $m-2$
squares are independent on the double section:
$\binom{d-1}{2}\ge m-2$ for $d\ge6$. They define one skew $A$.
For each $i$ the discrepancy $F_i(z)-\sum_j A_{ij}z_j^2$ vanishes
on each $z_l=0$ for $l\ne i$. Divisibility by at least three
distinct linear forms kills this quadratic. Likewise $(Az)_i$
vanishes on each of those sections, so $AV=0$. This completes
induction for the two identities. Restoring the first identity
and using independence of squares gives $A\mathbf1=0$.

For a retained $ai$, restriction to $z_i=0$ shows $A_{ij}=0$
for all $j$. Indeed $\binom d2\ge m-1$ and these remaining squares
are generically independent. Hence $A$ is supported on the $k$
missing indices. The restriction of $V+\langle\mathbf1\rangle$ to
them has rank $\min(k,d+1)$, giving the asserted upper bound.

## 4. Every residual matrix occurs

For such an $A$ take $B_{ij}(z)=A_{ij}(z_i+z_j)$. This realizes
(2) because $Az=0$. Prescribe $x(ij,Q(z))=A_{ij}(z_i^2-z_j^2)$
on the nonpivot edges. The total edge sum is zero since $A\mathbf1=0$.
The quadratic relation subspace is the embedded symmetric square of
$V$ by the [edge relation calculation](README.md#1-relations-among-the-edge-forms).
These prescriptions are skew on that subspace by the last identity
of (1), hence extend by a basis completion to a skew form on the
edge space modulo vertex sums. Its row at a retained edge vanishes
on every quadratic relation with the two merged coordinates equal.
Thus it induces a functional on the retained reciprocal face. Its
disjoint and triangle sums give zero against $D_0$. This supplies
every class in (2) with the indicated support and proves equality.

The rank of $J_0$ equals that of $J$. An alternating form
annihilating the retained summands vanishes on every disjoint pair,
since at least one side is retained. Merged evaluations then vanish
on every face by its row sums. Hence the two annihilators agree.
Consequently the deleted-column rank is the original rank minus
$k(4n-19)$ and the displayed codimension. The [calculation](star.py)
also checks this formula directly on the five largest stars at
$n=11,12,13$ modulo 1009, independently of the induction matrices.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B star.py | cmp - star.json
~~~
