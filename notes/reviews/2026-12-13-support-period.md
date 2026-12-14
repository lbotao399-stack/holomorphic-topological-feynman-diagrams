# Integrated spatial support ladders through five loops

Use the [signed spatial Jacobian](2026-12-13-dipole-support.md#a-closed-signed-density),
including its order of the four marked edges. The exact bare
integrals $K$ are as follows.

| $d$ | Loops | Positive forest terms | $K$ |
|---:|---:|---:|---|
| 1 | 2 | 1 | $-1/288$ |
| 2 | 3 | 4 | $851/5443200-\zeta(3)/8400$ |
| 3 | 4 | 20 | $-3173/3762339840+\zeta(3)/1451520$ |
| 4 | 5 | 95 | $-24859067/4345502515200-641339\zeta(3)/41912640000+361\zeta(5)/15523200$ |

## Positive scalar expansion

Merge all repeated cycle columns up to sign using the sum of
their resistances. Change signs on cycle coordinates $1,\ldots,d$.
The metric $M$ becomes the grounded Laplacian of two adjacent
hubs joined to each of the vertices of a path of length $d-1$.
The ground is the first hub, the other hub is coordinate zero,
and the path coordinates run from one to $d$. In this Laplacian
the merged resistances serve as **conductances**.

The polynomial $N$ is the sum of the products of conductances
on spanning forests with two trees, with both hubs together
and path vertex $d$ in the opposite tree. Indeed by the
matrix-tree identity the diagonal cofactor at $d$ sums forests
separating $d$ from ground. The mixed cofactor subtracts just
those in which the other hub lies with $d$. Equivalently, use
the weighted random tree path from $d$ to ground and divide its
current on the edge from $d$ to the other hub by the conductance
of that edge. This gives the same forests by removing that edge.

Use scalar powers meaning the resistance exponents plus one.
Before inserting the forest the merged powers are two on
the hub edge, $d$ on each path edge, and one on each spoke.
Add $d$ on the spoke from the second hub to the first path
vertex and $d+1$ on both spokes to the last path vertex.
These additions accumulate when $d=1$. Integrating the
resistance shares gives the signed factor $-1/12$ for $d=1$
and $(-1)^d/(d(d+1)^2)$ otherwise. Each forest increases the
power on its edges by one. All terms have a common sign and
are integrable separately since the full ladder is absolutely
convergent.

The number of terms at every $d$ can be obtained without
enumerating forests. Set the conductance of every merged edge to
one. Let $K_{-1}=K_0=1$ and $K_j=4K_{j-1}-K_{j-2}$ for $j\ge1$.
Then
$$
 \#\text{forests}=\frac{(2d+1)K_{d-1}+K_{d-2}}4.
$$
Indeed the path block of the grounded Laplacian has row sums
two, off-diagonals minus one and determinant
$3K_{d-1}-K_{d-2}$ by tridiagonal expansion. Its last diagonal
cofactor is $K_{d-1}$. The Schur complement at the ungrounded
hub equals $1+d/2$. Subtracting the mixed inverse entry from
the last diagonal and multiplying by the full determinant gives
$(1+d/2)K_{d-1}-(3K_{d-1}-K_{d-2})/4$ as claimed.
The next two counts are 431 and 1,894.

## Scalar integration

Put $q=d+4$. Taking reciprocals of conductances replaces the
powers $p$ by $q-p$ and the spanning-tree sum by the sum on
tree complements. Thus the scalar periods in the
[calculation](2026-12-13-support-period.py) use the latter
powers, while the original $p$ are the position-space powers.
The first graph is a single cycle. The second is a
[tetrahedral integral](../../explore/circuit-general/twistor-wheel-periods/wheel_terms.py).
For the other two, fix the hubs at the origin and a unit vector.
The measure on each free vertex is $d^{2q}x/\pi^q$ and the common
conversion factor per forest is $\prod_e\Gamma(p_e)/\Gamma(q)$.

At $d=4$ integrate the last vertex first. Its two spoke powers
and one path power sum to at least $2q=16$. All 95
[triangle expansions](../../explore/circuit-general/three-stars/star.py)
are rational in the two squared distances to the hubs. The
replay checks every term has positive coefficient and assigns
the residual homogeneity to the fixed hub edge. This leaves
a three-vertex path. At $d=3$ the original path already has
this length in vertices. In both cases use the two leaf triangles
and add the remaining rational functions times logarithms
and triangle functions before the final
[plane integration](../../explore/circuit-general/zigzag-angular/earlier.md).
The [results](2026-12-13-support-period.jsonl) include the common
denominators of the merged powers' beta factors.

~~~sh
python3 -B 2026-12-13-support-period.py | cmp - 2026-12-13-support-period.jsonl
~~~
