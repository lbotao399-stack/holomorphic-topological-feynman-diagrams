# The third-order supercharge and its curvature on the holomorphic fivefold

In bare holomorphic Chern–Simons theory on $\mathbb C^5$, the third-order operator on local ghost jets has **871 rooted graphs**. Its square has a nonzero coefficient at order $\hbar^3$ on one undifferentiated ghost. In the repository's convention with the common loop factor stripped, the nine-wave coefficient specified below is

$$
\frac{9251460773}{3017710080000}
-\frac{60131}{23284800}\zeta(3)
<-\frac{61138807}{7544275200000}<0 .
$$

Here $\zeta(3)$ is the sum of the inverse cubes of the positive integers. The strict bound uses its first six terms. Two integrations agree graph by graph in both coefficients. The result concerns the bare open theory in the specified heat prescription. [All 83 contributions](curvature.json) · [Rooted-operator convention](../qn-holomorphic/REPORT.md)

The [small-matrix calculation](small-matrices/README.md) evaluates
both Ward insertions for the defining trace at ranks three and four.
Together with [the cyclic case](sl2/README.md) and the
[larger matrices](ce/README.md), the bare third-order anomaly
fails the classical cocycle test for every $\mathfrak{sl}_N$ with $N\ge2$.

The [closed-exchange calculation](exchange/) separates the rational and irrational parts. The coefficient of $\zeta(3)$ admits a [positive-jet counterterm in formal matrix traces](exchange/zeta.md), with [three explicit terms for the cyclic basis](exchange/primitive.md). For the rational part the two annulus insertions cancel root by root on a balanced stack. A [one-closed-field tree](exchange/lift.md) cancels the bare four-trace projection on a common momentum plane. The [mixed hexagons and local primitives](exchange/primary/README.md) solve the eight-gauge projection for arbitrary momenta and cancel the missing response on eleven waves. The [local primary recursion](exchange/primary/recursion.md) and [all descendant levels](exchange/primary/descendants.md) allow higher interactions to vary.

## Classical differential of the integrated term

The [integrated third-order term](ce/README.md) fails the classical
cocycle condition. On balanced eleven-wave inputs its differential
is $-1/36$ for every $\mathfrak{sl}_N$ with $N\ge5$ in the defining
trace metric. On the [three-dimensional simple algebra](sl2/README.md)
with cyclic bracket and identity metric it is $1850472337/19440000$
on the indicated test. This calculation includes the one-loop anomaly.
Independently the [degree-ten cohomology](sl2/cohomology/README.md)
of the invariant three-determinant sector for this latter algebra
has dimension $22-13-9=0$. The bare term fails closure, so it cannot
be removed as a classical coboundary.

## Rooted graphs and signs

At three loops the five-dimensional sparsity equality gives 16 edges, 13 cubic vertices and one local insertion. For a connected component of the graph after removing the insertion, let $v$ be its number of vertices and $e$ its edge count including its spokes. Applying sparsity to that component together with the insertion gives $4e\le5v-1$. Summing and using $4\cdot16=5\cdot13-1$ forces a single component. If $b$ is its number of independent cycles, it has $12+b$ internal edges, $4-b$ spokes, and $39-2(12+b)-(4-b)=11-b$ outputs. The insertion has degree at least two by sparsity on its complement.

| Internal cycles $b$ | Spokes | Outputs | Rooted classes | Sum of inverse stabilizer orders |
|---:|---:|---:|---:|---:|
| 0 | 4 | 11 | 28 | $155/8$ |
| 1 | 3 | 10 | 249 | $869/4$ |
| 2 | 2 | 9 | 594 | $4345/8$ |

A degree-four insertion is the unique degree-four vertex. With two or three spokes all vertices have degree at most three, so one roots each of the 83 cubic bulk graphs at each allowed vertex modulo its automorphisms. The inventory records the root orbit representative, its stabilizer, and its transported integral. The 28 graphs with degree-four insertion give 111 scalar kernels altogether. [Skeleton and subdivision enumeration](../../circuit-general/atlas/graphs_enum.py) · [All weights, sources and ordered color contractions](rooted.jsonl)

Let $K_\Gamma$ be the repository's projective integral and $U$ the determinant of the cycle resistance matrix. For a propagator of resistance $t_e$, its current is $y_e$. The cotree Jacobian in cycle-major order has the relative sign

$$
(-1)^{5n+\binom n2\binom52}=(-1)^n
$$

at loop order $n$. Indeed, differentiating the cycle voltage equation gives one minus sign per cycle and coordinate, and passing from coordinate-major to cycle-major order takes $\binom n2\binom52$ interchanges. The tree incidence sign orients the cycle basis. At a heat edge $j$, the exterior coefficient of the original incidence rows equals $t_j U^5$ times the projective density. Deleting the marked column in the oriented cotree Jacobian gives $(-1)^n t_j$ times that density. The one-loop rooted hexagon on the ordered unit covectors fixes the sign against the existing operator convention. Direct determinants check 6, 187 and 1,776 heat marks at orders one through three. [Cycle and kernel orientations](../../../code/htk/CONVENTIONS.md) · [Marked Gaussian comparisons](controls.py)

For each graph contract the supplied cubic tensor $\kappa(X,[Y,Z])$ at its vertices with the inverse of the supplied invariant form $\kappa$ on its internal edges. Bind each spoke to a distinct input ghost. Remove edge endpoints in reverse edge order, head first, using the parity of the odd letters to their left. Each differentiated bound letter inserts its specified components of $y_e$ on its own spoke. This follows by applying the negative displacement derivative to the exponential in $K_\Gamma$. Unused letters retain their derivatives. Multiply the signed contraction by $-1/|\operatorname{Aut}(\Gamma,r)|$ at order three, where $r$ is the insertion, and sum over the bindings and output assignments. The cubic factorial cancels against its slot assignments. The integral includes the original, jointly distributed currents before any product of moments is taken. [Ordered term and scalar integration](third_order.py) · [Independent color and differentiated-spoke checks](controls.json)

## The square on a single ghost

Use the three-dimensional color basis $T_1,T_2,T_3$ with its Euclidean pairing and $[T_1,T_2]=T_3$ and cyclic permutations. Take the component of the ghost paired with $T_3$. Each positive-loop graph through order three requires at least two input letters. Hence on this input

$$
(Q_0Q_3+Q_1Q_2+Q_2Q_1+Q_3Q_0)c=Q_3Q_0c .
$$

In the classical variation $Q_0c=-[c,c]/2$ the two possible spoke orders cancel the factorial. The inserted classical vertex becomes a bivalent vertex of the unrooted graph with test color $T_3$. Summing over these marked vertices with their stabilizer divisors is the same as summing all possible test positions with the unrooted automorphism divisor. Transporting the scalar, cubic and exterior signs gives the same sign for every grounding of each graph. This accounts for the entire 594-graph term.

Polarize the nine output ghosts by independent odd parameters in the following order. The first triple has momentum $(1,0,0,0,0)$ and colors $(T_1,T_2,T_3)$. The second triple has momentum $(0,1,0,0,0)$ and the same ordered colors. The last three all have color $T_3$ and momenta along the third, fourth and fifth unit covectors, respectively. The test momentum at the insertion is then $(-3,-3,-1,-1,-1)$. The reported number is the coefficient of the nine parameters in that order at the origin.

At a bivalent source, subtract consecutive columns of the projective current determinant in the direction of the chain. The difference is the oriented cycle column tensored with the source, by current conservation. For each repeated triple these three columns occupy its three cycle rows. Expanding the six columns gives two three-by-three cycle determinants with their column permutation sign. At fixed six positions the remaining determinant is independent of their partition into the two triples. Permuting the four other momenta fixes the two repeated directions and acts on their three-dimensional quotient with determinant equal to the permutation sign. Its cube cancels the exterior sign, giving a factor of $4!$ including the possible test positions. [Five-coordinate integration and color sum](curvature.py)

For a second integration, collapse the six bivalent sites in those two triples. The four remaining sources project to the three unit covectors and $(-1,-1,-1)$. On each resulting segment of $\ell$ edges with total resistance $R$, the simplex of the original times has volume $R^{\ell-1}/(\ell-1)!$. The spanning-tree polynomial is unchanged under this series substitution. The remaining ten columns give exactly the three-coordinate determinant. Its density must be multiplied by $U^{-2}$ because the original Gaussian denominator was $U^5$. The cycle-basis sign is the determinant on the reduced cotree cubed. Thus every scalar integral reduces to a three-coordinate integral with the six extra powers of resistance distributed over its segments. Parallel edges give beta integrals. For the tetrahedron the two-loop propagator cut supplies both the rational and the $\zeta(3)$ coefficients. [Independent integral reduction](curvature_check.py) · [Tetrahedron cuts](../../nonSP/verify/k4_periods/core.py)

The second color calculation identifies the three basis colors with the nonzero elements of the binary plane. A cubic contributes its orientation sign when the three colors are distinct. This is equivalent to zero binary sum with no zero edge. The ten exterior colors determine a particular tree flow. The $4^3$ possible cotree flows exhaust the extensions, including zero colors killed by the cubic. Antisymmetrizing the two triples reproduces the complete weighted integrals. Both methods give the same 83 rows from 7,099 weighted integrals. Graph 31 alone gives $-261165931/1257379200000+(37/215600)\zeta(3)$.

## Other matrix elements

For four linear traces with colors from a directed cycle of fifteen distinct matrix units, the eleven remaining units supply the output waves. Their momenta are recorded in order. Only two assignments contribute and both give $9932153/145800000$, yielding $9932153/72900000$ in $Q_3$. With sixteen units and twelve output waves, the four terms in $Q^2$ at order three, in increasing outer loop order, are

$$
-\frac{1036774639}{2721600000}
+\frac{15620203}{30240000}
-\frac{137943049}{362880000}
+\frac{1331058473}{5443200000}=0 .
$$

Here the directed color word permits a single cut between trees. The sum includes all $28+4+4+28$ ordered graph pairs. In the one-loop/two-loop compositions the source of the inner kernel is evaluated at the outer spoke current before integration. [Matrix units, momenta and terms](matrix_cycle.json) · [Exact compositions](matrix_cycle.py)

At one loop, take the ordered product of the two components paired with $T_1,T_2$. Use six output waves with colors $T_1,T_1,T_1,T_2,T_3,T_3$. The first five momenta are the unit covectors and the sixth is $(-1,2,1,0,3)$. The two ordered compositions give $-2/15$ and zero. Thus the bare obstruction already occurs in degree one. The third-order result above measures the curvature in this same prescription. A coupled closed-sector calculation is a separate question. [Hexagon calculation](hexagon.py) · [Existing anomaly classification](../cs-class/REPORT.md)

Run from this directory with NumPy, SymPy, NetworkX and python-flint installed.

~~~sh
python3 third_order.py
python3 controls.py
python3 matrix_cycle.py
python3 hexagon.py
python3 curvature.py
python3 curvature_check.py
~~~
