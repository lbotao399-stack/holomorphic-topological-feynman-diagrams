# Reach and boundary checks

Independent AI review of [§7](../../foundations/text/sections/s07_moves.tex) and [§10](../../foundations/text/sections/s10_worked.tex), with [replay](graphs.log).

## §§3, 7.1–7.2 and 7.6–7.7. Counts and a sourced ear

Each cycle contributes one exterior slot per direction. A horizontal top component on the positive rays therefore needs $Dn=N-1$. With $n=N-|V|+1$ this is the global count. For a connected edge set, completing the induced graph adds one to both edge count and cycle rank at each step. Thus $|S|-D\ell(S)$ cannot increase. Summing its lower bound one over connected components gives the local bound $|S|-D\ell(S)\ge c(S)$. For $k$ parallel paths a replacement by one edge reduces the loop number by $k-1$. Preservation of the global count requires and suffices that the number of deleted edges equal $D(k-1)$.

For a time-independent particular flow $y_0$ and cycle coordinates $\ell$ of $y-y_0$, differentiate $Cty=0$ to get $\psi=-M\,d\ell$. Taking the exterior determinant in each direction cancels $U^H$ and gives $(-1)^{Hn}$ times the ordered current volume. An unsourced bivalent vertex makes two consistently oriented edge currents equal, and the cycle columns there coincide. They enter only through the sum of their times. A horizontal $(N-1)$-form on the resulting $(N-1)$-dimensional cone is zero.

For the sourced ear $u\to v\to w$ in parallel with $u\to w$, solve the voltage and divergence equations in 7.2. With $r$ the fraction of series resistance on the first edge and $z$ the conductance fraction of the two-edge path, the first current is $zJ-(1-r)\lambda_v$ and the second exceeds it by $\lambda_v$. The direct edge has current $(1-z)J$. Hence the retained source at $u$ increases by $(1-r)\lambda_v$. At fixed remaining chord currents its derivative is $-\lambda_v\,dr$ and the retained tree current $J$ has this same derivative. The direct edge becomes a new chord with differential $-(1-z)\lambda_v\,dr-J\,dz$ modulo the other chord differentials. Its two-row volume is $(1-z)\det(\lambda_v,J)\,dr\wedge dz$. Pairing its two rows crosses $n-1$ other rows. The full-time coordinate determinant is negative, giving the additional sign $(-1)^n\operatorname{sgn}(\pi)$ in the edge order of 7.2. The split moment is $B(a+1,b+2)$ for exponents $a,b$ on the two branch fractions.

## 7.9. Inverse correction

The printed statement that the full star map is involutive fails on $(1,1,1)\mapsto(3,3,3)\mapsto(9,9,9)$. A fourth untouched edge also rules out repairing it by a global projective rescaling. For distinct star legs $i,j,k$, the inverse is

$$
R=t_1t_2+t_2t_3+t_3t_1,\qquad t'_i=R/t_i,
\qquad
\frac{t'_jt'_k}{t'_1+t'_2+t'_3}
=\frac{R/(t_jt_k)}{1/t_1+1/t_2+1/t_3}=t_i .
$$

The logarithmic Jacobian has two eigenvalues $-1$ on the kernel of $d\log R$ and one eigenvalue $1$ in the radial direction. The conductance at the star centre is $R/(t_1t_2t_3)$, so eliminating it preserves the external Laplacian and gives $U_\Delta/U_Y=R^2/(t_1t_2t_3)$. The period ratio is then $R^{q-\alpha_1-\alpha_2-\alpha_3}$. The stated equality of projective periods survives exactly on the indicated degree constraint. The correct inverse passes all 343 triples in $\{1,\ldots,7\}^3$.

## 7.5, 7.10–7.22. Source reach

Use the support rules of 7.17, so a sourced bivalent elimination sources both neighbours. This tracks formal transfer, independently of accidental numerical cancellations. Remove parallel copies down to one whenever at least three vertices remain. With two vertices left the terminal graph is $B_2$. Degree-two elimination suppresses the vertex, while source-free degree-three elimination fills its neighbourhood to a clique.

For just series and parallel moves there is termination by edge count. Two parallel deletions either commute or remove equivalent copies. A bivalent vertex with distinct neighbours cannot be incident to a parallel pair. Nonadjacent suppressions commute, and adjacent suppressions give the same path with one fewer vertex. The only return to the same endpoint is the isolated triangle, by biconnectivity. Induction on the remaining number of edges now gives a unique normal form. Every closed target contains the normal form of each of its members.

For sourced reach the following gives a separate test by chordal completion. A chordal graph has no induced cycle of length greater than three.

1. Complete the simple graph by adding edges to a chordal graph of clique size at most four.
2. Retain a vertex set containing the sources, of induced clique size at most three. Each connected component outside it must meet the retained set along a clique, meaning its external neighbourhood is a clique.

**Necessity.** Retain the two terminal vertices and the vertices sourced at the instant of elimination. Every later neighbour of a sourced vertex is retained by transfer. The filled graph has a perfect elimination order, since later neighbours are pairwise adjacent. A clique has at most four members by its earliest vertex, and at most three among retained vertices. Outside components may be eliminated first. Indeed a retained vertex eliminated before an outside vertex cannot be adjacent to it, since it would transfer a source. Successive interchanges of these nonadjacent eliminations preserve every filled edge. Any two retained neighbours of the same outside component are then connected by a path with all internal vertices removed, hence become adjacent.

**Sufficiency.** In a chordal graph a clique can be kept to the end of a perfect elimination order. To see this, a minimal separator between two nonadjacent vertices is a clique. Otherwise shortest paths joining two nonadjacent separator vertices through the two separated components give a chordless cycle. Induct on the two smaller induced graphs formed by adjoining the separator to either side. Each side has a simplicial vertex outside the separator, since a noncomplete chordal graph has two nonadjacent simplicial vertices by this induction, and a complete side allows every vertex. Thus a prescribed clique always misses a simplicial vertex until only that clique remains.

Eliminate each outside component retaining its attachment clique. These vertices have at most three neighbours, remain unsourced, and may be removed in the original graph because each fill there stays inside the completion. Eliminate the retained graph next with at most two neighbours. Filling preserves biconnectivity by replacing each passage through a deleted vertex by a filled edge. Thus while three or more vertices remain no degree below two occurs.

**Tree and recursion criteria.** The cliques of a perfect elimination order give bags by attaching each eliminated vertex with its later neighbours to the earliest such neighbour. The retained bags form a connected subtree of size-at-most-three bags. Conversely, make every bag a clique. The resulting graph is chordal by deleting vertices of leaf bags outside their separator. Retain the union of the small connected subtree. Every external component attaches through one separator clique. Any edge between retained vertices appearing outside the subtree is already in its nearest subtree bag by connectedness of occurrences. This proves the decomposition criterion including empty source support.

An eliminated connected set adds a clique on its external neighbours, by shortening paths through that set. Those neighbours carry its source flag precisely when a source was present in the set, apart from sources arriving independently. The last vertex of a connected component therefore tests exactly $\mathrm{El}_W$ in 7.17. Before it, the separate components can be processed independently. Reserving two terminal vertices gives the first line of 7.18. Reserving the retained set instead gives its final line and the closed-core extension. A connected candidate is a component after removing a separator of at most three vertices. There are $O(|V|^4)$ such candidates, each requiring at most $|V|$ component searches. Larger boundaries are rejected immediately.

Replacing each minor branch set by its label in all bags preserves connected occurrence, the size bounds and the source condition. Three internally disjoint paths between two sources force a common retained bag, since two disjoint occurrence subtrees inside the retained subtree would be separated by at most two vertices. This gives 7.20. The two five-vertex-derived examples, octahedron and pentagonal prism fail the independent move and separator tests.

[graphs.py](graphs.py) compares all three tests on 70 biconnected simple graphs of orders three through six and 3,960 source sets. At full support only clique size three remains. At empty support size four suffices.

**Kernel consequence.** At a legal star the accumulated source is zero, so each star current is the signed sum of two triangle currents. Series elimination transfers linear source fractions, and parallel splitting multiplies by the split fractions. Reversing the entire path from one edge expresses all chord currents as polynomials in the split parameters, linear in the sources. The inverse above supplies positive times for every open-cube point. The number of splits is the time dimension $Hn$. Pulling back the current volume gives the oriented determinant in 7.22. Each monomial integrates to a product of reciprocal positive integers. The parameter orientation and $(-1)^{Hn}$ from the current volume cancel the same sign from moving the radial contraction through the split differentials.

## 10.3 and 10.6. Projected wall source

For the signed cycle matrix, forward substitution around the cycle leaves one pivot $1-\prod_e\sigma_e$. Positive rank contribution therefore requires an odd number of reflected edges. With the projected source of 4.7 the normalized sum has Fourier coefficients on the sign cube

$$
2^{-m}\sum_{\substack{\sigma\in\{\pm1\}^m\\\mathrm{odd\ reflections}}}
\prod_{\sigma_e=-1}\eta_e
=2^{-m-1}\left(\prod_e(1+\eta_e)-\prod_e(1-\eta_e)\right).
$$

Thus only the two constant choices survive with value $\eta/2$. This uses the parity-projected source. A plain half-line integral at a vertex of odd integrand is a different problem. The exact transform in [graphs.py](graphs.py) checks 2,044 choices from two through ten edges.

For $T=1$, inserting the extra wall direction crosses the $H$ old directions once per pair of edges. The additional integrated block crossing is even, $H(H+1)$. Thus the relative sign is $(-1)^{H\binom{H+1}2}$. For $T\ge2$ at least one remaining unshifted real direction has a single zero-mean slot. Both forms vanish.

## 10.9–10.10. Corrected census

At zero tangential data the two equal real factors give the square of the normalized Pfaffian, up to independent orientation signs. For positive even size its determinant vanishes. Indeed $\operatorname{tr}((M^{-1}dM)^{2j})=0$ by moving the first one-form around the trace. The characteristic coefficients of $(M^{-1}dM)^2$ other than the leading one vanish by Newton's identities over the even exterior ring. Odd size already gives zero. This argument precedes the normal integration and allows every indicated bounded normal source. A self-loop kills the tangential edge itself. A singular image has zero top integrated coefficient. The remaining fixed-time Gaussians are integrable, so the iterated cutoff kernel is zero.

The [old enumeration](../../physics/boundary03/b03_lib.py) excludes leaves outside $W$, including a root fixed in the normal direction. That root need not satisfy the bulk leaf test. For one loop take root $0$, $W=\{1\}$, normal fixed vertices $\{0,1\}$, edges

$$
(0,2),(1,2),(2,3),(3,4),(1,4).
$$

The three full nullities are $1,1,2$. Direct rational elimination checks all $32$ normal signs and $32(2^5-2)=960$ proper subset inequalities. The root has degree one.

For the census, parallel edges are excluded by the two tangential ranks on that pair. Grow connected simple graphs by adding leaves to trees and then adding non-tree edges. Quotient by permutations preserving the root and wall roles. On a connected induced subgraph with $f$ fixed normal vertices and ordinary cycle rank $\ell$, the maximum normal nullity is

$$
\begin{cases}
\ell+\max(f-1,0),&V_f^2\ne\varnothing,\\
\ell-\mathbf1_{\ell=n},&V_f^2=\varnothing.
\end{cases}
$$

In the first case the all-positive signature attains the maximum. In the second, full rank requires an unbalanced cycle. Place a single negative chord outside the subset if it misses a cycle, and inside otherwise. Adding an induced edge increases each tangential nullity by one and cannot decrease normal nullity. Disconnected subsets satisfy the bound by summing connected bounds. A proper connected spanning edge subset is covered by adding its missing chords. This proves the test used in the replay.

|loops|normal fixed set|$b=0$|$b=1$|$b=2$|with root leaves excluded|
|---|---|---:|---:|---:|---|
|1|$W$|1|2|7|1, 2, 7|
|1|$W\cup\{v_*\}$|1|5|15|1, 3, 8|
|2|$W$|2|19|—|2, 19|
|2|$W\cup\{v_*\}$|5|69|—|5, 50|

The stated range contains **126** rooted classes. The extra 28 do not change the zero result. At two loops, two edge-disjoint cycle blocks yield a block-diagonal cycle metric with two one-dimensional blocks, hence zero tangential Pfaffian. Otherwise the cycle core is a theta. If $T_1,T_2,T_3$ are its path-time sums, its real two-form is, up to orientation,

$$
\frac{\iota_E(dT_1\wedge dT_2\wedge dT_3)}
{2(T_1T_2+T_2T_3+T_3T_1)^{3/2}}.
$$

The three path sums vary independently, so this factor is nonzero at every positive time. The replay finds exactly four split cases. In both cases the square vanishes.
