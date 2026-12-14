# Finite wheel periods for original twistor currents

For every graph in the five-loop twistor BF census, every finite product of original edge currents at balanced rational vertex sources has a finite expression in the following period space. The root, edge order and orientations are those of the input.

| Scalar core | Five-loop graphs | Period space containing each moment |
|---|---:|---|
| Series-parallel | 85 | $\mathbb Q$ |
| $K_4$ | 159 | $\mathbb Q+\mathbb Q\zeta(3)$ |
| Four-spoke wheel | 191 | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)$ |
| Five-spoke wheel | 120 | $\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)+\mathbb Q\zeta(7)$ |

Here $\zeta$ is the Riemann zeta function. The formula below computes the coefficients by finite determinants, factorials and wheel residues. Each coefficient is a polynomial in the original sources. The [555 stored checks](census.jsonl) compare all original currents and the oriented density at one certified positive point per graph. The [complete small integrals](controls.json) and the historical five-loop integrations below test the integral itself.

For the tetrahedron, the [five-point determinant](../tetrahedral-residue/README.md)
extracts the irrational part at arbitrary integer denominator power.
Its first six exceptional orbits occur at power 19 and have a
[six-letter symmetry](../../../notes/reviews/2026-12-13-tetrahedral-residue.md).
The determinant calculation also checks the full table of weight-three
coefficients used by the five-loop tetrahedral first currents.

## Original current Jacobian

Write $N$ for the number of edges, $n$ for the loop number and $H$ for the holomorphic dimension. At $T=0$ the top-degree condition is $N=1+nH$. In the original edge order let $t_e>0$ be the resistance of edge $e$. For a spanning tree $\tau$, let $b_{\tau e}$ equal one on omitted edges and zero on tree edges. The tree current $f_{\tau e}$ vanishes off $\tau$. On a tree edge it equals the sum of the sources on the tail side of the cut obtained by deleting that edge. Kirchhoff's polynomial and the tree probabilities are

$$
U(t)=\sum_{\tau\ \mathrm{spanning\ tree}}\prod_{e\notin\tau}t_e,
\qquad
p_\tau(t)=\frac{\prod_{e\notin\tau}t_e}{U(t)},
\qquad
y_e=\sum_{\tau\ \mathrm{spanning\ tree}}p_\tau f_{\tau e}.
$$

Every tree current has the prescribed divergence. To check the voltage law, write the same probabilities using tree weights $\prod_{e\in\tau}t_e^{-1}$. In $t_e y_e$, removing $e$ from each contributing tree leaves a spanning forest with two components. For such a forest let $A$ be its component away from the grounded vertex. If $e$ runs from $u$ to $v$, its contribution has the common forest weight times $(\mathbf1_A(u)-\mathbf1_A(v))\sum_{w\in A\ \mathrm{vertices}}\lambda_w$, divided by the tree partition function in conductances. The difference sums to zero around each oriented cycle. The positive grounded Laplacian has a unique solution, so the average is the original current at every edge.

In the gauge $t_{N-1}=1$, the independent logarithmic coordinates are $\log t_j$ for $0\le j<N-1$. Put the chord components in Kruskal chord order and then in holomorphic component order. The row of the current matrix $F$ belonging to $\tau$ is one followed by $f_{\tau c}^{\,i}$ in that order. The row of the indicator matrix $B$ is $(1,b_{\tau0},\ldots,b_{\tau,N-2})$. Differentiation gives

$$
\frac{\partial p_\tau}{\partial\log t_j}
=p_\tau\left(b_{\tau j}-\sum_{\rho\ \mathrm{spanning\ tree}}p_\rho b_{\rho j}\right).
$$

The upper left entry of $F^{\mathsf T}\operatorname{diag}(p)B$ is one. Subtract the first row times each mean chord component from its row. The lower right block becomes the chord Jacobian in the logarithmic coordinates. For the original density $D(t)$ this yields

$$
D(t)\prod_e t_e
=(-1)^{N-1}\sigma_T^H\epsilon(n,H)
\det\!\left(F^{\mathsf T}\operatorname{diag}(p)B\right),
\qquad
\epsilon(n,H)=(-1)^{nH+\binom n2\binom H2}.
$$

Here $T$ in $\sigma_T$ is the fixed Kruskal tree. Its sign is the determinant of its grounded incidence matrix times the sign of the permutation placing its edges first. The last omitted resistance contributes $(-1)^{N-1}$ when the Euler vector contracts the oriented edge volume. Differentiating the voltage equations gives the negative cycle Gram matrix in each holomorphic component. Reordering the $nH$ differentials into chord blocks supplies the second exponent in $\epsilon$. [Original orientation and positive-current convention](../../../code/htk/CONVENTIONS.md#23-independent-currents)

## A finite sum of individually convergent integrals

Cauchy–Binet expands the determinant over unordered sets $\mathcal S$ of $N$ trees, taking both minors with the same row order. To insert a word of $m$ currents on edges $e_j$ in coordinate directions $i_j$, expand each tree average above. For an ordered choice of insertion trees $\rho_1,\ldots,\rho_m$, the scalar integral has pole order and powers

$$
q=N+m,\qquad
\alpha_e=\sum_{\tau\in\mathcal S\ \mathrm{trees}} b_{\tau e}
          +\sum_{j=1,\ldots,m\ \mathrm{insertions}} b_{\rho_j e}.
$$

Its coefficient is
$$
(-1)^{N-1}\sigma_T^H\epsilon(n,H)
\,\det F_{\mathcal S}\det B_{\mathcal S}
\prod_{j=1}^{m} f_{\rho_j e_j}^{\,i_j}.
$$
Multiply this by the repository's scalar period $I_q(\Gamma;\alpha)$ and sum over the tree choices. In the gauge $t_{N-1}=1$ the scalar integrand is $\prod_e t_e^{\alpha_e}/U(t)^q$ against $\prod_{j<N-1}dt_j/t_j$. Since each tree omits $n$ edges, the total power is $nq$. These are positive current insertions. Each displacement derivative in the original exponential supplies an additional minus sign.

For a nonempty proper edge set $S$, let $h(S)$ be its cycle rank. A tree contains at most the forest rank of $S$ edges in $S$, hence omits at least $h(S)$ of them. If $\det B_{\mathcal S}\ne0$, the $N$ omitted-edge indicators are affinely independent in the hyperplane of vectors of total sum $n$. The sum of coordinates in a nonempty proper $S$ is nonconstant on that hyperplane. It cannot take its minimum $h(S)$ on all $N$ indicators. The insertion trees obey the weak bound individually, so

$$
\sum_{e\in S\ \mathrm{edges}}\alpha_e\ \ge\ qh(S)+1 .
$$

In any ordered resistance sector, a greedy forest attains the minimum omitted count simultaneously on every initial edge set $S$. With the successive resistance ratios as cube coordinates, the factor for that set has exponent $\sum_{e\in S\ \mathrm{edges}}\alpha_e-qh(S)-1\ge0$. After the greedy monomial is removed from $U$, its remaining factor is at least one on the cube. This proves absolute convergence of each surviving summand, including at intersections of faces. It permits scalar integration before cancellation at every current order.

## From the marked graph to wheel residues

Deleting the marked insertion from a twistor graph in this census leaves a connected tree or a connected graph with one cycle. The same reduction works at every loop number for a loopless biconnected graph with this property. Merge parallel edges, retaining their scalar beta factors. A leaf of the tree away from the insertion has its one tree neighbor and a connection to the insertion by biconnectivity. Suppressing that degree-two vertex transfers the connection to its neighbor. Iteration in the tree case leaves a parallel graph.

In the one-cycle case prune every attached tree in the same way. A rim vertex carries a spoke precisely when its attached tree, including the rim vertex itself, contained a neighbor of the marked insertion. Suppress rim vertices with no spoke. For at least three distinct attachment vertices the result is the wheel on those vertices. For two attachment vertices the two rim paths become parallel and the remaining triangle is series-parallel. Biconnectivity excludes just one attachment vertex. In particular the number of surviving spokes is bounded by the original loop number. The argument operates on scalar periods after the tree expansion, so nonzero sources and repeated insertions on eliminated edges are fully included.

For two series edges of powers $a,b$, put $t_1=xR$, $t_2=(1-x)R$. The Kirchhoff polynomial depends on $R=t_1+t_2$, giving new power $a+b$ and factor $\Gamma(a)\Gamma(b)/\Gamma(a+b)$. For two parallel edges use $R=t_1t_2/(t_1+t_2)$, $t_1=R/x$, $t_2=R/(1-x)$. Then $U_\Gamma=(t_1+t_2)U_{\rm reduced}$ and the factor and new power are
$$
\frac{\Gamma(q-a)\Gamma(q-b)}{\Gamma(2q-a-b)},
\qquad a+b-q.
$$
Here $\Gamma(k)=(k-1)!$ for positive integers. The strict subset inequalities make the factors finite. Positivity and the change of variables give a convergent reduced integral. For a final parallel graph the conductance simplex gives $\prod_e\Gamma(q-\alpha_e)/\Gamma(q)$. For a wheel with $k$ spokes the [integer-power residue formula](../../nonSP/verify/full_ward/wheel_residues.py) gives rational coefficients in the channels $1,\zeta(3),\ldots,\zeta(2k-3)$. [Proof of the wheel bound](../core-period-closure/README.md)

## Complete evaluations and replay

For the subdivided tetrahedron in the [control script](checks.py), the bare value is $-51/16$. In zero-based edge and component order its $(0,0)$ first moment and its $(0,0),(0,0),(1,1)$ third moment are
$$
-\frac{811}{350}+\frac{761}{700}\zeta(3),
\qquad
\frac{22159769}{4233600}-\frac{16383}{4900}\zeta(3).
$$
The third moment collects 27,006 distinct scalar monomials. Independent original-edge integrations reproduce all twelve bare and inserted controls on the box, theta graph and tetrahedron subdivision.

At five loops, explicit enumeration would examine $\binom{\#\{\mathrm{trees}\}}{16}$ subsets before checking either minor. The default implementation reports the subset count when it exceeds its budget. The historical calculations integrate the bivalent resistance fractions first and interpolate a lower-degree reciprocal core numerator.

Four nonzero historical integrals were reconstructed, including representatives of all three nontrivial wheel cores. The records contain every signed integer coefficient, the interpolation height bound, nine primes, two direct chain-fibre integrals, and 31 independent scalar-period values per graph.

| Original graph | Core | Interpolation nodes | Nonzero coefficients | Exact coefficients in the order $1,\zeta(3),\zeta(5),\zeta(7)$ |
|---:|---|---:|---:|---|
| [56](case_056.json) | $K_4$ | 174,684 | 21,175 | $11065910252051/23702740992000,\ -284539781/731566080,\ 0,\ 0$ |
| [83](case_083.json) | $K_4$ | 174,684 | 18,131 | $41039865431/11110659840000,\ -203770369/68584320000,\ 0,\ 0$ |
| [245](case_245.json) | four spokes | 276,328 | 67,686 | $-10900435224506027/1466607098880000,\ -269837339524387/13579695360000,\ 37976154257/1257379200,\ 0$ |
| [437](case_437.json) | five spokes | 387,632 | 142,480 | $-35207591492811229695197/469314271641600000,\ -264403706627479063/1357969536000,\ 35287401822265/150885504,\ 52698132517/798336$ |

For graph 437, bounding the tails of the defining zeta series by integrals gives
$$
\frac{106274823}{10^9}\ \le K_{437}\le\ \frac{198047389}{10^9}.
$$
The marked-cycle argument also identifies the scalar core on 359 marked graphs in the simple-graph atlas through seven vertices. On admissible six- and seven-loop controls the original current determinant agrees with the exact tree average over 5,334 and 21,590 spanning trees. [Marked-core verification](marked_core.json) · [Reciprocal numerator and bound](../series-fibres/RECIPROCAL.md)

From the repository root, with Python, python-flint, NetworkX, NumPy, SymPy and a C++17 compiler, run

~~~sh
python3 explore/circuit-general/twistor-wheel-periods/checks.py
python3 explore/circuit-general/twistor-wheel-periods/checks.py --census
python3 explore/circuit-general/twistor-wheel-periods/marked_core.py
python3 explore/circuit-general/twistor-wheel-periods/historical.py
~~~

To reconstruct every interpolation residue of a historical graph from the original graph, use e.g. `historical.py 83 --recompute` in this directory. A checkpoint directory can be supplied with `--checkpoint`. The [polynomial charts](../five-loop-twistor-polynomial/README.md) and [series-parallel integrals](../five-loop-twistor-sp/README.md) give direct evaluations on the other two historical families.
