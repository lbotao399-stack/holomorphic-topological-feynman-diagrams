# Exact support after summing the soft insertions

Use the two terms of [the insertion formula](soft_sites.md#determinants), in order called the vertex and column terms. Sum the three velocities and the Pfaffian columns on each three-input graph. For $F(x)=x$ the numbers of nonzero densities as functions of the positive times are

| Loops | Graphs | Vertex | Column | Sum |
|---:|---:|---:|---:|---:|
| 4 | 34 | 19 | 34 | 34 |
| 6 | 2,148 | 1,310 | 1,972 | 1,972 |

These are statements before integration. The upper bounds below apply at every even loop number $n>0$ and to every odd formal $F$.

## Simultaneous splitting at all three-edge cuts

Complete $\Gamma$ by joining the three marks to a new root. This gives a cubic graph with $2n+2$ vertices. Use the [minimum cut argument](../../../../five-d-cs-costello/order-six/cartan/soft.md#a-minimum-cut-restriction). The completion is three-edge-connected. The nonsingleton sides of nontrivial three-edge cuts away from the root are nested or disjoint. At generic positive times the two current coordinates span the balanced currents on each cut. The same path proof applies to singleton cuts away from the root, including marks with one direct root edge. Thus at every trivalent vertex the three signed currents span the plane and at each marked vertex the two internal currents are independent.

At a nontrivial three-edge cut contract each side in turn to one vertex, producing two cubic graphs. Continue on each until no such cut remains. For piece $i$ write $n_i+2$ for its cycle dimension. A side with $2r+1$ vertices away from the root has $3r$ internal edges and $r$ internal cycles. Contracting all its maximal proper sides reduces $r$ by the sum of their internal cycle counts. This also applies to the full side opposite the root, so the $n_i$ are positive and add to $n$.

Let $\Psi$ have the $2n$ rows with columns $A_e=\binom{Y_ec_e}{X_ec_e}$, including the edge fixed in a projective slice. Its kernel consists of the variations fixing both currents. Indeed differentiating conservation and the cycle equations gives
$$
 dY=-C^{\mathsf T}G^{-1}C\operatorname{diag}(Y)\,dT,\qquad
 dX=-C^{\mathsf T}G^{-1}C\operatorname{diag}(X)\,dT.
$$
A row relation gives two circulations on $\Gamma$ whose pair of values on each edge is perpendicular to $(Y_e,X_e)$. Rotating the pair back through a right angle gives a circulation of the form $b_e(Y_e,X_e)$ with edge scalars $b_e$. At trivalent vertices the unique balance relation forces all three scalars equal. At marks both scalars vanish by independence. Connectedness gives zero throughout. Since the cycle rows are independent, $\Psi$ has rank $2n$. The radial vector $T$ is in its kernel, so fixing any one time preserves this rank.

Let $\mathcal H$ be the $(n+2)$-dimensional cycle space of the completion. Extend the two currents to circulations via the three root edges. Their span $W$ is complementary to the cycles of $\Gamma$ since restriction to the root edges identifies $W$ with all balanced triples there. For $\delta T\in\ker\Psi$ the form
$$
 (u,v)\longmapsto
 \sum_{\substack{e\in\Gamma\\\mathrm{edges}}}\delta T_e\,u_e v_e
$$
pairs $W$ to zero against the cycles of $\Gamma$. Choose three signed variations on the root edges to make the same form on the completion zero on $W\times W$. This is unique since the squares of two independent terminal coordinates and their negative sum are a basis of binary quadratics. Hence on the completion $W$ is in the radical. Conversely this radical condition implies $\delta T\in\ker\Psi$. The form descends to $\mathcal H/W$, where its matrix on the original cycles is $dG(\delta T)$. The choice $\delta T=T$ gives $G>0$ there.

At a three-edge cut, subtracting a unique member of $W$ makes any circulation vanish on the crossing edges. The quotient therefore splits as the direct sum of cycles internal to each side, orthogonal for every descended form. The variation space splits too. On each side its internal edge variations already pair the restriction of $W$ to zero against internal cycles. Choose the unique three variations on the cut making $W$ radical on that contracted piece. The two lists on the cut add to the original list by uniqueness. Conversely, extending either such variation by zero on the opposite internal edges makes $W$ radical on the completion, by restricting each circulation to the contracted piece. The two extensions intersect only in zero, by uniqueness on the cut.

Iterating gives a simultaneous block decomposition of $G$ and all fixed-current $dG$, with independent variations on the pieces. A piece with $n_i=h$ has $3h+3$ edges and $h+2$ cycles. The radical constraint on the two currents imposes at most $2h+3$ equations by symmetry. The piece therefore contributes at least $h$ variations. Since $\dim\ker\Psi=n$, equality holds on every piece.

## The two bounds

In frozen coordinates make $G$ the identity in every block. Each piece has a variation giving the identity in its block and zero elsewhere, by decomposing $T$. This variation commutes with every fixed-current variation at the matrix level. For $n_i=2$ the two-dimensional space of variations has image spanned by the identity and at most one further matrix. Both variations then commute with all the fixed-current variations. Modulo common scale we obtain at least
$$
 k=\sum_{\substack{i\\\mathrm{pieces}}}(1+\mathbf 1_{n_i=2})-1
$$
independent directions with this property. Call a tangent vertical if it fixes the currents. In the projective slice there are $n-1$ independent verticals. On any of the $k$ directions paired with any vertical the curvature matrix $dG\,G^{-1}\wedge dG$ is zero, since it is a commutator in the frozen coordinates.

In the vertex term, $2n-1$ ordinary current rows annihilate verticals. At most one direction complementary to the verticals can enter the Pfaffian. Thus the vertex term vanishes for $k\ge2$. In the column term there are $2n-2$ ordinary rows. The remaining one-form can take one of the $k$ directions and at most two complementary directions can enter the Pfaffian. Thus the column term vanishes for $k\ge4$. The identities extend to all positive times by regularity. In particular if all $n_i\le2$, then $k=n-1$ and the whole density vanishes for $n\ge6$.

## Exact lower bounds

The [replay](soft_support.py) uses the [four-loop list](soft_sites.py) and all $4\cdot4420$ suppressions of the [six-loop list](../../../../five-d-cs-costello/order-six/census/graphs_10.json), independently of colour. Each string records the $n_i$ in decreasing order. The two bounds are attained and the surviving terms never sum identically to zero on any graph in these lists.

| Loops | Pieces | Graphs | Vertex | Column | Sum |
|---:|:---|---:|---:|---:|---:|
| 4 | 4 | 9 | 9 | 9 | 9 |
| 4 | 31 | 10 | 10 | 10 | 10 |
| 4 | 22 | 2 | 0 | 2 | 2 |
| 4 | 211 | 8 | 0 | 8 | 8 |
| 4 | 1111 | 5 | 0 | 5 | 5 |
| 6 | 6 | 586 | 586 | 586 | 586 |
| 6 | 51 | 701 | 701 | 701 | 701 |
| 6 | 42 | 80 | 0 | 80 | 80 |
| 6 | 411 | 334 | 0 | 334 | 334 |
| 6 | 33 | 23 | 23 | 23 | 23 |
| 6 | 321 | 97 | 0 | 97 | 97 |
| 6 | 3111 | 151 | 0 | 151 | 151 |
| 6 | 222 | 5 | 0 | 0 | 0 |
| 6 | 2211 | 48 | 0 | 0 | 0 |
| 6 | 21111 | 82 | 0 | 0 | 0 |
| 6 | 111111 | 41 | 0 | 0 | 0 |

Use edge numbers starting at zero and the prime $1{,}000{,}003$. Take $T_e=4(e+1)$ at four loops and the least positive residues of $7093(e+1)(e+31)+17$ at six. All pivots used as divisors and all vertex areas are nonzero in the field. After omitting the common square root the expressions are rational. A nonzero residue certifies a nonzero value at the positive integer times. All zero claims follow from the two bounds.

For the [field calculation](soft_support.cpp), fix $T_0$ and choose a tangent basis $S$ beginning with an ordered list $L$ of $n-1$ verticals. Follow them by lifts of the coordinate basis of the two blocks of $\Psi$ in the original planar frame. For velocity $Q$ let $h_i$ be the lift of $Q$ in cycle position $i$, using those two lifts with coefficients $Q^1,Q^2$. Write $p$ for the alternating $n$-form $\operatorname{Pf}(dG\,G^{-1}\wedge dG)$. In this basis the vertex term before common factors is
$$
 -\sum_{\substack{1\le i\le n\\\mathrm{cycle\ positions}}} p(L,h_i)D_i.
$$
For $i<j$ use the ordered list $B=(L,h_i,h_j)$ numbered from zero. The column term is
$$
 Z\sum_{\substack{1\le i<j\le n\\\mathrm{cycle\ pairs}}}
 \sum_{\substack{0\le\ell\le n\\\mathrm{positions\ in}\ B}}
 (-1)^\ell p(B\setminus B_\ell)
 \big(R\,dG(B_\ell)-dG(B_\ell)R^{\mathsf T}\big)_{ij}.
$$
Indeed complete $Q$ to a determinant-one planar basis. Moving $h_i$ ahead of the other lifts costs $(-1)^{i-1}$ and moving the last column into position $i$ costs $(-1)^{2n-i}$. For a pair the signs are $(-1)^{i+j-3}$ and $(-1)^{4n-i-j-1}$. Moving $B_\ell$ to the end of its list costs $(-1)^{n-\ell}$. The two shifted columns give the minor of $c_e,-Rc_e$, hence the displayed skew matrix after summing with $dT_e$.

Sum over $Q$ and divide by $\det(S)\,T_0 U^2(-2)^{n/2}$ to obtain the projective density times $\sqrt U$ before the common assignment factor two, flag sign and automorphism division. Use the same cycle orientation on both sides. At four loops the vertex to column ratios agree with the rational calculation on all 34 graphs.

At six loops an [independent driver](soft_control.cpp) uses the original [nineteen-edge exterior calculation](../../../../five-d-cs-costello/order-six/color-spans/values.cpp) with variable momenta. At each midpoint split shift the third hard input by $-\tau Q$. The bare density has zero constant term and degree at most six in $\tau$ since only one block varies in the adapted frame. Its linear and quadratic coefficients are obtained from the differences and sums at $\pm1,\pm2,\pm3$ with respective weights
$$
 (45,-9,1)/60,\qquad (270,-27,2)/360 .
$$
Multiply the linear coefficient by the derivative of the product of the thirteen other areas and the quadratic coefficient by that product at zero. Multiply their sum by the split area coefficient $X_e$ and Jacobian $T_e$. All 2,148 graph sums agree, using 38,664 sites and 695,952 evaluations. The [receipt](soft_support.log) includes both evaluation hashes.

On the 15 four-loop and 662 six-loop graphs with only the column term surviving, every Moyal order also survives as a density. Only $Z$ changes. At each witness all areas are real and nonzero, and the coefficient of each power of $sd$ in each vertex ratio
$$
 \frac{F(z)}{z}=\sum_{\substack{j\ge0\\\mathrm{Moyal\ orders}}}
 \frac{(6sd\,z^2)^j}{(2j+1)!}
$$
is positive. This gives no sign assertion for the integrated graph sum.

~~~sh
python3 -IB soft_support.py | cmp - soft_support.log
~~~
