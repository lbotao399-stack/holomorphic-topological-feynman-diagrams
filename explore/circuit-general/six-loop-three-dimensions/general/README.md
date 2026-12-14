# Every six-loop subdivision of the complete five-vertex graph in three complex dimensions

[Original nineteen-edge graph](../README.md) · [Ordinary sources](rank.json) · [One fixed edge](dipole.json) · [Replay](rank.py) · [Arithmetic](rank.cpp)

For the pure holomorphic kernel at zero displacement on **each** of the 54 admissible subdivision types of $K_5$ on $\mathbb C^3$, the rational span is
$$
 \boxed{\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)} .
$$
Here $\zeta$ is the Riemann zeta function. The sources range over balanced rational triples. One may prescribe the length and the ordered component list of the current insertion, including length zero. **Every insertion may be required to use the same single edge**, fixed once for that graph. The sources may be restricted to assignments in which every three of the fourteen source rows are independent. The displayed span means equality of rational spans of real numbers. No arithmetic independence involving $\zeta(5)$ is required.

For bare kernels even the **same three fourteen-row source matrices** suffice for all 54 representatives. For fixed-edge repeated moments in the first component, a second common set of three matrices works at every order. The determinant certificates below are over a prime field. They establish full rank of rational coefficient matrices without reducing transcendental numbers modulo a prime.

The [marked network theorem](networks/README.md) extends the lower bound to each of the ten choices of chain. Each such chain can be replaced by any admissible two-terminal series–parallel network of the same effective length, with arbitrary prescribed marks inside that network.

## Which graphs

Order the ten edges of $K_5$ lexicographically, orient from smaller to larger endpoint and subdivide edge $c$ into a directed chain of $L_c$ segments. Insert the bivalent vertices numbered from 5 onwards in edge order and then traversal order. List the original segments in the same order. Use the [positive cycle basis and oriented cofactor](../../../../code/htk/CONVENTIONS.md). The six-loop count gives $\sum L_c=19$. The exact conditions are
$$
 1\le L_c\le 3,\qquad
 L(\text{triangle})>3,\qquad L(K_4)>9,
 \qquad L(F)=\sum_{c\in F}L_c.
$$
Indeed, a nonempty proper set of original edges must have size strictly greater than three times its cycle rank. Removing an entire chain leaves rank five, so each length is at most three. Partial chains add edges without adding cycles. For a spanning connected proper core set, omitting $k$ edges lowers cycle rank by $k$ while removing at most $3k$ segments. On each smaller component, completion to a clique adds at most three segments per added cycle. The only cyclic cliques to test are the ones shown. This proves sufficiency including disconnected subsets.

Enumeration gives **4,680 labelled length vectors**, hence 54 types under vertex permutations. The four branch edges incident at each old vertex identify the suppressed core intrinsically. The replay takes the least vector in each orbit. In particular $L_{01}=1$ since the sum is below twenty. A cotree lift from two complex coordinates subtracts one segment from every edge outside a spanning tree. The replay tries all 125 trees and checks the two-coordinate length conditions on the result. Four types have no such parent.

| Zero-based index | Lengths, in lexicographic edge order |
|---|---|
| 15 | 1113231331 |
| 17 | 1113331312 |
| 45 | 1123313311 |
| 46 | 1123321213 |

The [previously evaluated graph](../README.md) has index 52 after relabelling to put its only unsplit edge first. There are no direction constraints on its inserted sources in the formula below.

## Finite source formula including arbitrary original current words

Let $C_c$ be the common cycle column on chain $c$, with the positive cycle orientation on the full graph. Write $R_c$ for its total resistance, $g_c=1/R_c$ and $\sigma_{ck}$ for the fraction of its resistance strictly after interior vertex $k$. The integration domain on that chain is
$1>\sigma_{c1}>\cdots>\sigma_{c,L_c-1}>0$. Denote the original source there by $b_{ck}$. Start with the five original branch sources and, on a chain $c=u\to v$, add $\sigma_{ck}b_{ck}$ at $u$ and $(1-\sigma_{ck})b_{ck}$ at $v$. Call the resulting balanced data $s$. Solve the grounded core Laplacian with conductances $g$ and sources $s$ for the three potentials $\phi$. Denote its determinant by $\Delta$. Use the column $b\otimes C_c$ with the component of $b$ first in the row ordering.

Define the reciprocal polynomial before fraction integration by
$$
 Q(g,\sigma)=(-1)^{\sum_{c=0}^9 c(L_c-1)}\Delta^6
 \det\left[\ (b_{ck}\otimes C_c)_{c,k}\ \bigg|\
 ((\phi_u-\phi_v)\otimes C_c)_{c=u\to v,\ c\ne0}\ \right].
$$
Both blocks have nine columns. This is the [chain column operation](../../series-fibres/DERIVATION.md) with the averaged column of edge zero omitted. Each fixed column crosses $c$ remaining averaged columns. For the density $D$ and resistance Kirchhoff polynomial $U$, the reciprocal conversion is $Q=(\prod g_c^5)U^9D$. Since $U=\Delta/\prod g_c$, the nine factors $g_c$ from the average currents and the cofactor division by $R_0$ cancel the remaining conductances. The formula holds also at dependent source frames and zero charges.

For a word of length $m$, independently choose one of the 125 core trees $T_j$ for each letter $j$. The tree flow $Y_c(T_j;s)$ sums $s$ over the side containing the tail of $c$ after deleting $c$ from the tree, and is zero if $c$ is absent. For a mark on original segment $a$ of this chain, with segments counted from one, take the specified component of
$$
 Y_c(T_j;s)-\sum_k\sigma_{ck}b_{ck}+\sum_{k<a} b_{ck}.
$$
Call this scalar $y_j$. Averaging the first term over trees with probabilities $\prod_{c\notin T}R_c/U$ gives the ordinary core current. The two other terms implement the exact original segment shift. This explains why the tree choices are independent even for repeated marks.

Multiply $Q$ by $\prod_j y_j$ and apply the following rational rule on each chain according to length, extended linearly:
$$
 1\mapsto1\quad (L=1),\qquad
 \sigma_1^a\mapsto\frac1{a+1}\quad(L=2),\qquad
 \sigma_1^a\sigma_2^b\mapsto\frac1{(b+1)(a+b+2)}\quad(L=3).
$$
The input has total fraction degree at most $9+m$. Write $q_\beta(T_1,\ldots,T_m)$ for the coefficient of $g^\beta$ in the result. These are polynomials in the original sources. The answer is the finite sum
$$
 \sum_{T_1,\ldots,T_m}\sum_{\beta} q_\beta(T_1,\ldots,T_m)\,
 I_{9+m}\left(K_5;
   \Big(5-\beta_c+L_c+\sum_j\mathbf1_{c\notin T_j}\Big)_{c=0}^9\right).
$$
Here $I_q$ is the positive projective scalar period with no division by the edge gamma factors. For $m=0$ all the scalars are in the [complete level-nine table](../../k5/tables/K5_q9.json). At higher order use the [arbitrary integer pole reduction](../../k5-boundary/four_dimensions.md). That reduction includes dimension regularization and the three-loop propagator evaluation. The replay here needs only the level-nine table.

In detail the [reciprocal degree proof](../../series-fibres/RECIPROCAL.md) applies at fixed fractions. Its input is a bound on the degree of full chains before their fractions are integrated. The tree factors above are independent of $g$. Thus $|\beta|=15$, $0\le\beta_c\le5$, and $\beta(F)\le6\operatorname{rank}(F)-|F|$ for every proper core subset. The base powers on $F$ therefore sum to at least $6h(F)+L(F)>9h(F)$ for nonempty $F$, with $h(F)$ its cycle rank. Each insertion tree adds at least $h(F)$. This proves strict convergence term by term for every length.

For explicit coefficient extraction put $g_0=1$. Use the 683,834 nodes $g_c=1+d_c$ for $c=1,\ldots,9$ in the lower set of the reciprocal proof. Write $f(d)$ for the fraction-evaluated determinant product at that node. For a multiindex $k$ in the lower set put
$$
 b_k=\sum_{d\le k}\frac{(-1)^{|k|-|d|}f(d)}
 {\prod_{c=1}^9 \big(d_c!\,(k_c-d_c)!\big)}.
$$
The coefficient $q_\beta$ is the coefficient of $\prod_{c=1}^9 g_c^{\beta_c}$ in
$\sum_k b_k\prod_{c=1}^9\prod_{j=1}^{k_c}(g_c-j)$.
Restore $\beta_0$ by total degree. Thus all source directions and all words use the same 518,124 candidate monomials. In the original index-52 class **every one of these monomials occurs** at each of the three ordinary witness assignments, by the nonzero residue counts in [the certificate](rank.json).

## The three simultaneous witnesses

Put $p=1000003$. Use the three source matrices in [rank.json](rank.json) in vertex order. Each has integer entries, zero total and nonzero determinant on all $\binom{14}3$ triples of rows. The nine bivalent charges are divisible by $p$. For a bare kernel divide the three rational coefficients by $p^9$ before reducing modulo $p$. Exactly nine factors of $p$ are visible in the fixed columns. In the remaining columns all contributions of the bivalent charges disappear modulo $p$. Thus the potentials use only the four unscaled branch sources with the fifth branch restoring their balance. The constant fraction integral is $\prod_c 1/(L_c-1)!$.

This computation is exact over the localization at $p$. Fraction moments in the bare calculation have denominator factors at most 11. The interpolation factorials stop at five. Every node determinant is a positive integer at most $125\cdot6^4<p$, and the period table denominators are units by direct check. The [modular engine](rank.cpp) prepares the 683,834 grounded responses once. At each assignment, eliminate an invertible nine-row minor of the fixed columns, retaining its determinant and row sign. The remaining nine-by-nine determinant uses the nine core potential differences. The kernel code reverses the Newton transformation in two passes, first differences and then conversion of falling factorials to powers. It checks vanishing outside the homogeneous support before summing the 518,124 period triples. The signed 64-bit contractions are safe since $518124(p-1)^2<2^{63}$.

For example, at index 52 the three channel rows, in order $1,\zeta(3),\zeta(5)$ after the division, reduce to
$$
 \begin{pmatrix}
 395969&243643&891998\\
 116441&717921&938235\\
 859090&599002&704763
 \end{pmatrix},\qquad \det=657930\pmod p .
$$
All 54 determinants are nonzero. Inverting the corresponding rational matrices therefore expresses each of the three real generators as a rational combination of physical kernels. This proves equality even if there is an unrecognized rational relation among the real generators.

## One original edge at every insertion length

The [second certificate](dipole.json) uses the same computation with a different set of three sources. Their first components have $+1,-1$ at vertices $0,1$ and vanish elsewhere. All 54 determinants are again nonzero. At index 52 the determinant is $340320$ modulo $p$. The [conductance substitution on the direct edge](../../six-loop-source-polynomials/dipole.md) therefore gives for all three assignments and every integer $m\ge0$
$$
 K_\Gamma[(y_{01}^1)^m]
 =\frac{3\cdot4\cdots(m+2)}{9\cdot10\cdots(m+8)} K_\Gamma[1] .
$$
The quotient is one at $m=0$. The edge $01$ is always a single original segment. Thus three rows still span the full space with this fixed repeated insertion.

Finally fix any component list. For each row of the second certificate call its full source matrix $D$ and the corresponding ordinary witness $G$. At each vertex regard its source as a column and use
$$
 \lambda(t)=
 \begin{pmatrix}1&0&0\\1&t&0\\1&0&t\end{pmatrix}
 (D+tG).
$$
For $t\ne0$ divide the marked kernel by $t^{12}$, the sixth power of the matrix determinant. Linearity of currents and the original source degree 18 make the result a polynomial of degree at most $18+2m$. At zero it gives exactly the repeated first-component value at $D$, independently of the prescribed list. For every triple of vertices the source determinant before the matrix multiplication has nonzero leading coefficient by the test on $G$. Across the three assignments at most $9\binom{14}3$ values of $t$ can fail the triple tests. Interpolate at any $19+2m$ distinct positive integers avoiding those roots. This proves the fixed-edge claim under the full general-position condition.

In fact a **single** positive integer $t$ and thus the same three general-position matrices work simultaneously for every one of the 54 representatives, for any prescribed component list. As observed in the [independent review](../../../../notes/reviews/2026-12-13-k5-three.md), each determinant of three channel rows after the division by $t^{12}$ is a polynomial of degree at most $3(18+2m)$ with nonzero constant term by the dipole calculation. Hence among the first
$$
 1+54\cdot3(18+2m)+9\binom{14}3
$$
positive integers at least one passes every rank and triple test. To cover **all** ordered component lists of length $m$ simultaneously, replace the factor $54$ by $54\binom{m+2}2$. The products on the fixed edge depend only on their three multiplicities.

## Reproduction

Use Python with NumPy, python-flint and the dependencies of the existing six-loop scalar tables, plus a C++17 compiler.

~~~sh
python -B rank.py | cmp - rank.json
python -B rank.py --dipole | cmp - dipole.json
~~~

Both runs are single-threaded with the numerical libraries limited to one thread. Optional zero-based case numbers restrict the recomputation. Each receipt contains the exact source matrices, all modular channel entries, determinants and hashes of the supported polynomials in little-endian 32-bit residue order. The rank calculations certify the span. They do not claim an expanded archive of the rational coefficients at every source, or a classification of other six-loop cores.
