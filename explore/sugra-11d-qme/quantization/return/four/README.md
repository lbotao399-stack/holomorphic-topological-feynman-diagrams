# The classical four-loop term before integration

A finite rule for $\mathcal O_4(I)$ in the [sixth equation](../README.md#coefficients) with arbitrary five-dimensional polarizations. The test fixes one exterior assignment and sums all internal letter assignments for each of eight form counts. No inference is made about cancellations under integration or the sum over placements.

## Graphs and weights

By the [bulk heat face](../../scales.md#the-lower-heat-face-as-a-sum-of-collision-faces), $E-1=6\ell=24$ and $V=E+1-\ell=22$. A self-edge pulls back to zero. A bridge has zero cycle column so its differential is absent. Radial horizontality then kills the projective form. This excludes univalent vertices. In the [scalar-free reduction](../../../curvature-coupling/fourth-order/#strict-reduction-and-translations) the bilinear vertex with $\beta$ transfers a divergence to a longitudinal potential and vanishes. Every remaining density flag is external.

Each other classical vertex has three available flags. There are $3\cdot22-2\cdot25=16$ exterior flags apart from densities. Sixteen vertices are bivalent in the internal graph and six trivalent. Suppress the bivalent ones. The connected bridgeless cubic core has six vertices and nine edges. A loop on the core would make the third edge there a bridge. Parallel edges are allowed. A subdivision consists of nine positive lengths of sum 25.

Sum assignments of labelled exterior fields with polarized vertices. Divide by the stabilizer order of the lengths in the core automorphism group, including parallel permutations. Suppression identifies this stabilizer with the graph automorphisms since the map of core flags determines every subdivision point, even on reversed paths. This is orbit-stabilizer applied to the exponential vertex and edge factorials. Equivalently sum all length assignments on the core and divide by the whole group. There is no root multiplicity. The heat marks already orient the projective integral. Include every density placement with the derivatives of $1/(1-\nu)$ on the labelled inputs at vector vertices.

Delete a subset $S$ of core edges and let $c$ count components including isolated vertices. Restriction of the four-dimensional cycle space to $S$ has rank
$$
 r=4-((9-|S|)-6+c)=|S|+1-c
$$
because the kernel consists of cycles on the complement. All cycle columns along a path agree up to orientation. The columns of the 24 differential rows on these paths lie in six copies of the span on $S$. At a fixed Gaussian sample the rows kill the radial vector, as checked below. Each radial component is nonzero in the interior. Thus a nonzero wedge requires every proper column subset independent. This gives the necessary filter
$$
 \sum_{e\in S}\text{length}_e\le6r\qquad(0<r<4).
$$
Impose this on inclusion-maximal sets of each rank since lengths are positive. Further vanishing is possible.

[Core enumeration](cores.py) takes the least unsaturated vertex and enumerates the multiset of its remaining neighbors. Removing the selected stubs proves completeness inductively. Each pair in the first column denotes one edge.

| Core edges | Group order | Assignments after filter | Orbits | Sum of inverse stabilizers |
|---|---:|---:|---:|---:|
| 01 01 02 13 23 24 35 45 45 | 16 | 10989 | 870 | 10989/16 |
| 01 01 02 13 24 24 35 35 45 | 48 | 1188 | 36 | 99/4 |
| 01 01 02 13 24 25 34 35 45 | 8 | 33669 | 4655 | 33669/8 |
| 01 02 03 12 14 25 34 35 45 | 12 | 161442 | 13770 | 26907/2 |
| 01 02 03 14 15 24 25 34 35 | 72 | 236889 | 3503 | 26321/8 |
| Total | | 444177 | 22834 | 346621/16 |

## The projective heat form

Keep the [incidence and cycle conventions](../../../../../code/htk/CONVENTIONS.md). Use $B$ with the grounded column removed and $C$ with four rows. For the five holomorphic label columns $p$ of total sum zero, use
$$
 B^{\mathsf T}y=p,\qquad Cty=0,\qquad M=CtC^{\mathsf T},\qquad U=\det M .
$$
Here $p$ omits the grounded entry in the first equation and $t$ is diagonal. Use the full incidence matrix when reading an endpoint. Its derivative gives $-B_{ev}y_e$. External jets use their own labels. All labels at a vertex add to zero. The polynomial symbol determines the local differential operator by polarization.

At the identity metric the [heat calculation](../../scales.md#smooth-sector-forms-with-arbitrary-exterior-fields) gives complex rows $-4\sum_e C_{ae}y_{ei}\,dt_e$ for direction $i$ and cycle $a$. Real rows are $-\sum_e C_{ae}\chi_e\,dt_e/(2\sqrt{t_e})$, with centered covariance
$$
 \langle\chi_e\chi_f\rangle=2\left(\delta_{ef}
    -\sqrt{t_e t_f}(C^{\mathsf T}M^{-1}C)_{ef}\right).
$$
Thus $C\sqrt t\,\chi=0$ almost surely, proving radial horizontality together with $Cty=0$. Order the twenty complex rows by direction and cycle, then the four real rows by cycle. Moving the real block has sign $(-1)^{4\cdot20}=1$. The [extraction exponents](../../../../../code/htk/CONVENTIONS.md) $\binom{25}2\binom62$, $4\cdot6$ and $21\cdot4\binom62$ are even.

Fix edge 25 last and use the remaining ordered differentials. Let $H$ be the twenty by twenty-four matrix of $C_{ae}y_{ei}$ and let $R=C^{\mathsf T}M^{-1}C$. For each four-element set $S=\{i<j<k<l\}$ of free edges write $\bar S$ for the ordered complement among the 24 free edges. The heat coefficient of their ordered volume is
$$
 \frac{4^{20}U^{-11/2}}{(32\mathrm i)^4(4\pi)^{22}}
 \sum_{S}
 \operatorname{sgn}(\bar S,S)\det H_{\bar S}\det C_S\,
 \frac{R_{ij}R_{kl}+R_{ik}R_{jl}+R_{il}R_{jk}}4 .
$$
The diagonal covariance term repeats a differential, each other pairing gives $-R_{ij}/2$, and the three pairings have positive Wick signs before antisymmetrizing the columns. The constant factor is $2^{-24}\pi^{-22}$. Integrate over positive ratios using the inward orientation of the heat comparison, with last coordinate sign $(-1)^{24}$. The compact sector bounds there apply to each numerator.

## The field tensor

Fix one of the $w$-potential placements. Each edge has one vector and one potential, so the number $m$ of three-potential vertices satisfies
$$
 w=(22-m)+3m-25=2m-3,\qquad m=2+(w-1)/2 .
$$
There are $16-w$ exterior vectors. Take all odd $1\le w\le15$. Each assignment of internal flags is specified by the vector end on each edge. Impose even vector count at each vertex including the exterior flags. This is sufficient by trivalence. The binary incidence matrix of a connected graph has rank 21, by a spanning tree. Compatibility of the last parity condition follows from $25+16-w$ being even. Thus there are exactly $2^{25-21}=16$ assignments in every case. This holds also for arbitrary density flags.

Use the [two source cubics](../../../collaboration/gamma_ward.md#the-two-possible-vertices). Insert a basis vector and its dual on each internal edge and sum the five indices independently. At a vector vertex with ordered vector slots $x,x'$ and potential $a$ of derivative label $p_a$, use
$$
 p_a(x)a(x')-p_a(x')a(x).
$$
At the other vertex with potentials $a,b,c$ use
$$
 g\,\varepsilon(a,p_b,b,p_c,c).
$$
The six permutations agree by conservation and antisymmetry, cancelling $1/6$. Setting any exterior potential to its own derivative label gives zero at each assignment. Multiply the tensors by the permutation sign taking all vector slots in vertex order, locally ordered as above, to internal edge order followed by exterior vector label order. Indeed only the vector letters are odd. Reversing the whole list of left edge derivatives has sign $(-1)^{\binom{25}2}=1$. The order of the 25 edges in this rule must be the order used for the heat form. For general component fields extract the coefficient of the ordered common center differentials with the same graded rule as in the heat comparison.

Each assignment has $22+m$ vertex derivatives and twenty from the complex heat rows. Thus the result has $44+(w-1)/2$ derivatives, exactly one above the primitive. Multiply by the heat form and use the graph weights above to obtain the unrooted contact. Its factor in the action equation is $u^2$.

## Nonplanar check

Use $K_{3,3}$ with the two parts numbered $0,1,2$ and $3,4,5$. Order paths lexicographically across the parts. Their lengths are $3,3,3,3,3,3,3,2,2$. Place the potentials at the first $w$ subdivision vertices. [Point replay](point.py) fixes integer labels and transverse vector polarizations independent of the test prime. It solves for currents by the cycle constraints and separately by the grounded Laplacian. For the heat sum it uses all $\binom{24}4=10626$ choices of real columns, then independently eliminates twenty columns and evaluates the projected Gaussian fourth moment in four variables. For the tensors it contracts every chain to opposite ends in two runs, changing the local vector order, cycling the bare potential and contracting the core in different orders. Matrix entries are reduced after each contraction. The intermediate integer contractions use at most five summed indices with entries below 1013 after reduction. There is also a gradient test for every flow.

Here are the products of the heat sum and the signed field sum, omitting $g^m$ and the common nonzero prefactor including $U^{-11/2}$. The heat sums are $789,745$ and the respective $U$ residues are $349,99$.

| Prime | 1 | 3 | 5 | 7 | 9 | 11 | 13 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1009 |757|947|825|961|169|84|464|747|
| 1013 |445|532|410|713|93|538|532|261|

All denominators are units in the respective tests. Thus the rational part of each fixed-placement coefficient is nonzero over the rationals at positive times. This concerns the integrand, including all internal contractions. The integrated contact is used via the wall construction.

~~~sh
python3 -IB cores.py | cmp - cores.log
python3 -IB point.py | cmp - point.log
~~~
