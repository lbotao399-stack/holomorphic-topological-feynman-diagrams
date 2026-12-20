# An explicit nine-field counterterm

Take the cyclic colour basis $T_1,T_2,T_3$ with $[T_1,T_2]=T_3$ and cyclic permutations, with the identity pairing as in the [original three-loop calculation](../README.md#the-square-on-a-single-ghost). Write $Z$ for the coefficient of $\zeta(3)$ there. Use the [nine-slot convention](../sl2/cohomology/README.md#rank-witnesses). For colour $X_i$ and momentum $p_i$ at slot $i$ starting at zero, a string of five digits stands for the determinant of those five momenta in the indicated order. In each row multiply the three determinants by
$$
 \langle X_0,X_1\rangle\langle X_2,X_3\rangle
 \langle X_4,X_5\rangle\langle X_6,[X_7,X_8]\rangle .
$$
Alternate over all nine colour-momentum pairs without a factorial divisor. Let $B$ be the linear combination with the following coefficients.

| First minor | Second minor | Third minor | Coefficient in $B$ |
|---|---|---|---:|
| 01267 | 03578 | 34568 | $95971/13412044800$ |
| 03578 | 12357 | 45678 | $-60131/6706022400$ |
| 01368 | 02478 | 12457 | $16663/5029516800$ |

Every digit occurs in every row. The full identity on conserving waves is
$$
                           Z+Q_0 B=0 .
$$
Thus adding $\zeta(3)B$ in the stripped order-three convention removes the entire irrational term. The metric here is specific to this table. The separate [existence argument](zeta.md) uses formal defining traces.

## Why three measurements suffice

The [rank witnesses](../sl2/cohomology/witnesses.json) give a 13-dimensional space of classical variations of weight $\det^3$ at length ten. Every cocycle is such a variation. Evaluation at thirteen conserving inputs with one zero momentum has rank ten on this space. The [calculation](primitive.py) uses the same thirteen columns with the [original unmerged momenta](../sl2/cohomology/verify.cpp). Thus at most three dimensions survive the zero-slot test. The graph coefficient $Z$ passes the test by [the current-column argument](zeta.md#the-graph-input). The variations of the three rows also pass it. In the variation the terms where the new ghost has no derivative sum to the simultaneous adjoint action on an invariant tensor.

Use $e_1,\ldots,e_5$ for the five unit covectors. The final momentum in every line balances the first nine. In the colour column a digit $j$ denotes $T_j$.

| Colours | First nine momenta |
|---|---|
| 1231233333 | $e_1,e_1,e_1,e_2,e_2,e_2,e_3,e_4,e_5$ |
| 1231223233 | $e_1,e_1,e_1,e_2,e_2,e_3,e_3,e_4,e_5$ |
| 1231223233 | $e_1,e_1,e_1,e_2,e_2,e_3,-e_3,e_4,e_5$ |

The matrix of $Q_0$ on the three rows, and the independently integrated graph values on the same probes, are
$$
 \begin{pmatrix}
 0&-288&0\\
 60&-72&-60\\
 -60&256&36
 \end{pmatrix},
 \qquad
 \begin{pmatrix}
 -60131/23284800\\
 -2937761/3353011200\\
 8736421/3353011200
 \end{pmatrix}.
$$
The matrix has determinant $-414720$. Its product with the counterterm column is minus the displayed vector. This also proves the upper bound three is attained. No interpolation in external momentum is needed.

## Integrating the entire colour orbit

[project.py](project.py) contracts the fourteen antisymmetric tensors on all $3^{10}$ colour words. Each entry has at most $3^{16}$ unit summands. It uses edge order followed by the external slot at each vertex, with the sign of moving the flags to the sixteen tail-head pairs followed by the ten ordered external slots. A simultaneous local transposition reverses both the tensor and the sign. All internal summations here are integer operations.

Group identical momenta. On the first probe the block sizes are $3,3,4$, on the other two $3,2,2,3$. Permuting the final block fixes the earlier directions and changes the determinant on the remaining coordinates by the permutation sign. The balancing momentum respects this change by conservation. On the last probe the third block is an opposite pair. Interchanging it is a reflection fixing every other momentum. Use these signs cubed together with the exterior sign. A triple of repeated directions requires a nonsingular cycle minor. A collinear pair requires independent cycle columns. These conditions follow by differencing along the chains. Graph automorphisms preserve each complete summand, including the transported Wick sign, so a representative carries its orbit size before division by the graph stabilizer.

For the first two probes, interchanging the two equal-size blocks of repeated momenta is a reflection as well. It can be used whenever both representatives are present. The first probe below counts the representatives after this reduction. No assumption of equal colours in a momentum block enters.

## The tetrahedral residue from two moments

The $27$ parallel-core graphs have rational integrals. Use the [linear numerator](../../../nonSP/verify/k4_periods/current_minor.py) on the $56$ tetrahedral graphs. At an edge $e$, $C_e$ is its three-component cycle column and $y_e$ a particular tree flow in five coordinates. Form the eight-entry column $b_e=(C_e,y_e)$. The first sixteen columns of the determinant of order 24 are $C_e\otimes b_e$ in edge order. The last eight columns indexed by $(r,s)$ in row order on the three by three matrix, omitting $(3,3)$, are
$$
 \sum_{\substack{e\\\text{edges}}}t_e (C_e)_s\, e_r\otimes b_e .
$$
Here $e_r$ is the $r$th basis vector of the cycle space and $(C_e)_s$ denotes the $s$th entry of the array. Use the original matrix order on the first nine coordinates and momentum-major order on the remaining fifteen. This is the homogeneous numerator over $U^8$, where $U$ is the cycle resistance determinant. Fraction-free elimination of the fixed columns gives an eight-dimensional quotient. With pivot minor $d$ each of the last eight projected vectors has been multiplied by $d$, so divide their determinant by $d^7$ with the column sign included. A deficient fixed block contributes zero.

Orient each chain $h$ consistently. Write $\sigma_e$ for the edge comparison sign. The oriented cycle column $C_h=\sigma_e C_e$ is constant on that chain. Each of the three row groups uses distinct chains by multilinearity, with the corresponding cycle minor. A chain occurring in all three groups gives zero. Indeed with
$$
 b=\sum_{\substack{e\in h\\\text{segments}}}t_e\sigma_e b_e
$$
the combination $C_h\otimes b$ is already in the span of the fixed columns. The three projected vectors $e_r\otimes b$ are dependent. This leaves at most **two occurrences per chain**.

For a numerator monomial with segment exponents $k_e$, put $a_h=|h|+\sum_{e\in h\ ;\ \text{segments}}k_e$, with $|h|$ its number of segments. Integration over the chain simplices gives the factor $\prod_e k_e!/\prod_h(a_h-1)!$. This denominator cancels exactly in the [tetrahedron coefficient formula](../../../circuit-general/tetrahedral-residue/README.md#coefficient-theorem). If $D$ denotes the [cut polynomial](../../../circuit-general/tetrahedral-residue/tetrahedron.py) in the six core times, the weight left is
$$
             \frac{6}{7!\,13!}\,[t^{a-1}]D^6\prod_e k_e! .
$$
In this coefficient extraction $t$ denotes the six core variables in lexicographic edge order. One may apply the coefficient formula after collecting the monomials per power vector. Nonconvergent powers have zero collected coefficient by the absolute sector bound. The polynomial coefficient is zero there too.

Write $v_{e,r}$ for the projected $e_r\otimes b_e$. The two required factorial-weighted moments for chain $h$ are therefore
$$
 u_r=\sum_{\substack{e\in h\\\text{segments}}}\sigma_e v_{e,r},
 \qquad
 u_r\wedge u_s+\sum_{\substack{e\in h\\\text{segments}}}v_{e,r}\wedge v_{e,s}.
$$
The second term changes the equal-segment weight from one to $2!$. Multiply in chain order with the permutation sign and the cycle minors. [residue.cpp](residue.cpp) builds the exterior products with signed overflow trapping and exact pivot divisions. [residue.py](residue.py) supplies the six-variable coefficients and checks against the original polynomial determinant expanded in sixteen variables.

| Probe | Weighted assignments | Nonzero residues |
|---|---:|---:|
| First | 15264 | 10111 |
| Second | 127452 | 91562 |
| Third | 272498 | 194051 |

[All graphs](residue.json) · [Rank, 324 original-determinant comparisons and counterterm replay](primitive.log). Run `python residue.py` and `python primitive.py | diff - primitive.log`. The first probe agrees on every graph with the [previous independent calculations](../curvature.json).
