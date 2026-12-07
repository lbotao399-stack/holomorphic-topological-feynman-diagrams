# Six-loop kernels on the three $K_5$ subdivisions with arbitrary sources

In two holomorphic dimensions, the admissible six-loop graphs with $K_5$ core subdivide three of its edges. There are three shapes. For each shape the bare kernel at zero displacement is now an explicit polynomial in seven independent source vectors. The eighth vertex source is their negative sum. The coefficient files below specify the entire polynomial as a finite sum of determinants with rational weights in each of the channels $1,\zeta(3),\zeta(5)$. Here $\zeta$ is the Riemann zeta function. The representation also applies when some sources vanish or their span drops rank.

| Subdivided core edges | Integer coefficients of the three channels in node order |
|---|---|
| $01,23,34$ | [Rational](two_edge_path_plus_disjoint_edge.1.txt.gz) · [ζ(3)](two_edge_path_plus_disjoint_edge.z3.txt.gz) · [ζ(5)](two_edge_path_plus_disjoint_edge.z5.txt.gz) |
| $01,02,12$ | [Rational](triangle.1.txt.gz) · [ζ(3)](triangle.z3.txt.gz) · [ζ(5)](triangle.z5.txt.gz) |
| $01,12,23$ | [Rational](three_edge_path.1.txt.gz) · [ζ(3)](three_edge_path.z3.txt.gz) · [ζ(5)](three_edge_path.z5.txt.gz) |

The [manifest](weights.json) gives each column's positive denominator, hash, node constraints and chain lengths. The three [earlier exact values](../series-fibres/CORE_RESULTS.md) provide independent checks at a single source assignment. The new coefficients are independent of every source.

The [higher-current calculation](dipole.md) integrates finite words at arbitrary balanced sources and proves the sharp period span at each order on each shape. For an edge driven by a dipole in one source component, rescaling its conductance gives every repeated moment as a rational multiple of the bare integral. Three complete second moments have separate monomial integrations.

## Reading the polynomial

Order the ten core edges lexicographically on vertices $0,1,2,3,4$. Assign vertices $5,6,7$ to the three subdivided edges in that order. Orient each path from smaller to larger core vertex and list its segments in traversal order. This gives 13 original edges. For the index $h$ of a stored coefficient, read nine digits $h_j$ between zero and five. Their sum is at most 15. Retain the rows obeying every subset bound in `node_constraints`, in increasing order of $\sum_{\substack{0\le j<9\\\mathrm{digit\ positions}}}6^j h_j$. The conductance of core edge $01$ is one and those of the remaining edges in order are $1+h_j$. There are 683,834 such nodes.

At a node put $R_c=1/g_c$ on core edge $c$ of conductance $g_c$. Give an unsplit edge time $R_c$. On a split edge the ordered times are $xR_c,(1-x)R_c$. Use the five values $x=j/6$ for $j=1,\ldots,5$ with respective weights

$$
(w_1,w_2,w_3,w_4,w_5)=\frac1{20}(11,-14,26,-14,11).
$$

For an assignment of the three fractions, $t$ denotes all thirteen times. Use the original oriented cycle matrix $C$, Kirchhoff polynomial $U(t)$ and holomorphic currents $y_e^i(t;\lambda)$. Here $i=1,2$ labels the chosen holomorphic coordinates, $e$ labels an oriented edge, and $r=1,\ldots,6$ labels the cycles. The currents are the differences of grounded vertex potentials divided by $t_e$, with the prescribed divergences $\lambda$. Thus each $y_e^i$ is a linear polynomial in the sources at every node, with rational coefficients.

For a stored coefficient row $h$, the polynomial multiplying its weight is the reciprocal numerator $Q(1+h)$ in the [core reconstruction](../series-fibres/RECIPROCAL.md). Its explicit value is

$$
Q(1+h)=
\left(\prod_{c\in E(K_5)}g_c^5\right)
\sum_{\substack{1\le j_1,j_2,j_3\le5\\\mathrm{interval\ nodes}}}
w_{j_1}w_{j_2}w_{j_3}\,
\frac{U(t)^6}{t_{12}}
\det\!\left[C_{re}\,y_e^i(t;\lambda)\right]_{(i,r),\,0\le e<12}.
$$

The omitted original edge has index 12 with zero-based edge numbering. Its positive cofactor sign and the power $U^6$ follow from $P=U^8D$ and the original density $D=\det[Cy]/(t_{12}U^2)$. Each interval has polynomial degree at most five. The five weights reproduce $1/(k+1)$ for the six monomials $x^k$, $0\le k\le5$.

For each of the three channels, multiply $Q(1+h)$ by the signed integer in row $h$, sum over the stored nodes, and divide by the positive denominator of that column. These three sums are the coefficients of $1,\zeta(3),\zeta(5)$ in $K_\Gamma(\lambda;0)$. All inverses in this formula depend only on the positive times. The determinant has six rows in each source direction, so the formula has bidegree $(6,6)$ and transforms by the sixth power of the determinant of a change of source frame.

## Why the coefficients integrate every source monomial

After the exact integrations over the three interval fractions, the reciprocal core polynomial $Q(g)$ has total degree 15, degree at most five per edge and the graphic bounds

$$
\sum_{\substack{c\in F\\\mathrm{core\ edges}}}\beta_c
\le 6\operatorname{rank}_{\rm gr}(F)-|F|.
$$

Here $\beta_c$ is a conductance exponent, $F$ is a proper core edge set and its graphic rank is five minus the number of connected components including isolated vertices. The bounds apply before setting the sources. They follow from the rank of the original cycle columns on the complementary chains. There are 518,124 homogeneous exponent rows satisfying the bounds. [Derivation of the degree and rank bounds](../series-fibres/RECIPROCAL.md)

For a chain of length $L_c$, the monomial with exponent $\beta$ integrates to the tabulated scalar period $I_8(K_5;\alpha)$ with

$$
\alpha_c=5-\beta_c+L_c,\qquad
\sum_{\substack{c\in E(K_5)\\\mathrm{core\ edges}}}\alpha_c=48.
$$

Every edge has $1\le\alpha_c\le7$. A triangle has total power at least $18-9=9$. A four-vertex clique has total power at least $36-12+1=25$, since it contains a subdivided edge. These strict inequalities are the positive $K_5$ cut conditions at level eight. The three shapes use 28,189, 20,587 and 32,028 distinct tabulated orbits, respectively. [Source period table](../k5/tables/K5_q8.json)

Setting $g_{01}=1$ gives a polynomial in nine variables. On its downward-closed interpolation grid prescribe the preceding period on each homogeneous-support monomial; give the other grid monomials moment zero. Their coefficients in $Q$ vanish by the original homogeneous bounds. Let $M$ denote one rational channel of this linear functional. In one variable Newton interpolation on consecutive integers gives

$$
f(x)=\sum_{\substack{0\le k\le5\\\mathrm{Newton\ degrees}}}
\frac{(x-1)\cdots(x-k)}{k!}
\sum_{\substack{0\le j\le k\\\mathrm{difference\ nodes}}}
(-1)^{k-j}\binom{k}{j}f(1+j).
$$

The empty product at $k=0$ is one. In nine variables the products of these Newton polynomials span the same lower set, since their lower monomials lie in that set. Apply $M$ to each product and collect each nodal evaluation. This gives precisely the stored signed weights. The inverse check uses the values $\binom{h_j}{k}$ at the nodes and separately expands each ordinary power in this binomial basis by forward differences. It recovers **all 683,834 prescribed monomial moments in each of nine columns**, with rational arithmetic. Equality on this entire polynomial space proves the result for arbitrary source entries.

## Sources at the three bivalent vertices

Set the five core sources to zero and take $\lambda_7=-\lambda_5-\lambda_6$. Each kernel then equals the sixth power of $\det(\lambda_5,\lambda_6)$ times the following coefficient.

| Subdivided edges | Coefficient |
|---|---|
| $01,23,34$ | $\dfrac{122519}{30481920000}+\dfrac{13129}{952560000}\zeta(3)-\dfrac{1}{50400}\zeta(5)$ |
| $01,02,12$ | $0$ |
| $01,12,23$ | $-\dfrac{417317}{91445760000}-\dfrac{25373}{1905120000}\zeta(3)+\dfrac{1}{50400}\zeta(5)$ |

For the triangle, exchanging the two untouched core vertices $3,4$ exchanges three pairs of original edges. The odd column permutation reverses the oriented projective cofactor. Each cycle-basis determinant occurs twice, and reversing the orientation of an edge reverses both its cycle column and its current. The sources at vertices $5,6,7$ are fixed. Hence the integral equals its negative. The other two entries have strictly nonzero rational enclosures in the [evaluation record](checks.json).

## Opposite sources on the two untouched triangle vertices

Take $\lambda_0=\lambda_1=\lambda_2=0$, $\lambda_3=p=-\lambda_4$ and $\lambda_7=-\lambda_5-\lambda_6$. When $\lambda_5,\lambda_6$ are independent, write $p=x\lambda_5+y\lambda_6$. The triangle kernel is

$$
K_\Gamma(\lambda;0)=\det(\lambda_5,\lambda_6)^6\,xy(x-y)
\bigl[A+B(x^2-xy+y^2)\bigr],
$$

where the cubic and quintic coefficients are

$$
\begin{aligned}
A&=\frac{23753}{72576000}+\frac{15157}{18144000}\zeta(3)-\frac{97}{75600}\zeta(5),\\
B&=-\frac{7967}{195955200}+\frac{817}{8164800}\zeta(3)-\frac{1}{12960}\zeta(5).
\end{aligned}
$$

The swap $3\leftrightarrow4$ makes the response odd in $p$. The core swaps $0\leftrightarrow1$ and $1\leftrightarrow2$ induce the bivalent swaps $6\leftrightarrow7$ and $5\leftrightarrow6$. Both permute the thirteen edges oddly. In the $\lambda_5,\lambda_6$ frame they send $(x,y)$ to $(x-y,-y)$ and $(y,x)$, respectively. The determinant prefactor is even under each frame reversal. Hence the remaining polynomial changes sign under each reflection and vanishes on their three fixed lines $y=0$, $x=y$, $x=0$. It is divisible by $xy(x-y)$.

Along any ray $p\mapsto t p$, choose a source frame with $p$ along its first axis. Only six determinant rows can depend on $t$. Oddness lowers the maximum degree to five. After division by $xy(x-y)$ the quotient is an even reflection-invariant polynomial of degree at most two. Invariance under $(x,y)\mapsto(y,x)$ leaves a quadratic of the form $u(x^2+y^2)+vxy$. Invariance under $(x,y)\mapsto(x-y,-y)$ gives $v=-u$. At $(1,2)$ and $(2,4)$ the two evaluations in the unit-determinant frame are $-2(A+3B)$ and $-16(A+12B)$. The independently evaluated direction $(2,3)$ gives $-6(A+7B)$ in all three channels. [Edge permutations and certified integrals](triangle_response.json)

Cramer's rule gives $x=\det(p,\lambda_6)/\det(\lambda_5,\lambda_6)$ and $y=\det(\lambda_5,p)/\det(\lambda_5,\lambda_6)$. Multiplication by the sixth determinant power clears every denominator and leaves at least one factor of $\det(\lambda_5,\lambda_6)$ in each term. The polynomial therefore extends to dependent bivalent sources, where it vanishes for every $p$.

## All thirteen first currents

The positive current moment on oriented edge $e$ is the integral of $D_\Gamma y_e^a$ in the same projective measure as the bare kernel. The free index $a$ belongs to the two-dimensional holomorphic current space. The displacement derivative at zero has the opposite sign. Each row below gives both components on all 13 original edges. The second column uses the eight original sources stored in each case. The last column gives coefficients for *every* balanced source assignment supported on vertices $5,6,7$.

| Subdivided edges | All eight vertices sourced | Bivalent-source coefficients |
|---|---|---|
| $01,23,34$ | [26 components](two_edge_path_plus_disjoint_edge.currents.json) | [26 coefficients](two_edge_path_plus_disjoint_edge.bivalent-currents.json) |
| $01,02,12$ | [26 components](triangle.currents.json) | [26 coefficients](triangle.bivalent-currents.json) |
| $01,12,23$ | [26 components](three_edge_path.currents.json) | [26 coefficients](three_edge_path.bivalent-currents.json) |

For the last column, multiply the two entries on edge $e$ by $\lambda_5^a,\lambda_6^a$, respectively, add and multiply by $\det(\lambda_5,\lambda_6)^6$. The determinant comes from the six pairs of rows in the original density. The remaining current transforms as a vector. Polynomiality extends this formula to dependent sources.

For the triangle the bare kernel vanishes throughout this source family. The current on $0\to3$ is

$$
\det(\lambda_5,\lambda_6)^6(\lambda_5^a-\lambda_6^a)
\left(\frac{23123}{1536288768000}-\frac{89}{7112448000}\zeta(3)\right).
$$

The scalar in parentheses lies strictly between $95412359741/10^{22}$ and $95412359742/10^{22}$. The currents on $1\to3$ and $2\to3$ have vector factors $\lambda_7^a-\lambda_5^a$ and $\lambda_6^a-\lambda_7^a$, respectively. Exchanging vertices 3 and 4 negates each of these three currents. The other seven edges have zero current. The signed sums vanish at every vertex. [Exact coefficients and enclosure](bivalent_current_controls.json)

### Integration at arbitrary balanced sources

Use the same reciprocal polynomial as in the bare calculation, before integrating its three fractions. Besides its bare moment $Q$, integrate it with the first fraction $x_j$ on split chain $j$ for each $j=1,2,3$. These four polynomials have the same conductance support. The additional factor raises the separate interval degree from five to six on one chain. The resulting three interval denominators divide $420\cdot60^2=1512000$ for integral sources. Since $0\le x_j\le1$, the earlier coefficient-norm bound still applies before clearing this denominator. The [evaluator](first_currents.py) reproduces each of the four polynomials by integer reconstruction past twice its proven coefficient bound. A four-point Gauss rule integrates degrees zero through seven at each splitting prime.

In the spanning-tree formula for $Uy_e^a$, fix the core tree $\tau$. Every segment of a chain in $\tau$ survives. A chain outside $\tau$ omits one segment and contributes its total resistance $R_c$ after summing over the choice. On a split chain the first and second segments are omitted with respective weights $x_j,1-x_j$. Connecting the bivalent vertex to the opposite endpoint moves its source between the two ends. For fixed $\tau$ each source travels along the unique path in that tree, so the conditional original-edge flow is affine in the three fractions. Its constant and linear coefficients are obtained from the zero corner and the three unit corners. The four other corners independently verify the affine identity.

For a supported bare exponent $\beta$ the core tree therefore uses the scalar period with powers

$$
\alpha_c'=5-\beta_c+L_c+\mathbf1_{c\notin\tau},
\qquad I_9(K_5;\alpha').
$$

For any proper nonempty edge set $F$ with cycle rank $h(F)$, $|F\setminus\tau|\ge h(F)$. Thus its level-nine convergence margin is at least its strictly positive level-eight margin. Multiply each of the four polynomial coefficients by its corresponding conditional-flow coefficient and this period. Summing over the 125 trees and 518,124 supported exponents integrates each current with all original sources retained. Summing the unweighted moment over the same trees gives the level-eight bare kernel by the Kirchhoff identity. [Scalar certificate](../k5-boundary/README.md#complete-level-nine-table)

### Independent insertion check

The [second integration](check_first_currents.py) grounds core vertex 4, computes the potential differences from the three-by-three cofactors of the vertex Laplacian and inserts the current before interpolation. Its reciprocal numerator has total degree $60-(35+6)=19$ and degree at most six on one edge. The original rank bound with one insertion gives $\deg_F\le7\operatorname{rank}_{\rm gr}(F)-|F|$. In particular a triangle has bound 11, a triangle and its disjoint edge have bound 17, and a four-vertex clique has bound 15. With the last conductance set to one these bounds give 3,331,023 nodes containing 2,431,520 homogeneous monomials. This integration assigns the unshifted level-nine power $6-\beta_c+L_c$ directly to each supported monomial.

For each of six source assignments the check recovers every monomial moment on that grid in all three channels modulo 1999999913. This prime is absent from all integer reconstructions. Every one of the 468 integrated channel entries agrees. At one nonuniform point per assignment, 343 uncompressed original determinants and grounded original current evaluations also check the numerator. [Eight-source records](first_current_controls.json) · [Bivalent-source records](bivalent_current_controls.json)

To replay one shape or evaluate eight balanced rational source pairs from a JSON file, run

~~~sh
python3 first_currents.py triangle
python3 first_currents.py triangle --bivalent
python3 first_currents.py triangle sources.json
python3 check_first_currents.py
python3 check_first_currents.py --bivalent
~~~

## Replay

From the repository root, with NumPy, SymPy, NetworkX and an OpenMP-capable GNU `g++` on the executable path, run

```sh
python3 explore/circuit-general/six-loop-source-polynomials/weights.py
python3 explore/circuit-general/six-loop-source-polynomials/checks.py
python3 explore/circuit-general/six-loop-source-polynomials/triangle_response.py
```

The first command derives the coefficients from the scalar table, checks every moment and compares every stored integer. The second integrates 125 rational original-determinant terms at one node per shape and compares the results modulo a splitting prime with the inherited compressed sampler. It then evaluates all three fixed-source controls and all three bivalent-source kernels through the stored weights. The third verifies the triangle permutations and reconstructs the cubic and quintic coefficients with a third direction as a control. These integrations use integer reconstruction with a proven height bound. For a source file containing eight balanced pairs of integers or quoted rational numbers, the same evaluator is available directly.

```sh
python3 explore/circuit-general/six-loop-source-polynomials/source_polynomial.py triangle sources.json
```

If $D Q$ has integral coefficients of absolute value at most $B$ in the inherited height certificate, and $d$ clears the period moments in a channel, then $Dd$ times the channel result is an integer of absolute value at most $B\sum_{\substack{\beta\\\mathrm{supported\ monomials}}}|dM(g^\beta)|$. Reconstruction stops only when the product of the distinct primes exceeds twice this bound.
