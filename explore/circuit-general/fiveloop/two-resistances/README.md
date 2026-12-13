# Two resistance integrations on the eleven open five-loop kernels

A [later calculation](../../three-stars/README.md) completes the historical kernels for graphs 57, 61 and 65 and proves their stronger integer-index bound. This report describes the eleven cases before that integration.

Use the eleven original oriented edges, root and integer sources of the five-loop $\mathbb C^2$ census. At the historical sources we integrate the physical density over any two positive resistances, with arbitrary positive values for the other nine. Setting one of the nine to one fixes the projective scale and leaves eight integrations for the full kernel. Every result at rational remaining resistances is rational plus a rational multiple of the logarithm of a positive rational number.

For graph 68 with edges 0 and 1 integrated and every other resistance one, the result is

$$
\frac{81955806001}{229582512000000}
-\frac{220048157}{177147000000}\log\frac43 .
$$

All 605 pairs agree in both orders. With the other resistances one, 574 integrals are strictly negative and 31 strictly positive. For each graph a fixed pair also takes both signs as the other resistances vary at fixed projective scale. The certificate gives the two sets of resistances and both exact values. [Graph inputs](../source_rank/README.md) · [Exact values and certificates](checks.json)

## Integrating the original numerator

Call the two resistances $x,y$. The original Kirchhoff polynomial $U$ has the form $Axy+Bx+Cy+D$ because it is affine in each edge. All four coefficients here are evaluated at the remaining resistances. In the cycle matrix of the graph, let $M_0$ be the resistance-weighted cycle matrix product with the two chosen resistances set to zero. Its determinant $D$ is positive since a tree can contain both chosen edges of a simple graph. Let $v_1,v_2$ be the two cycle columns. The determinant lemma gives

$$
B=D\,v_1^{\mathsf T}M_0^{-1}v_1,\quad
C=D\,v_2^{\mathsf T}M_0^{-1}v_2,\quad
BC-AD=D^2(v_1^{\mathsf T}M_0^{-1}v_2)^2 .
$$

Every edge lies on a cycle, so $B,C>0$ and $0\le AD\le BC$. Clearing $U^7$ from the bare physical density gives a polynomial of degree at most four in each of $x,y$. Thus its 25 coefficients are obtained by evaluating the signed current determinant on $\{1,\ldots,5\}^2$ and inverting two degree-four Vandermonde matrices. The two selected edges can include the edge omitted in the determinant formula. The original factor $(-1)^{e_0}/t_{e_0}$ remains in that evaluation. [Degree bound and orientation](../../../../code/htk/support.py) · [Original density](../../../../code/htk/brute.py)

For any monomial $x^iy^j/U^q$, put $m=i+1$, $n=q-m$ and $\eta=1-AD/(BC)$. The bare input has $q=7$. For positive integers $a,b$ write $\mathrm B(a,b)=(a-1)!(b-1)!/(a+b-1)!$. Integrating $x$ gives $\mathrm B(m,n)(Ay+B)^{-m}(Cy+D)^{-n}$. In the second integral use $u=Cy/(Cy+D)$,

$$
\int_0^\infty\!\int_0^\infty\frac{x^iy^j\,dx\,dy}{(Axy+Bx+Cy+D)^q}
=\frac{\mathrm B(m,n)D^{j+1-n}}{C^{j+1}B^m}
 \int_0^1\frac{u^j(1-u)^{q-j-2}}{(1-\eta u)^m}\,du .
$$

For $\eta=0$ the last integral is $\mathrm B(j+1,q-j-1)$. For $\eta=1$ it is $\mathrm B(j+1,n-j-1)$ whenever the monomial is convergent. In the latter case the cycle columns are dependent and the original bare numerator has pair degree at most four by the subset-rank bound. At $0<\eta<1$, expand $(1-u)^{q-j-2}$ by the binomial theorem. Each remaining term of degree $h$ is integrated by $v=1-\eta u$,

$$
\int_0^1\frac{u^h}{(1-\eta u)^m}\,du
=\eta^{-h-1}\sum_{\substack{0\le\ell\le h\\\mathrm{binomial\ terms}}}
(-1)^\ell\binom h\ell
\begin{cases}
[1-(1-\eta)^{\ell-m+1}]/(\ell-m+1),&\ell\ne m-1,\\
\log[BC/(AD)],&\ell=m-1 .
\end{cases}
$$

For all 605 pairs the original grounded Laplacian checks the interpolated numerator away from the sampling grid. The two orders agree coefficientwise in $1,\log[BC/(AD)]$. The eight pairs with dependent cycle columns and the 15 pairs with zero transfer between the columns integrate to rational values at the unit settings. Every other pair has nonzero logarithmic coefficient there. For one pair on each graph a separate partial-fraction decomposition at the negative poles in $y$ reproduces both coefficients. For a sign test reduce the rational log argument by powers of two to $1\le r\le2$ and put $v=(r-1)/(r+1)$. After $k$ terms of $2\operatorname{arctanh}v$, the remainder is bounded by $2v^{2k+1}/[(2k+1)(1-v^2)]$. These rational intervals separate every sign reported above. [Integration code](marginal.py) · [Independent checks](verify.py)

## Period spaces of the remaining integrations

The original oriented spanning-tree expansion writes any finite product of holomorphic currents at rational sources as a finite rational combination of individually convergent positive-integer scalar integrals. Each source on an internal vertex of a series path is included before its resistance is integrated. The series integrations on each scalar term are beta factors, so the five cores below suffice at every finite current order. [Convergence and source expansion](../../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)

For an edge ordering, its vertex width is the largest number of vertices incident to both a processed edge and an unprocessed edge at any prefix. The table uses the minimum over orderings. The replay computes that minimum by recursion on all edge subsets and matches each original reduced graph to the indicated skeleton. The weight of a multiple zeta value is the sum of its nested-sum exponents. Allowing independent signs in such nested sums gives alternating Euler sums.

| Core | Historical graphs | Minimum vertex width | Periods allowed | Maximum weight |
|---|---|---:|---|---:|
| $Z_5$ | 49, 51, 53, 54, 58 | 3 | ordinary multiple zeta values | 8 |
| $K_{3,3}+e$ | 57, 61, 65 | 4 | alternating Euler sums | 8 |
| $V7_0$ | 66 | 3 | ordinary multiple zeta values | 9 |
| $V7_2$ | 68 | 3 | ordinary multiple zeta values | 9 |
| $V7_3$ | 67 | 4 | alternating Euler sums | 9 |

For a scalar term the projective integrand is $\prod_e t_e^{\alpha_e-1}/U^q$, with positive integers $\alpha_e$ and $\sum_e\alpha_e=5q$. In the chart fixing a different resistance to one, integrate one edge using the first beta integral above. If $U=t_eU_1+U_0$, the two remaining graph polynomials are $U_1$ and $U_0$, the first and unit-momentum second Symanzik polynomials of the four-loop cut. Strict convergence on the original graph makes this a convergent rational parametric integral. Powers and numerator monomials change the pole orders, while its set of divisors is fixed. Brown's vertex-width-three theorem gives the ordinary multiple-zeta alphabet on the three indicated cores. Panzer's five-loop vacuum graph reduction gives the alternating alphabet as an upper bound in both other cases. The first beta integration introduces only rational constants. Each of the remaining $|E|-2$ hyperlogarithmic integrations raises weight by at most one. This gives the bounds in the table, including for arbitrary original-current order. The coefficients of the eleven fully integrated historical kernels remain open. [Brown, Theorem 118 and Corollary 122](https://arxiv.org/abs/0910.0114) · [Panzer, Theorem 1.2 and §§2, 4](https://arxiv.org/abs/1305.2161) · [Even dimensions and integer indices, Theorem 2.4.2](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf)

Run from the repository root with NetworkX, SymPy and python-flint.

~~~sh
python3 explore/circuit-general/fiveloop/two-resistances/marginal.py 68 0 1
python3 explore/circuit-general/fiveloop/two-resistances/verify.py
~~~
