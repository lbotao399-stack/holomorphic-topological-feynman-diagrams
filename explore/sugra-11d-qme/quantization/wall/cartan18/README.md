# The degree-eighteen traces of the five initial colours

Use the [adjoint trace and the two-row pairings](../pairs18/) and the [first tetrahedron](../tetra18/). On restricting to skew matrices of size sixteen, average over reflection. We determine the part of **total cyclic degree eighteen**, up to a nonzero scalar on each initial generator and a choice of lift through the [orthogonal relations](../kernel/). Substitution of Lie words then preserves the indicated cyclic degrees.

## Fixing the lift

Use the splitting of a cyclic trace by symmetrized products of Lie words. At eighteen letters, a cyclic degree below eighteen has a bracket and vanishes on commuting arguments. For three commuting Cartan arguments $X,Y,Z$ with eigenvalues in opposite pairs, a symmetrized trace with exponent triple $(i,j,k)$ of positive even total degree gives
$$
             2\sum_{\substack{r=1,\ldots,8\\ \text{Cartan axes}}}
                     X_r^iY_r^jZ_r^k .
$$
Products with at most eight factors are linearly independent. In a product with $s$ factors take the part supported on $s$ distinct axes. Its exponent multiset identifies the product, and its monomial coefficient is $2^s$ times the product of factorials of the multiplicities of identical exponent triples. Descending in $s$ proves independence, also modulo $1009$. The orbit sums for signed permutations of the axes are indexed by precisely these multisets. Thus the products span every reflection-even restriction.

A possible ninth factor would require nine metrics. Their symmetric product has only even-row types, so it does not occur for $(15,3),(13,5),(11,5,2)$. For the two binary shapes $(18),(12,6)$, take two skew forms $A,B$ that are linear combinations of $X,Y$. Contract their ninth exterior powers by the orthogonal metric. The contraction vanishes in dimension sixteen. In its formal expansion the nine-trace term is a nonzero multiple of $\operatorname{tr}(AB)^9$. Indeed all complete double-pair matches give it with the same sign, and every other matching joins at least two pairs. Each term has total length eighteen. Every binary quadratic factors over the complex numbers, so as the two linear combinations vary, $\operatorname{tr}(AB)$ gives every linear combination of the three metrics. Taking ninth powers spans their full ninth symmetric power. We may therefore eliminate the nine-metric part by genuine trace identities before using the independent products above. Equivalently, this elimination is a triangular linear operation on the binary coefficients over the rationals. Projection to the required type commutes with the remaining trace-count bound.

It follows that the table is obtained from an actual formal lift. The uniqueness here is only at the highest cyclic degree after this choice. The coefficients at lower degrees do not follow from commuting arguments.

## Calculation

The [root evaluation](roots.cpp) uses doubled roots for the linear entries and divides their dot products by four for the root pairings. For the symmetric trace take the sum of eighteenth powers. For the binary pairings take $j=3,5,6$ in the [root sum](../pairs18/). For the tetrahedron use all $362880$ ordered triples with pairwise inner product one, omitting the common $1/4$. Average with the value at the reflected eighth axis. The only changes of scale are common to a whole generator and invertible modulo $1009$.

The [interpolation](table.py) solves the square system at each weight, checks twelve further evaluations and checks both raising operators $X\cdot\partial_Y$ and $Y\cdot\partial_Z$ on **all** coefficients. Invertibility over the prime field and the spanning argument identify the reduction of the rational solution. The extra samples are consistency checks. The last column omits signatures with a metric block.

| Initial type | Basis size | Nonzero coefficients modulo 1009 | Without a metric |
|---|---:|---:|---:|
| $(18)$ | 29 | 29 | 8 |
| $(15,3)$ | 220 | 213 | 38 |
| $(13,5)$ | 438 | 420 | 63 |
| $(12,6)$ | 556 | 541 | 79 |
| $(11,5,2)$ | 2863 | 2478 | 250 |

In the [table](high.txt) each row gives the initial shape, sorted trace lengths and one exponent triple for each trace, in base 36, followed by the decimal coefficient modulo $1009$. Thus the row beginning **b52 864 521 501 130** uses blocks of lengths eight, six and four with exponent triples $(5,2,1),(5,0,1),(1,3,0)$.

Run `bash replay.sh | cmp - high.txt` with Python 3, NumPy, python-flint and a C++17 compiler.

## Mixed tetrahedron at degree sixteen

For the [sixteen-slot tetrahedron](../seventeen/mixed.md#the-polynomial) take the fourth power of the same determinant times the first root evaluated twice on $X$ and each other root once on $X$. The total length is sixteen, so the trace products have at most eight blocks and no lift choice enters at this degree. With the same doubled roots and suppressed common factor, the [mixed table](mixed.txt) has 1849 nonzero coefficients out of 2481 before discarding metrics. The remaining signatures and counts are
$$
           (8,4,4):63,\qquad (6,6,4):63,\qquad (4,4,4,4):42 .
$$
The single coefficient on three pure blocks is $578$. For the coefficient of $t^2$ after $X\mapsto X+tY$, the blocks $(6,0,0),(2,4,0),(0,0,4)$ give $725$ on three disjoint supports. No other blocks of that length give three pure supports in this coefficient. Including the trace factor two on each gives
$$
          8\cdot578=588,\qquad 8\cdot725=755\quad\bmod 1009 ,
$$
in agreement with the [first](../old18/README.md#the-tetrahedron-coefficient) and [second](../bracket18/README.md#the-second-tetrahedron-signature) disjoint-support calculations.

Run **bash replay.sh --mixed | cmp - mixed.txt** for all three signatures with their relative coefficients.

## Two initial colours at degree fourteen

For the symmetric adjoint trace use the fourteenth power of each doubled root. For the [octic pairing](../../../../type-i/exceptional/pair104.md) take the [two-root formula](../pairs18/) with both initial trace lengths eight and four skew pairs. In terms of roots $\alpha,\beta$, with doubled evaluations $x_\alpha=2\alpha(X)$ and $y_\alpha=2\alpha(Y)$, its summand is
$$
       (\alpha,\beta)(x_\alpha y_\beta-y_\alpha x_\beta)^4
                              x_\alpha^3 x_\beta^3 .
$$
This has the required two-row weight by the four alternating pairs. The [fourteen-letter table](fourteen.txt) keeps the same averaging and trace convention as above. The symmetric trace has 15 nonzero entries in a basis of size 15 and the octic pairing has 112 in a basis of size 117. After discarding metrics the respective counts are four and nineteen. The coefficient of the pure fourteenth trace is $458$ and that of the pure ten and four blocks on the highest two-row input is $339$ modulo $1009$.

Run **bash replay.sh --fourteen | cmp - fourteen.txt** to check both sets.
