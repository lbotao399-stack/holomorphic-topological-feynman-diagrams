# Leading coefficient on the three paired rows of core 26

This is an additional check in the coordinates of [the original segments](2026-12-14-periods.md).
Take graph and word pairs $(100,0231),(101,0231),(112,0312)$, with
weights $-2,1,-1$. On the fifteen ordered edge totals substitute
$t_i=x^{100^{p_i}}$ for
$$
 p=(12,0,5,11,3,14,1,10,2,13,7,4,9,8,6).
$$
The [replay](2026-12-14-chain-leading.py) gives a nonzero first term
of the sum after multiplying by $U^{15/2}$. Its coefficient is
$-1/17280$ and the exponents before substitution are
$$
                 (0,4,4,0,5,0,4,0,5,0,4,3,0,0,1).
$$

Use the original oriented cycle matrix and take a constant current
solving the two incidence equations by the unit graph Laplacian.
For the linear correction to this current use
$-C^\top\operatorname{adj}(M)C\,\operatorname{diag}(t)/U$ on
the nineteen segments, with $t$ in this expression denoting
segment lengths. Because all cycle columns on one chain coincide,
$M$ depends only on totals. Its determinant and adjugate are
multiaffine in those totals by rank one of each summand. Thus their
coefficients are their values at indicators of six- and five-sets
respectively. We explicitly evaluate the singular adjugates by minors.

On each chain take adjacent differences of the segment columns,
retaining the last one. This triangular operation has determinant
one. The four difference columns have only the prescribed current
jumps in the first twelve rows, and their curvature entries vanish.
Omit the last segment of chain 14, keeping the factor $1/t_{14}$.
In every surviving partition of the other columns, four for each
current and six for curvature, multiply the two current minors,
the curvature minor and the permutation sign. Pair the six
curvature indices without signs, since their pair permutations
occur in both cycle and exterior factors. The product has eight
current numerators of degree six and three adjugate factors of
degree five. With the factor $-1/8$ this leaves $U^6$ in the
denominator, since $U^{15/2}$ cancels the original $U^{5/2}$ and
five of the eleven inverse powers. Insert one edge total per mark
from the Jacobian.

For each current linear in the four segment fractions, collect
all affine coefficients at a fixed power before retaining the
first nonzero power. Keep ties between pairings and partitions,
even when their coefficients sum to zero. Integrate the surviving
polynomials directly by simplex moments. The [receipt](2026-12-14-chain-leading.json)
records the exponent digits of the minimum possible term, its
summed coefficient, and the total and minimizing partition counts.
All three minimum costs are strictly below $100^8$ even before
dividing out the determinant powers and the last edge. No omitted
variable with $p_i\ge8$ can lower or tie them. There is no carry
in any numerator exponent since its total degree is 67. Graphs
100 and 112 have strictly larger minimum costs than 101. At 101
six of the 96 partitions reach the least cost and their sum is
nonzero.

~~~sh
python3 -B 2026-12-14-chain-leading.py | cmp - 2026-12-14-chain-leading.json
~~~
