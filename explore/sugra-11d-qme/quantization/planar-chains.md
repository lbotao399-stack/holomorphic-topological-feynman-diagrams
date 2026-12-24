# Relative Hamiltonian cohomology through weight 64

In the [planar convention](../further-twist/coherence/translations/area.md) a Hamiltonian of degree $j$ has weight $j-2$. Use cohomology of formal Hamiltonian vector fields relative to the quadratics $\mathfrak{sl}_2$. The new ranks give

| Weight | Degrees | Nonzero cohomology in those degrees |
|---:|---:|---|
| 26 | All | None |
| 28 | All | Degree 11, dimension one |
| 30 | All | Degree 12, dimension one |
| 32, 34, 36, 40, 44, 48, 52, 56, 60, 64 | Through 8 | None |

These results apply to the [ninth](origin/nine-pencil.md) and [tenth](origin/ten-pencil.md) obstruction groups. In particular the class at 28 must be included at order ten. At $T=15$ the [absolute puncture](origin/frame.md) has one class in each of the degrees $12-15+\{0,7,9,16\}=\{-3,4,6,13\}$ and no others.

For every positive weight, the [collinear argument](planar-six.md) removes all degrees through six without a rank calculation. At [degree seven](origin/plane-seven.md) exactly one class survives, at weight eight. The [degree-eight calculation](origin/plane-eight.md) gives vanishing at every positive weight, including the weights outside the table. The [cubic test](planar-soft.md) gives a uniform criterion for injectivity of the lowest Taylor coefficient in one momentum.

## Keeping both translations

At fixed weight $r$ filter by the number $h$ of positive inputs, namely Hamiltonians of degree at least three. On cochains the preserving part is the Koszul differential of the two components of total momentum. In one positive slot the polynomial module is the third power of the ideal of the origin in its two momentum coordinates. Indeed differentiation of a Hamiltonian by a translation becomes multiplication by the corresponding linear form on symbols. The cubic-to-quadratic bracket vanishes in the relative quotient, as required by the cutoff.

For $h\ge2$ both components form a regular sequence on the tensor product in independent momentum blocks. At the origin one coordinate per block forms a regular sequence by torsion freeness and the tensor product over the ground field. Hence the depth there is at least $h$. Elsewhere on total momentum zero one nonzero block is locally free and its two coordinates can be replaced by total momentum. This gives depth at least two along the ideal. The Koszul complex is therefore exact below the top cochain row. Taking the alternating part and linear invariants is exact. For zero or one positive slot there are no invariants at the weights in the table.

Only the row of two translations remains. The next differential is the bracket on the positive inputs. No further differential can connect two terms on this row. Equivalently on chains take the kernel of the map from two translations to one, followed by the positive bracket boundary on that kernel. This is a subcomplex since the full relative boundary squares to zero.

Write $a_n,b_n,c_n$ for the [character dimensions](../further-twist/coherence/translations/verify.py) in degree $n$ with at most zero, one and two translations respectively. The two-translation space and its translation kernel have dimensions
$$
        C_n=c_n-b_n,\qquad M_n=C_n-(b_{n-1}-a_{n-1})+a_{n-2}.
$$
In the next table entries start at $n=5$. All earlier $M_n$ vanish. The last row for each weight is a lower bound on the outgoing **cochain** rank on the integrated row, that is, the boundary rank from degree $n+1$.

| Weight | Quantity | Values |
|---:|---|---|
| 26 | $M_n$ | 1, 7, 76, 476, 1417, 2295, 2207, 1282, 415, 57, 1 |
| | Rank | 1, 6, 70, 406, 1011, 1284, 923, 359, 56, 1, 0 |
| 28 | $M_n$ | 0, 8, 116, 670, 2192, 4293, 4984, 3374, 1311, 288, 31 |
| | Rank | 0, 8, 108, 562, 1630, 2663, 2320, 1054, 257, 31, 0 |
| 30 | $M_n$ | 1, 8, 123, 940, 3538, 7593, 10008, 8229, 4073, 1107, 140, 8, 1 |
| | Rank | 1, 7, 116, 824, 2714, 4879, 5129, 3099, 974, 133, 7, 1, 0 |
| 32 | $M_n$ | 0, 10, 175, 1260 |
| | Rank | 0, 10, 165, 1095 |
| 34 | $M_n$ | 1, 10, 183, 1704 |
| | Rank | 1, 9, 174, 1530 |
| 36 | $M_n$ | 0, 12, 252, 2218 |
| | Rank | 0, 12, 240, 1978 |
| 40 | $M_n$ | 0, 14, 348, 3686 |
| | Rank | 0, 14, 334, 3352 |
| 44 | $M_n$ | 0, 17, 472, 5853 |
| | Rank | 0, 17, 455, 5398 |
| 48 | $M_n$ | 0, 19, 626, 8971 |
| | Rank | 0, 19, 607, 8364 |
| 52 | $M_n$ | 0, 22, 808, 13315 |
| | Rank | 0, 22, 786, 12529 |
| 56 | $M_n$ | 0, 25, 1033, 19235 |
| | Rank | 0, 25, 1008, 18227 |
| 60 | $M_n$ | 0, 28, 1300, 27173 |
| | Rank | 0, 28, 1272, 25901 |
| 64 | $M_n$ | 0, 31, 1609, 37601 |
| | Rank | 0, 31, 1578, 36023 |

Consecutive lower bounds exhaust the middle dimension except for
$$
                4984-2663-2320=1,\qquad 8229-5129-3099=1 .
$$
At weights 28 and 30 the alternating sums are $-1$ and $1$, respectively, forcing equality in both cases. In particular all indicated vanishings hold in characteristic zero.

## Conserving waves

For $3\le h=n-2\le6$ use [determinant symbols](planar-waves.cpp). After removing the two translations the weight is $r+2$. Alternate a product of $r/2+h+1$ planar momentum determinants in which each momentum occurs at least three times. The degree is $r+2+2h$ and the symbol is invariant. On $h+1$ conserving momenta take each pair $i<j$ in zero-based order. Put the sum $p_i+p_j$ first, followed by the unused momenta in their original order, and multiply by
$$
                         (-1)^{i+j}\det(p_i,p_j).
$$
Sum over the pairs. This computes the positive bracket after conservation. Indeed a constant Hamiltonian has zero bracket. Inserting a linear Hamiltonian acts by the total momentum of the other slots, paired by the determinant with the momentum of the chosen slot, hence zero. A quadratic acts by a traceless linear field, annihilating the invariant symbol. Subtractions in two different slots give zero since the bracket of two terms of degree at most two is still of degree at most two. Total derivative terms vanish on all conserving evaluations.

The preliminary evaluations on $h$ waves only select columns. The ranks are taken on the **fused** outputs at prime $31$ through weight $36$ and $61$ at weights $40,44,48,52,56,60,64$. For the latter samples omit zero momenta and repetitions before fusion. Lift the first $h$ momenta to integers and take minus their sum for the last. Every modular minor of the evaluated symbols is then the reduction of an integral minor. Neither generation of all symbols nor injectivity of evaluation is required. The exponent tables use $3$ of order $30$ and $2$ of order $60$, respectively, with $255$ for zero. The vector instructions add exponents modulo the respective order with zero absorbing. Each permutation sum is bounded by $720\cdot60=43200<2^{16}$ and summing at most $21$ fusions fits a signed 32-bit integer. With padding the two column spaces use fewer than $40100$ rows. The largest possible accumulated entry during elimination is bounded by $21\cdot720\cdot60+40100\cdot60^2=145267200<2^{31}$.

## The higher boundaries

In [the relative evaluator](planar-chains.cpp), keep just source columns with both translations. Test their full boundary on one- and two-translation targets. Projection onto the one-translation target has rational rank $C_n-M_n$. Thus a full rank lower bound $R_n$ at prime $251$ gives the integrated boundary rank at least
$$
                         R_n-C_n+M_n .
$$
This is the dimension formula for the kernel of a projection restricted to the image. The [invariant functional argument](../further-twist/coherence/translations/area.md#rank-certificates) gives the rational lower bound $R_n$ without a modular upper bound. For instance at weight 28 the ranks at $n=11,12$ give
$$
 33665-35986+4984=2663,\qquad 17403-18457+3374=2320 .
$$
For weight 30 the adjacent ranks at $n=12,13$ give
$$
 48234-51334+8229=5129,\qquad 18220-19194+4073=3099 .
$$

The elimination uses centered residues from $-125$ through $125$. Each panel normalizes up to 192 independent rows, checks the identity on the pivot positions and subtracts the corresponding multiples of the pivot rows from every later row. Only the remaining columns need to be stored. Each update, including the initial entry, is bounded in absolute sum by $193\cdot125^2<2^{22}$. Thus ordinary binary32 matrix products and additions on these integers are exact, in any summation order. With nearest rounding, the reciprocal and multiplication errors in dividing by $251$ are bounded together by
$$
     \frac{193\cdot125^2}{251}(2^{-23}+2^{-48})<\frac1{502}.
$$
An integer divided by $251$ is at least $1/502$ from a half-integer. Rounding and subtracting the multiple of $251$ therefore gives the exact centered residue. Use a single-precision BLAS implementing these products, with reduced-precision acceleration disabled. The input accumulator before centering is at most $\binom{18}{2}250^2$.

Run `python3 -IB planar-chains.py | cmp - planar-chains.log` for the [replay](planar-chains.py) with a C++20 compiler and Accelerate on macOS or CBLAS on Linux. It regenerates the [ranks](planar-chains.log), dimensions and Euler checks. The [earlier direct computation](eight-frame.md) independently checks three of the weight-26 degrees.

Run `python3 -IB planar-chains.py --higher | cmp - planar-higher.log` at [weights 34 and 36](planar-higher.log), and `python3 -IB planar-chains.py --large | cmp - planar-large.log` at [weights 40, 44 and 48](planar-large.log). On the [nonresonant open](origin/generic-fourteen.md) these give the final scalar tests at orders eleven through fourteen.

Run `python3 -IB planar-chains.py --later | cmp - planar-later.log` for [weights 52, 56 and 60](planar-later.log). At orders fifteen through seventeen the [normal calculation](origin/generic-seventeen.md) leaves index one with the corresponding weight and degree at most eight. Thus the nonresonant restriction vanishes there as well.

Run `python3 -IB planar-chains.py --eighteen | cmp - planar-eighteen.log` for [weight 64](planar-eighteen.log). At degree eight the three character terms give $3053557-5481743+2465787=37601$. The bracket ranks give $1578+36023=37601$. This eliminates the [scalar component at order eighteen](origin/generic-eighteen.md) on the same open.
