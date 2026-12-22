# Overlapping four-axis IBP sign certificates down to raw width 1/10

For the same fixed-source, fixed-other-width protected edge (6,7), successive local repairs certify strict negativity of the full signed \(A_7(\theta)\) on
\[
[57/100,17/25],\quad[2/5,3/5],\quad[1/4,43/100],
\quad[1/10,7/25].
\]
Together with the [overlapping previous patch](../protected_A7_signed_IBP_theta065_075/README.md) this gives **\(A_7(\theta)<0\) throughout \([1/10,32/25]\)**. The other certified sign windows, including at zero and at high widths, are still separate.

Every patch uses the same representation and four total-derivative identities as the preceding proof. Its two integer coefficient arrays, flattened in \(j,k,i\) order, are combined into \(Q_j\) using the first and second weights in the table. In each case add \(\sum_j \partial_j[Q_j/(2s a^{3/2}d^7)]\) to the original signed density before the physical negative prefactor. The checker reconstructs the corrected numerator over \(4s a^{5/2}d^8\).

| Patch | First weight | Second weight | \(s\) |
|:---|:---|:---|---:|
| [57/100, 17/25](057_068/) | \(68-100\theta\) | \(100\theta-57\) | \(275\cdot10^6\) |
| [2/5, 3/5](040_060/) | \(3-5\theta\) | \(5\theta-2\) | \(5\cdot10^6\) |
| [1/4, 43/100](025_043/) | \(43-100\theta\) | \(100\theta-25\) | \(225\cdot10^6\) |
| [1/10, 7/25](010_028/) | \(28-100\theta\) | \(100\theta-10\) | \(450\cdot10^6\) |

The independent replay authenticated the affine data and certificate coefficient files and passed exact positivity of every determinant coefficient at the endpoints. Each patch passed all \(10\times9^4\) strict integer Bernstein signs for the corrected numerator. The [boundary and absolute-integrability proof](../protected_A7_signed_IBP_theta075_125/README.md) applies on each full interval; in particular, all four added derivatives integrate to zero. These are not quadrature tests or pointwise assertions about the original density.

For each patch, run its checker without Python optimization: `python3 check.py AFFINE_JSON LAYER_MANIFEST_JSON coefficients.json < U_LAYER_STREAM`. Use the same authenticated, recomputable inputs as for the preceding proof. Raw coefficient layers are not included.
