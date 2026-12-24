# A connected protected A7 sign band from zero to raw width 2

On the actual fixed-source, fixed-other-width ray of edge (6,7), **\(A_7(\theta)<0\) for every raw \(\theta\in[0,2]\)**. The additional exact patches \([0,1/20]\), \([1/25,3/25]\), and \([31/25,2]\) overlap the [existing lower interval chain](../protected_A7_low_width_repair_chain/README.md) and the [central affine band](../protected_A7_signed_IBP_theta075_125/README.md). This closes the previous near-zero gap. It leaves the middle interval \((2,130)\) between this proof and the separately proved [all-width upper sign band](../INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_130.md).

Use the same two integer arrays per patch, four active directions, and four primitive contributions \(Q_j/(2s a^{3/2}d^7)\) as in the previous proof. The determinant endpoint gates and vanishing primitive boundary identities remain uniform on each closed patch.

| Patch | First weight | Second weight | \(s\) |
|:---|:---|:---|---:|
| [0, 1/20](000_005/) | \(1-20\theta\) | \(20\theta\) | \(5\cdot 10^6\) |
| [1/25, 3/25](004_012/) | \(3-25\theta\) | \(25\theta-1\) | \(50\cdot 10^6\) |
| [31/25, 2](124_200/) | \(50-25\theta\) | \(25\theta-31\) | \(475\cdot 10^6\) |

Independent exact replay passed all \(65,610\) signs separately per patch and checked positivity of each determinant coefficient at the two endpoints. No new signed grid, numerical integration, or physical pointwise sign of the original integrand is used. For each patch: `python3 check.py AFFINE_JSON LAYER_MANIFEST_JSON coefficients.json < U_LAYER_STREAM`. Use the identical authenticated, recomputable layers and affine data as in the previous proof. Raw layers are not included.
