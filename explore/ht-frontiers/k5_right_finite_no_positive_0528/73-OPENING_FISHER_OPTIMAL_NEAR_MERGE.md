# Opening-only Fisher-optimal design near merging K5 cutoff endpoints

Different goal from volume (D-optimality): estimate the true opening perturbation with both endpoint coordinates as nuisance. Assume independent homoscedastic additive absolute errors of variance sigma² and asymptotic allocation of N measurements. Fisher interpretation applies to Gaussian errors, and the same linear result is best-linear-unbiased variance under any independent homoscedastic errors.

Let x=(1−z)/delta=1−t∈[0,1], with x=1 at the lower endpoint, x=0 at the upper endpoint. From the joint physical near-merge scaling the leading nuisance columns are nonzero multiples of x^(3/2),x^(5/2). Subtract a multiple of the first endpoint nuisance from the opening column to remove its leading O(delta) term after factoring delta^(3/2) from all rows, as in the joint conditioning proof. Dividing by delta² leaves a nonzero coefficient times x^(7/2); nonzero follows from the proved physical determinant. Terms in the nuisance span do not affect efficient information. Thus apart from common physical factors (including the s² delta^7 opening information scale), the limiting dimensionless regression estimates the x² coefficient in weighted basis x^(3/2){1,x,x²}. No numerical finite physical neighborhood radius is asserted.

Construct E(x)=x^(3/2)(x²−A x−B) equioscillating +E*,−E*,+E* at x=r,R,1. The interior derivative roots give A=7(r+R)/5 and B=−7rR/3. With u=r/R, equality of their magnitudes gives u^(5/2)(7−3u)=3−7u, uniquely in (0,3/7) by increasing/decreasing sides. Equality with value at 1 gives
    1−(7/5)(1+u)R+(7/3)u R²=(2/15)R^(7/2)(3−7u).
The left is strictly decreasing for 0<R<1 (u<3/7), right strictly increasing and endpoint signs opposite. Two interior extrema exhaust the derivative roots, so E* is the global sup norm. No other monic weighted quadratic can do strictly better: its difference from E is weighted linear and cannot change signs twice between the alternating extrema.

Efficient opening information of any design is at most N E*²/sigma² in the dimensionless regression: projection onto nuisance fits minimizes mean squared residual, hence is bounded by testing residual E. Attain the bound by allocating proportions |c_i|/Σ|c_i| at x_i=r,R,1, where
    c_i=1/[x_i^(3/2) Π_{j≠i}(x_i−x_j)].
These coefficients are orthogonal to nuisance columns and give unit response to target, by quadratic Lagrange interpolation. Their signs match E; hence E is exactly the orthogonal projection residual for these allocations, and E* Σ|c_i|=1. The extrema exhaust the support where |E|=E*, and orthogonality fixes the allocations. A strictly exclusive design can approach x=1 from below; on the actual lower edge the lower-lobe first differential vanishes, as proved earlier.

Numerically in t=1−x coordinates the levels are 0, .21924929046, .71739064054, allocating about 16.619%,34.693%,48.687% respectively. E*=.02613997188 is a numerical description of the exact formula. Level brackets are rigid rational checks below. Monotonicity used in the R bracket: at the tested R>.6 the left-minus-right function is increasing in u (already −7R/5+7R²/3>0), so the corners shown suffice. This design differs from maximizing determinant jointly over all parameters.

Standalone exact rational guard, independent replay passed:

Run `python 74-check-opening-fisher-design.py` for the exact rational node brackets.
