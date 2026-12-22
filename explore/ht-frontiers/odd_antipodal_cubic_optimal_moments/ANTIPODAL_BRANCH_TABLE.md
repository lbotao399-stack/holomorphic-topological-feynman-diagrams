# Unified antipodal leading-branch table and independent even recurrence replay

Scope: signed one-moving-height tree, exactly two direct arms, the remainder subdivided, exposed antipodal ±i, all other unmoved pins strictly in the open right semicircle. Here d is the exposed direct count. The table concerns σ=−1 on the continuation sheet, with ε=1+σ; constant ordered chord and vertex factors are stripped from coefficient signs. At odd N multiply by ℓ (locally nonzero) and undo the locally nonzero auxiliary √σ. At even N the physical Hℓ^(3/2) shifts the stripped power by +1/2.

| Parity and orientation | First nonzero leading singularity in the physical channel |
| --- | --- |
| N=2k≥4, any d | Nonzero power ε^(3/4−(k+d)/2), without logarithms. Exact signed stripped coefficient is given in [the all-even formula](EVEN_ALL_TERMINALS.md). |
| N=2k+1≥5; k odd, d=0 | Mandatory pole ε^((1−k)/2) from the zeroth radial row. |
| N=2k+1≥5; k odd, d=2 | Mandatory pole ε^(−(k+1)/2) from the zeroth radial row. |
| N=2k+1≥5; k even, d=1 | Mandatory pole ε^(−k/2) from the zeroth radial row. |
| N=2k+1≥5; k even, d=0 | Mandatory pole ε^(1−k/2) from the first odd radial row, except k=2 where that row is a mandatory leading log. |
| N=2k+1≥5; k even, d=2 | Mandatory pole ε^(−k/2) from the first odd radial row. |
| N=2k+1≥5; k odd, d=1 | Let n be the first nonzero odd radial moment index through k. If n<k, a pole ε^((n−k)/2). If n=k, a leading log. If no such n exists, the cut is bounded to this order (not necessarily analytic). |

Indeed for odd N the exponent parameter is β=(k+2−d)/2 and resonance index J=k+d−1. If β is half-integral nonintegral the zeroth row gives exponent β−k−1/2 with nonzero Pochhammer. If β is integral, the analytic-density divergent half-powers cancel; the first nonzero odd jet n≤J remains. For d=0,2 the equal exposed shapes force strictly nonzero κ₁=(1−d)E[√v]E[U]. This directly gives the table. For odd k,d=1 the listed finite vanishing conditions are exact and make no existence claim beyond separately verified N7 and N11 examples.

## Independent small-k even replay

Set a=1−e and denote by L[k,n] the coefficient of K(e) in ∫₀¹ (a z²)^n(1−a z²)^−k dz. The value for n=0 and k>1 follows by integrating the derivative of z/(1−a z²)^(k−1); the boundary term is rational, so L[k,0]=(2k−3)L[k−1,0]/(2k−2). For n>0, write a z²=1−(1−a z²) to get L[k,n]=L[k,n−1]−L[k−1,n−1]. Initialize L[1,0]=1 and L[0,n]=0. Expand each signed numerator exactly at e=1 and take its individual highest degree coefficient. Compute the raw p sum directly using the rising-factorial gamma and radial beta ratios; separately evaluate the closed Vandermonde answer to assert equality. This independently tests the top-row residue formula and the sum for k=2,3,4,5,6,7 and all d. The output entries divide the normalized leading coefficient by B Γ(3/2) Beta(β,k+1/2−β).


Run `node check_even_branch_recurrence.cjs` to compare the original rational recurrence with the closed formula for the six tested terminal counts and all three orientations.
