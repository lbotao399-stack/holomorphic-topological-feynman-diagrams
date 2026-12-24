# Explicit four-width stability radius (raw width units)

The archived four zero-reference-current held edges (1,9),(4,7),(6,7),(8,9) each have raw width 1000. Holding every other exterior width fixed and using the same numerical source at each (ξ,g0), let their new widths satisfy
  max_j |θ_j−1000| ≤ 10^(−880).
Then the actual all-count, all-positive-gauge 0/1/2 phase with simple positive-source roots and two transverse entries persists. This deliberately conservative radius is in original Schwinger-width units, not source units; it involves no resetting of the gauge width, no common scaling, and no source recalibration. It is not the largest robust radius.

Use the [exterior-coefficient stability proof](../ht-even-return-physical-exterior-stability/README.md) with tolerance 10^(−6). Its finite interpolation at (r,ξ)∈{1,…,8}² in the stripped Q normalization transfers the sample maximum error to all normalized coefficient errors with factor at most 10^28·1793². Thus it is enough to bound the derivative of the 64 finite, already-defined sample integrals. No new evaluation of any of them is needed.

## Unit lower bound throughout the active orthant

In the parent exact raw incidence, the four active old columns plus the return form a rank-five independent list, and the complementary fixed columns span the full eight-dimensional old space. Their integer entries have absolute value ≤1. All held widths are ≥1 on the full θ box [999,1001]^4 (the other held weights are unchanged and take values 1 or 1000). Write active raw x_1,…,x_4 and return b, and D=det A_b. Expand D by Cauchy–Binet. For every subset of the five varying columns, extend that independent subset to an eight-column basis with held columns only. Its contribution to the monomial of that subset is at least 1, since its nonzero integer determinant has square ≥1 and the held widths are ≥1. Distinct subsets have distinct varying-width monomials; all additional terms are nonnegative. Consequently
   D ≥ (1+b) Π_i(1+x_i)
exactly, on the full positive orthant independently of θ.

The raw matrix entries have polynomial ℓ1 norm (in x_i,b) bounded by L=12·1001+5=12017. This uses only the fixed count of complementary columns, their weight caps, and each varying coefficient at most 1. For the determinant a or D, Leibniz gives ℓ1 bound 8! L^8; for any contracted adjugate including d=C_e^T adj(A0) C_e the bound is 64·7! L^7. These majorants are sums of absolute Leibniz terms before applying cancellations. A single raw held θ derivative of one such sum costs at most the factor 8/999<1: each expanded monomial in held widths has exponent ≤8 and the varied width is ≥999. Thus the same bounds hold for the ℓ1 norms of all four differentiated determinants/cofactors.

## Termwise sample derivative without signed D^5

Use the exact b,x chart of the published compensated slot and complete Beta reduction. Integrate the auxiliary g,u,q coordinates, leaving b and the four old active widths; in the stripped sample at algebraic y=0 the unit cube density has mass one, and Λ=ξ is constant in {1,…,8}. This is the continuous pure-source extension after removing the common nonzero g0 factor, not a different physical integration at changing ξ. The signed raw formula for Q is precisely this oriented old minor/Hafnian coefficient integrated against D^(−3/2)b^(−r), times Q_r/[(-1)^r(2r−1)!!] and the fixed stripped global convention, where Q_r=Π_(j=0)^6(r+3/2+j). In absolute estimates Q_r<16^7 and dropping the factorial denominator only enlarges the estimate. No Λ or width-dependent phase factor is stripped. All fixed radical/measure conventions have already been stripped in the raw evaluator; the final numerical majorant nevertheless carries an extra factor 10^20, more than enough even to leave explicit fixed sqrt(1000) and four factor-1000 raw coordinate rescalings outside.

For the enlarged absolute estimate there is no need to divide the signed numerator by D^5. Split the at most eight old currents into baseline and correction; let k be the number of the current factors containing an inverse. There are h=r+4 marked pairs and h+k≤20. With a common D denominator for each factor, the only possible polynomial numerators are constant multiples of a,d, a contracted adjugate, the same multiplied by b, or Λa+d and (1−bΛ) times a contracted adjugate. The held cut baseline has absolute size ≤1 in this fixed-source chart, and derivative zero in the selected four directions. Thus every numerator and its differentiated ℓ1 norm is bounded by
   M=10 max(8! L^8, 64·7! L^7).
Scalar width-independent signs and factors do not increase this bound.

For each physical term before summing cancellations, every old active slot contributes an own-width-independent inverse numerator (a marked pair entry or a current correction, since its cut current is zero), giving degree ≤h+k−1 separately in each x_i. The return has a b-independent numerator in its unique slot. Each marked matching supplies b^r: each new-new pair and each ordinary old-new pair contributes b, with at most one exception for a return-new pair; in that case the odd number of other new slots forces another ordinary old-new pair. The original b^(−r) therefore removes a genuine factor. The b-degree after removal is ≤h+k−1−r. These support constraints are algebraic in θ and do not change when differentiating one held width. Consequently each term with numerator p has an absolute envelope
   ||p||_1 Π_i(1+x_i)^(-5/2) (1+b)^(-r−5/2).
Here determinant exponent is ν=h+k+3/2, so the exponents follow simply by subtracting ν. The same polynomial degree ledger controls the derivative of p. Differentiating D^(−ν) contributes factor ν|∂ log D|≤43/2, since ∂ log D=C_j^T A_b^(-1) C_j≤1/θ_j follows from applying a rank-one update last to the jth held positive column. The Leibniz derivative of at most 20 numerator factors contributes at most 20 M^20, yielding overall factor ≤42 M^20 in the above envelope. Each one-variable envelope integral has mass ≤1. Dominated differentiation is therefore justified on the entire local box, including the simultaneous tail of all active widths, without any conditional cancellation.

There are ≤2^16 old mark subsets, ≤2^8 current expansions, ≤24! matchings, and two old signed 8×8 minors each bounded in magnitude by 8!. The added coordinate determinant is ±1 (the obligatory new marked and new current slots project to signed coordinate columns). Thus the scalar majorant for each partial derivative of every normalized sample is
   H = 42 M^20 · 2^24 · 24! · (8!)² ·16^7 ·10^20 < 10^836.
This deliberately suppresses all sign cancellations. It is valid uniformly on [999,1001]^4 and only for the finite sample indices needed, not as a bound over all r. Raw variable convention can equivalently be checked at the pinned signed evaluator; the exact graph weights and rank are replayed without running the evaluator.

## Transfer to all r

Joining the original widths to any point in the stated closed box by a straight segment gives max sample difference ≤4 H·10^(−880). The finite interpolation and normalization transfer any such perturbation to a normalized pointwise source-coefficient error bounded by
   10^28·1793²·4H·10^(−880) < 10^(−6).
The verified uniform coefficient theorem applies. Hence the phase holds at every positive integer r, without estimating any individual integral at large r. The claim about count-threshold monotonicity in a qualitative exterior neighborhood is separate; this specified numeric radius is certified for the full 0/1/2 phase and within-count branch properties, not separately for monotonicity across r.

## Compact independent rank and arithmetic replay

Run python3 replay.py incidence.json. The included literal incidence and fixture weights were independently extracted from the pinned archived evaluator (SHA-256 f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761) without executing it. The replay verifies the two ranks, the exact four varying held widths, all numerical budget inequalities, and the interpolation transfer. It performs no quadrature or new source calculation.
