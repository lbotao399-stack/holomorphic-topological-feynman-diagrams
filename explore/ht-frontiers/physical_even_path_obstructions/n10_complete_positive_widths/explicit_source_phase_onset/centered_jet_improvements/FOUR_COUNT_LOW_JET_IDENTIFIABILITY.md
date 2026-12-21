# Pure low-jet identifiability after the certified r=4 count and r=3 c5 repair

Use t=1/r and P_t(s)=10^28 r^(−7)Q(r,rs,0), with c_k(t)=[s^k]P_t and deg c_k≤7−k from the all-even signed old-master formula. The raw Q derivative corresponds to the algebraic y=0 pure source; it is not a change of source inside one graph integration. The exact common orientation is Q=−F. In the r=1 archived raw-source box multiply by 10^28(5/2)_7 to match; the source/1000 conversion was already performed. Use the repaired r=3 high scalar c5 interval, not the superseded one. The script checks the independently frozen high Hermite compatibility at all subsequent available counts in channels 3…7, including the two independent k6/k7 structures. These tests are interval compatibility, not numerical equality and not a primary proof of coefficientwise identities.

## Exact information and its residual ambiguity

Suppose for identifiability we know the exact leading and linear jets A_k,S_k, the exact pure polynomials at r=1,2,3,4, and even the entire exact fixed-source Newton polynomial on raw ξ=1000,y=1. For each k≥2 these six pure constraints determine c_k: any difference of degree at most five with a double zero at 0 and zeros at 1,1/2,1/3,1/4 is zero. Define D₄(t)=t²∏_(j=1)^4(1−jt), M₁(t)=1+1000t. The only still possible c1 variation is λD₄ (degree six); possible c0 difference must be D₄ times an affine polynomial (degree seven). Since only those two channels can vary, invariance of the exact Newton line is precisely δc0+M₁δc1=0, and the remaining ambiguity is exactly
  δP_t(s)=λD₄(t)(s−M₁(t)).
Conversely every such perturbation preserves the constraints just given, hence cannot be excluded by any number of extra evaluations on that fixed-source line. It sends T₁=[t²]c₁ to T₁+λ and T₀ to T₀−λ. Unlike the old three-count setting, specifying either T₀ **or** T₁ exactly now closes the ambiguity. Likewise one count at which linear-source c1 is separately known, beyond r=4, determines the missing λ. These are identifiability statements for real scalar coefficients, not assertions that every algebraic perturbation corresponds to a physical graph or is allowed by a tighter latent tensor relation.

One especially effective existing measurement is the fourth-count pure c2. Hermite interpolation gives the identity
  T₂=−c₂(1)/6 +16c₂(1/2)−(243/2)c₂(1/3)+(512/3)c₂(1/4)−65A₂−10S₂.
With the frozen rational receipts the exact directed result lies *strictly within* (49,57), replacing the loose previous ≈4.6·10^12 width scale for this individual contribution. Combined with the old T(1) second-jet aggregate, the already bounded T₃,T₄,T₅, and |T₀|≤1824703284, this gives |T₁|<1.83·10^9 in these units. It does not determine T₁ numerically or assert any revised phase onset.

## Error amplification and choice of the next datum

For k=1, set h(t)=(c1(t)−A1−tS1)/t². A fifth measurement at t=1/R perturbs the interpolated T₁=h(0), at fixed other exact inputs, by the measurement error multiplied by
  G_R = R² / ∏_(j=1)^4 (1−j/R) = R⁶ / ∏_(j=1)^4(R−j).
At R=5 the factor is 15625/24; at R=8 it is 32768/105. This is the minimum over integer R≥5: exact enumeration through 12 suffices because the logarithmic derivative is 6/R−Σ_(j=1)^4 1/(R−j)≥6/R−4/(R−4)≥0 for R≥12 (strict except the loose comparison at the endpoint). This only ranks counts at equal input uncertainty; computational expense and directed error can depend strongly on R.

For example at R=8 the full coefficients of errors from the five c1 evaluations (r=1,2,3,4,8) are 1/42,−16/3,729/10,−512/3,32768/105; errors in A₁ and S₁ have weights −209 and −18. If using separate interval enclosures add the absolute weight times each radius; if a genuinely joint certified signed contraction is available combine weights before taking any envelope. A direct T₁ contraction has unit sensitivity to its own error. The exact fixed-line null formula also gives the pointwise transfer λD₄(t)(s−M₁(t)): the low-source region is not protected by proximity to the fixed line at scaled mean about one.

Use four_count_jet_audit.py with the existing drift/refinement, four pure boxes, and corrected r3 high receipt. The same exact common denominator proof already established the degree caps; this replay tests interval compatibility under them and extracts a real directed T₂ interval, but it does not turn unrelated rounded centers or independent error radii into coefficientwise constraints. No new old-geometry or Gaussian grid is needed.


Cold exact replay on all four matched boxes, including the corrected fourteen-loop box, passed the five high-channel compatibility checks and the strict (49,57) directed enclosure. The exact theorem is an identifiability statement; the last low datum has not been evaluated by this proof.
