# Actual N4 tune with first physical ε^3/2: directed sign certificate

This certificate resolves the remaining N4 question of whether A₁ is nonzero at a first-half-power zero. Use the original signed, ordered direct-direct symmetric triangle e^(±iθ), subdivided rear −1, and c=cos θ. All pins are distinct and nonantipodal on the bracket c∈[899/1000,905/1000], and the origin is strictly inside. The exact N4 normalized analytic coefficients are A₀=Γ(3/2)(9J₅−J₃)/4 and A₁=Γ(3/2)(−75J₇+66J₅−3J₃)/8, with J_(2R)=FP∫W T^−R, as in the earlier original-kernel notes. We divide every J by its fixed positive group factor B_E(3/2,3/2)=π/8 when certifying signs.

## Convergent finite-part formula

Use d²=1−c², x=v−c and internal normalized semicircle variable y, so T=[x²+d²y²]/(1+v)². For R=s+1/2, s=1,2,3, write g(v)=v^−1/2(1+v)^(2s−5/2), extended by zero for v<0. Set a_(2j)=[x^(2j)]g(c+x), and
R_s(x)=[g(c+x)+g(c−x)]/2−Σ_(j=0)^(s−1) a_(2j)x^(2j), x>0.
Subtracting these polynomial terms globally makes the origin ordinary integrable and remains integrable at infinity. Their finite-part integrals over x are exact beta moments: for j≤s−1 the whole-line coefficient is B_E(j+1/2,s−j) E[(d|y|)^(2j−2s)] in the finite-part sense. All these semicircle moments vanish except j=s−1, where the moment is −2/d². The equality is by the absolutely-convergent common strip followed by analytic continuation, as in the N4 thin proof. Consequently the exact formula for the divided J is
J_(2s+1)/(π/8)=2∫₀∞ [R_s(x)/x^(2s)] H_s(d²/(x²+d²))/√(x²+d²) dx − 4 a_(2s−2)/[(2s−1)d²],
where H_s(z)=₂F₁(3/2−s,1/2;2;z). To derive this second kernel directly, in the semicircle y-integral set r=dy/√(x²+d²y²) and then r=(d/√(x²+d²))u; the resulting H_s integral is (4/π)∫₀¹ (1−zu²)^(s−3/2)√(1−u²)du. Thus no numerical finite-part subtraction is left in the quadrature.

## Directed integration details

All intervals use outward integer rounding at dyadic scale 2^96; square-root endpoints are enclosed with integer square roots. We split x into [0,c/2], [c/2,c], [c,∞). In the first segment set x=cu, integrate u on [0,1/2], and compute R_s(x)/x^(2s) from the normalized Taylor coefficients of g(c+cu). They are generated from the exact first-order equation of (1+u)^−1/2[1+c u/(1+c)]^(2s−5/2). On complex |u|=3/4 the normalized magnitude is <8 uniformly for the c bracket; the elementary Cauchy tail after 24 even remainder terms is bounded by (72/5)(4/3)^(2s)(2/3)^48 in that normalized series. Direct outward cell enclosures suffice for this inner segment.

For the middle segment substitute x=c(1−u²), u∈[0,1/√2], which cancels the integrable g(c−x) endpoint singularity. For the far segment substitute w=1/x∈[0,1/c]; after factoring the Jacobian the far g term has w² times a smooth product and the subtraction terms are positive powers of w. In both segments rescale the new variable to [0,1]. Midpoint quadrature adds the rigorous mean-cell error h² sup|f''/2|/12. The displayed second-jet interval code computes the enclosure for the sum of the two smooth integrands; its H_s derivative bounds follow directly by differentiating the above semicircle integral and using (1−zu²)≥1−z. Scalar H_s is increasing for s=1 and decreasing for s=2,3, so interval values are obtained by directed series at the appropriate endpoints.

We use 56 hypergeometric terms beyond the zeroth for z<3/5; coefficient magnitudes ≤1 and 3^57/(2·5^56)<10^−12 give the tail. Otherwise use 384 terms beyond zeroth, with tail ≤1/(3·384) for s=1 from coefficients [binom(2j,j)/4^j]²/(j+1) and the bound a_j²≤1/(3j+1). For s=2 the tail is negative and for s=3 positive; both absolute tails are <1/384², by the coefficient ratios −1/(2j−1) and 3/[(2j−1)(2j−3)] relative to s=1 at large j. These are directed enclosures, not estimates inferred from sampled convergence.

## Exact receipt and consequence

At the endpoint c=899/1000, the enclosed dyadic numerators for 9J₅−J₃ (with the positive π/8 removed) are [721742712233343013733032317,2438515227472530353711331760] over 2^96. At c=905/1000 they are [−3339162346832895341567087073,−1584881062685046953939770320]. The A₁ bracket was enclosed over all 60 closed c subboxes of width 10^−4. Their union enclosure for −75J₇+66J₅−3J₃ (same positive factor removed) has dyadic numerators [−2123430676932065409149007613848,−140571941742319979681868981234] over 2^96, strictly negative throughout. Existence of an actual A₀-zero follows by continuity, and every such zero in this bracket has A₁<0. Hence the first restored half-power is exactly ε^3/2 there. The source chord is nonzero. Neither uniqueness nor simplicity of the shape root is inferred.


Run `node check_n4_three_halves.cjs` for the exact 96-bit directed endpoint and all-60-subbox certificate. The normalization and thin variables agree with [the analytic symmetric path](N4_SQRT_ZERO_THIN_PATH.md).
