# Actual physical double fold inside the refined Watson negative-phase window
Fix ε=η−1/6>0 small, hence η fixed along the one-parameter physical curve b=(1−δ)^−1, t=(1−ηδ)/(1+ηδ). Let δ_c be the exact physical D(0)=0 threshold, τ=(δ_c/ε)^(3/2), and parametrize δ=δ_c exp(Θτ). Use negative phase ξ=−S with S=(ε/δ)v^−2 and v>0. There is exactly one nearby actual physical double root on this Watson window, at
v_f=√(8η/9)+O(δ_c/ε²),
σ_f=v_f^−2=9/(8η)+O(δ_c/ε²),
Θ_f=(32√2/27)Γ(3/2) η^(3/2)+O(δ_c/ε²).
Thus log(δ_f/δ_c)=τΘ_f and ξ_f=−(ε/δ_f)σ_f. In the small fixed local phase neighborhood, two nearby simple real roots exist for Θ just below Θ_f, exactly one double at, and none just above. It is genuinely a finite physical double root for every sufficiently small ε. No global onset, full-axis census, or extrapolation beyond this Watson window.

## Sharper uniform mixed derivative comparison
Put a=η+1/2, C=Γ(3/2), and normalize the physical density gauge by
P_ε(Θ,v)=S e^−S G_phys(−S)/(√a δ²/√ε).
On each fixed compact box in Θ and positive v containing the limiting fold, we have
P_ε(Θ,v)=Θ/2−(4η/3) C v+(C/2)v³+O_{C³}(δ_c/ε²),
where C³ includes mixed Θ,v derivatives at fixed ε. Keeping η in the sqrt coefficient gives an exponentially smaller error than freezing it at 1/6.

For the density derivatives R=x^(1/2)D′, the previous pinned identity shows all fixed additional log-δ derivatives (η held fixed) of R″ are O(√δ) on x≤1/2: after factoring the visible δ from Z and den and δ^−1/2 from √L the remaining functions are analytic and bounded with x,δ derivatives there. The explicit jets give
d/(√a δ^(3/2))=−4η/3+O(δ),
e₁/(√a ε√δ)=1/3+O(δ/ε).
The same bounds hold for the errors with finitely many log-δ derivatives. Indeed Z_1=−192εδ+O(δ²) and the correction from Z_0 in e₁ is also O(δ²). The scalar change Θ→logδ has constant derivative τ, so these bounds preserve the claimed joint control. Derivatives in v act through log S with bounded coefficients on the positive v box; every fixed log-S derivative preserves Watson remainder order by exponential moments. Because Θ-derivatives of S act through −τ log-S derivatives, the remainder O(√δ S^−5/2) of the physical cutoff gives O(δ_c/ε²) in normalized mixed C³. The far cutoff tail and affine terms remain negligible to all fixed orders: the kernel has exp(−S/2) after normalization and its derivatives cost only powers of S, δ^−1, and the positive pinned gauge ratio. All jet and angular prefactors are algebraic/rational, and bounded-phase integrals permit log-δ differentiation under an integrable polynomial-in-δ bound.

For the D0 term use exact M=Q/δ² from the threshold proof, with
∂_{logδ} M=−48aε+O(δ log(1/δ)),
∂_{logδ}^j M=O(δ log(1/δ)) for each fixed j≥2
on the ratio band. To justify higher derivatives, set p=1−q and use (p∂_p)^j on the endpoint elliptic model ∫[√y√(y+p)]^−1=2 asinh(1/√p), y=1−x. Its first derivative is −1+O(p), higher derivatives O(p). The residual has every positive-order log-p derivative O(p log(1/p)): on y≤1/2 the x weight differs from 1 by O(y), replacing y+p−py by y+p costs relative O(p), and differentiated model weights are bounded by the model times O(p/(y+p)). On y≥1/2 the integral is O(p) after positive-order differentiation (the x^−1/2 endpoint remains integrable). For I_left, each positive-order log-p derivative is O(p log) by the extra y in its weight. These pointwise estimates are stable at any fixed differentiation order since differentiated factors are finite polynomials in p x/(y+p x). The analytic p(δ) substitutions and endpoint polynomial prefactors give the M estimates.

Integrate the first M estimate from its exact zero δ_c, then multiply by D0's exact factor. Uniformly in Θ with mixed derivatives,
D0/(√a δ²/√ε)=Θ/2+O_{C³}(δ_c/ε²).
In fact the leading factor is (Θ/2)(δ_c/δ)^(3/2), whose difference from Θ/2 is O(τ), and the derivative-response error is O(δ_c log(1/δ_c)/ε)=O(δ_c/ε²), using log(1/δ_c)∼1/(6ε). Combining the D0 term, d and e₁ and cutoff error proves the comparison without estimating a spurious finite-δ error over a wider phase range.

## Actual transversality and drift
The comparison cubic has its double positive zero where v_*(η)=√(8η/9), Θ_*(η)=(32√2/27)C η^(3/2). Near this point its model derivatives are P_Θ=1/2 and P_vv=3 C v_*(η)>0. The uniform mixed error gives a strictly convex phase neighborhood, with unique local stationary point v_stat(Θ) by opposite phase derivative signs. Its stationary value increases strictly with Θ since its derivative is P_Θ>0. Opposite Θ face signs give the unique double root, and the nonzero Jacobian (determinant (1/2)·3C v_*) or the two one-variable mean value estimates give O(δ_c/ε²) displacement in both Θ and v. The extrema argument gives the local two/double/none orientation. Equivalently Θ_f expands as Θ_*(1/6)(1+6ε)^(3/2)+O(δ_c/ε²), while σ_f=(27/4)/(1+6ε)+O(δ_c/ε²), so both first algebraic drifts are explicitly retained. The smooth phase coordinate v is strictly monotone in ξ and the normalizer is nonzero; multiplicity is invariant between the proof coordinates and original physical phase.
