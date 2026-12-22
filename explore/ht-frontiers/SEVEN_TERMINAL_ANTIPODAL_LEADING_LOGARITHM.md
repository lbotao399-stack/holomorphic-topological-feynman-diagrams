# A physical N7 antipodal leading logarithm after divergent cancellations

Use the [one-moving-height seven-terminal signed tree](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md). The six unmoved pins are as follows: +i is a direct attachment and −i is subdivided. The four inactive pins are z(m)=(1+im)/√(1+m²) with slopes
m_d=−η/3 (direct), m_c=η (subdivided), m_+=1 and m_−=−1 (both subdivided), η=1/100.
All are distinct and the four inactive pins have positive real part. The hull touches the origin on the antipodal edge, not in its interior. The direct chord between +i and z(−η/3) is nonzero. No limiting split is needed for the geometry.

## Density expansion with an exactly canceled first half-step

Let x_i be inactive shares, y=Im Z, r=Σ Re(z_i)x_i, T=1−q=r²+y² and ξ_i=Re(z_i)x_i/r. The leading inactive angular distribution is Dir(3/2,1/2,1/2,1/2), of total A=3. Let
U=Σ√(1+m_i²)ξ_i, V=Σ m_i ξ_i,
so X=Σx_i=rU and S=Σ Im(z_i)x_i=rV. The active shares are (1−X±(y−S))/2. Since their shapes are 3/2 and 1/2 in that order, the active multiplier relative to its midpoint value is g(R)=√[(1+R)/(1−R)] with R=(y−S)/(1−X). Expand g(R)=1+R+R²/2+R³/2+O(R⁴) and sum both signs of y. The linear term is −S, and its angular average vanishes exactly because E[V]=(−η/3·3/2+η/2+1/2−1/2)/3=0. The cubic term is exactly
−S X²+(y²+S²)X−(3/2)y² S−S³/2.
At fixed T the leading angular fraction v=r²/T is Beta(3/2,1/2), independent of ξ. Thus the cubic coefficient κ₃ of the radial analytic-in-√T multiplier is
E[v^(3/2)] E[−VU²+V²U−V³/2]+E[v^(1/2)(1−v)] E[U−(3/2)V].
The leading density power is β−1=(1+A)/2−1=1. In particular the actual radial expansion is
ρ(T)=B T [1+κ₂ T+κ₃ T^(3/2)+O(T²)], B>0,
and there is no T^(3/2) term in ρ itself. All error estimates are uniform under the angular average, since the active shares stay positive for T small and the Dirichlet angular density is fixed.

To certify κ₃>0 without numerical fitting, compare U,V with U₀,V₀ obtained at η=0 (only for a moment estimate). The exchange of the two path shares of slope ±1 is a symmetry of their Dirichlet weights; it preserves U₀ and negates V₀. Thus E[V₀U₀²]=E[V₀³]=0. For our η one has
|V−V₀|≤η, |U−U₀|≤η²/2, |V|,|V₀|≤1, 1≤U,U₀≤√2<3/2.
The difference bound on U follows from √(1+s²)−1≤s²/2 and the two moving slopes having modulus at most η. Hence
|E[V U²]|≤(9/4)η+(3/2)η², |E[V³]|≤3η.
The V²U term is nonnegative and E[U−3V/2]=E[U]≥1 exactly. The beta moment ratio E[v^(3/2)]/E[v^(1/2)(1−v)] is 4. Consequently
κ₃≥E[v^(1/2)(1−v)](1−15η−6η²)>0 at η=1/100.
This is a strict algebraic bound for the stated distinct configuration.

## Actual Wick cancellation and surviving physical logarithm

Set ε=1+σ and examine √σ C₇ on the continuation sheet. Two analytic density monomials B T and Bκ₂ T² each obey the all-odd analytic-density cancellation of every divergent half-power in [the odd-terminal interior cancellation argument](HEIGHT_TREE_ALL_ODD_INTERIOR_CANCELLATION.md). This is a local linear argument, so it applies to these two monomials independently of the nonanalytic remainder. Concretely, B T can contribute diverging rows ε^−3/2 and ε^−1/2, and Bκ₂ T² can contribute ε^−1/2; all cancel in the actual signed Wick sum. The potentially intervening leading pole from a T^(3/2) density term is absent because E[V]=0 above.

The next density term is Bκ₃ T^(5/2), exactly resonant with the normalized undifferentiated denominator D^(−7/2), D=ε+(1−ε)T. At the corner σq=−1, the two numerator pieces in each channel combine to its c_j up to the common √σ phase; hence each undifferentiated term has coefficient −c_j Bκ₃ log ε after removing that phase, by rescaling the ∫ T^(5/2)D^−7/2 term and subtracting the 1/t tail. The Wick sum applies ε^p ∂_ε^p to the pth term. For p≥1 the leading logarithm becomes bounded, and the next local terms are bounded too (an analytic multiplier times log gives only O(ε log ε) or bounded terms after this operator). The p=0 contribution retains −c_k Bκ₃ log ε with c_k=15/8. The density remainder O(T³) is analytic in √T and gives no further divergence; this follows by cutoff rescaling with differentiation bounded by the corresponding D denominator increase. Outer integration is analytic.

Thus the full normalized local expansion is
√σ C₇(σ)=−(15/8) Bκ₃ log ε+O(1), κ₃>0.
Restoring the odd-terminal physical ℓ=−σ and the nonzero direct chord cannot remove the logarithm, and √σ is itself analytic nonzero at σ=−1 on the chosen sheet. This is an actual leading logarithmic branch in a larger odd terminal count, despite multiple canceled divergent rows, not a statement about every antipodal configuration or its differential rank.
