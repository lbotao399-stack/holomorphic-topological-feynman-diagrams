# Both placement signs for independently diverging scalene source pairs

For canonical a=(0,−r₁,−r₂ exp(−2iγ)), π/6≤γ≤π/3 and 0<δ_j=1−r_j≤1/100 independently, the same actual source has two finite group placements with strictly opposite pointwise mode-one K5 signs. No constraint on aspect ratio δ₁/δ₂. On the established explicit full-Haar negative cone δ_j≤2^-39, this is a genuine broad scalene theorem about signed density and averaging: both signs on open Haar sets but strictly negative full signed integral. No mesh or trial search.

Use the score and Cayley identities in [the right-source placement derivation](K5_RIGHT_SOURCE_OPPOSITE_FINITE_PLACEMENTS.md). Let R_j=log((1+r_j)/(1−r_j)), C_j=cosh R_j, T_j=tanh R_j, c=cos2γ, Z=1−c T₁ T₂, and hypotenuse H from cosh H=C₁ C₂ Z. Then Z∈[1/2,3/2], T_j>.99, 1−T_j≤δ_j², and H≥R_j since C_k>2. Mark W0=apex, WL=long tip −r₁, WF=far tip −r₂ exp(−2iγ); their true opposite side weights are respectively β(H), β(R₂), β(R₁). Set v=δ₁²/10>0 and exterior z=i in both placements.

## Unrotated negative placement

Long and apex l both vanish, far l magnitude g>0. Far score positive cosh g−1, tied scores both −cosh(g/2)(cosh g−1). Let D_j=|1+a_j|², Q_j=|λ_j|², K_j=(1+v²Q_j)²−4v² B_j². Far weight geometric ratio before J and K includes square
    e^(R₁−H) D_F/(1−r₂²)
      = [(1+T₁)/(1+tanh H)]·[(1−c T₂)/Z]
      ≤1+δ₁²
because H≥R₁ and |c|≤1/2, Z≥1/2. The true J1 ratio ≤1, and K_F/K0≤(1+4v²)² since Q_F≤4; thus W_F≤(1+2δ₁²) W0. For the long weight, the analogous square is [(1+T₂)/(1+tanh H)]·δ₁²/[(1+r₁²)Z]≥.995δ₁²/3. The J1 ratio ≥sqrt(1−exp(−2R₂))>.99, and K_L≥K0 because B_L=0 and Q_L≥1. Thus W_L>.56δ₁ W0. Since .56δ₁>2δ₁², the tie score proves strict negativity.

## Tuned positive placement

Let B_F,0=T₂ sin(2γ)/(1−T₂ cos2γ) be imaginary Cayley magnitude at far tip before rotation, with .56<B_F,0≤2. Rotate first by angle −ω with ω=2atan u, u=δ₁² B_F,0/(8r₁). Then 0<ω<.001 and both projected tip signs agree. Long imaginary magnitude B_L=B_F,0/[2(1+k)], k=(1+r₁)²u²/δ₁²<.001. Far magnitude after rotation is T₂ sin(2γ+ω)/(1−T₂ cos(2γ+ω)), whose ratio to B_F,0 lies (.99,1.01): sine changes by ≤.001 from ≥.86, denominator by ≤.001 from ≥1/2. Consequently far B_F∈(.554,2.02). Also Q_F<4 and v² Q_L≤4δ₁²/100≤.000004. With x=2v B/(1+v² Q), atanh x between x and x/(1−x²) shows far projection magnitude g_F<.001, g_F>.11δ₁², and long projected ratio g_L/g_F∈(.49,.51). Thus long is the projected median.

Far weight after rotation has geometric square [(1+T₁)/(1+tanh H)]·[(1−T₂ cos(2γ+ω))/Z]>.995·.997>.992; the second factor follows from denominator Z≥.5 and numerator-minus-Z bounded by .001+.5δ₁². True J1 ratio >.99, K_F/K0>.999. Hence W_F>.9 W0. For long weight square [(1+T₂)/(1+tanh H)]·D_L/[(1+r₁²)Z]≤4D_L, where D_L≤δ₁²(1+k). J1 ratio ≤1 and K_L/K0<1.001, so W_L<.03 W0. For either extreme |X|≥.745g_F and |Y|≤.51g_F; score ≥X²/2−.63Y²>.11g_F², and median score ≥−.63g_F² (cosh series at |Y|<.001). Weighted score >[.11·1.9−.63·.03]g_F²W0>.19g_F²W0, strictly positive.

## Genuine shape perturbations and integrated sign

Both placements have g_F>.11δ₁² (unrotated uses B_F,0>.56); positive score >.0022δ₁⁴W0, negative magnitude >.003δ₁⁵W0 from W0+WL−WF>.54δ₁W0 and cosh g_F−1≥g_F²/2. Unsigned row mass <7W0 in both placements: far W_F<1.01W0 by the geometric ratios above (positive placement uses Z numerator ratio ≤1+.0021), long W_L<.03W0, and each unsigned score sum <3. True source point movement ε=δ₁⁵/10^6 changes signed density by <105ε W0, preserving both signs at the same orientations. Each sign persists in an open set of angular group coordinates around finite v. In the explicit cone (δ_j≤2^-39) the independent full-Haar negative theorem and its 1/64 true perturbation margin apply, hence these ε-balls retain negative integrated sign. The pointwise result itself applies up to δ_j≤.01 regardless of what the full sign does there. See [the independent-rate far cone](K5_EXPLICIT_UNEQUAL_RATE_SCALENE_HAAR_CONE.md) for exact full sign.
