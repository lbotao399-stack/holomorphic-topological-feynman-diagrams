# Quantitative right-edge and relative-left refinements: explicit λ≥10^9

This gives an explicit analytic sufficient eventual threshold for the positive linked fixed-source response. It does not close the finite gap or concern the fully signed carrier. Write D_X=X∂_X. It uses the [moving-left guard and weighted overlap](EFFECTIVE_GLOBAL_WEIGHTED_1E14.md) and [physical TP3 transfer](../ht-dn-linked-native-source-ten-to-twelve/TP3-audit.md).

## Right half already at λ≥2·10^8

On the right edge κ≥9/10, K_j(s)/K_j(0)≥e^-s by Gamma-shape monotonicity, so ℓ₂,j(1)≥1/4. Using the verified positive mode expression and exact Laplace derivative polynomials, the improved endpoint bounds are |A'_j|<1100 and |A''_j|<24000 for A_j=g_j/g_j(1). Use these instead of previous a=700000,b=30000000 in the real bounded-right inequality: at y=λ²(1−X)≤Y and λ²≥32 a Y^(3/2), weighted curvature <−1/2 (same covariance proof and bounds).
Take Y=10^8, λ≥2·10^8. The needed 32·1100·10^12=3.52·10^16 is below λ²; the entire bounded-right window lies in κ≥9/10, so derivative assumptions are self-consistent.

For moving right t=√y≥10^4, sharpen merely the scope of the same exact posterior proof. Its mode ratio R_j positive≤64 and |R_j−1|≤50/(j−1/2) for j≥100. At j≥t/4 error≤210/t; omitted low-j error bound 64·90 exp(−t/10) ≤4.15·10^12/t^6 remains <1/t; centered first moment contribution ≤4.15·10^12/t^5, second ≤4.15·10^12/t^4<1. Reference μ≥t/2−5/4 and σ²≤t/4+35/16. True normalization ≥1−211/t. For t≥10^4 the true-reference mean error ≤[(210/t)√(t/4+35/16)+4.15·10^12/t^5]/(1−211/t)<1.5, so E[j]>t/2−3. Also (1+210/t)/(1−211/t)≤1+431/t, giving actual Var<t/4+120 as before. The audited weighted modal curvature estimate then gives
 (1−X)^2 D_X² log(Xρ) ≤−t X(2−X)/4+163+9√t <−t/16
for X≥1/2 and t≥10^4. At the worst t, 163/t+9/√t≤.1063<3/16−1/16. The moving and bounded regions meet exactly at t=10^4.

## Stronger left relative estimate on z≤36 at λ≥10^9

Let L=λ/2≥5·10^8. Keep proportional-radius disks centered x0∈[0,36] with d=(1+x0)/4, hence |z|≤46. Take the narrower good set 7L/8≤j≤9L/8, giving w=jz/L with |w|≤52, B=1+|w|≤53, and √j≥20000. For ν even-conditioned Poisson(2L) the bad event is ≤4 exp(−L/128): use shifts ±1/16 on N=2j, bound exp(±s)−1≤±s+s², and even conditioning costs ≤2. The exact telescoping origin-weight ratios bound max/min of ρ_j(0) on this set by ((9L/8+3/2)/(7L/8+1/2))²<1.7 at these L; ν(good)>17/20, so actual origin posterior π/ν<2 on good. The coarser original inverse normalization bound 240 L^(3/2) still handles both discarded tails.

Sharpen the exact relative mode inequality before combining. Put κ=w/(2j−w), so |κ|≤.51|w|/j. The previous Gamma–Young estimate (η=1/[10(j+1)]) applies easily at these j,w, and gives
 |ℓ_m(κ)/ℓ_m(0)−1|≤5|κ|√j≤2.55|w|/√j<1/100.
On these disks |1+2z|≥1/2 and |(1+2w)/(1+2z)|≤1+3/8=1.375 (since |1−j/L|≤1/8 and |2z/(1+2z)|≤3).
Exact coefficient differences satisfy |a0−(1+2w)|≤40B²/j, |a1−(2+2w)|≤20B²/j, |a2|≤10B. For a1 this follows from (2N+1)κ−2w=(7+2w)w/(2j−w), 4Nκ²≤12|w|²/j, and the outer 1−κ factor; the sum is bounded by 20B²/j. Therefore after division by |1+2z|, the first coefficient error is ≤.22B/√j (80B/√j≤.212), and |a0|/|1+2z|≤1.4, |a1|/|1+2z|≤3.4.
Normalize the native numerator by L4(0). Combining the L_m ratios, a0's Laplace deviation contributes ≤3.57|w|/√j after the same division, a1 contributes ≤6.868/√j, and a2 contributes ≤40.4B/j≤1/√j. The real denominator 1+2L3(0)/L4(0) costs ≤5.5/√j. The outside factor (1+κ)^2 exp[(j+2)log(1−w/j)+w] is ≤1.01 in modulus, and its deviation ≤12B²/j costs ≤3/√j against |(1+2w)/(1+2z)|≤1.375 (since 16.5B²/√j<3). Therefore the actual mode comparison is
 |ρ_j(w/j)/ρ_j(0)−exp(−w)(1+2w)| / (|1+2z||exp(−w)|)
  ≤ (4|w|+20)/√j.
This keeps the exact relevant main coefficient, rather than bounding it by B twice.

With δ=1−j/L, x=Re z, the good posterior has sqrt(E_good δ²)≤sqrt(2/L)<6.4·10^-5. Exact cosh tilt gives E_good exp(4xδ)≤4, hence E_good exp(2xδ)≤1+92·6.4·10^-5 sqrt(5)<1.014. Therefore E_good exp(xδ)<1.01 and E_good|δ|max(1,exp(xδ))<9.1·10^-5. The good mode relative error contribution is at most (4·52+20)·1.01/20000=.011514; the scale-shift error replacing φ(w) by φ(z) is ≤49·9.1·10^-5=.004459. Bad tails are <2·10^-10: prior positive Bernstein/Cauchy bound, now with sqrt Chernoff e^(-L/256), can split that exponent into two e^(-L/512) factors; one cubic series absorbs L^(5/2) and the other dominates 9·46+6 by more than 100 at L≥5·10^8. Native normalization and the discarded origin mass are also dominated by this bound. Consequently |rλ/φ−1|<.017 throughout these disks. Relative Cauchy, with z/d≤4, makes slope error <.070 and curvature error <.63 (evaluate 36·.017/.983+(4·.017/.983)^2<.63). This preserves V>0 where z≤1 and C<0 for 1≤z≤36 exactly as before.

At z≥36 with X≤1/2, t=λ√(1−X)≥10000 and tX≥72/√2>50. Thus the earlier effective moving-left inequality overlaps. Together with the right half at λ≥2·10^8, all X are covered for λ≥10^9. Apply the strict native sign gate and audited TP3 to obtain one physical simple maximum for fixed source, with the improved explicit constants given above. No claim about λ between the compact cover and this eventual threshold.