# Explicit eventual DN fixed-source one-peak theorem for lambda >= 10^12

## Sharper origin tilt: exactly telescoping, not the old factor 30000

For source-normalized ρ_j(0)=C_j(L4+2L3), the exact Gamma ratios give
 C_(j+1)/C_j=(j+1/2)(j+1)/[(j+2)(j+5/2)],
 L4_(j+1)/L4_j=(j+5/2)/(j+1), L3_(j+1)/L3_j=(j+2)/(j+1).
Positivity implies (j+1/2)/(j+5/2)≤ρ_(j+1)(0)/ρ_j(0)≤(j+1/2)/(j+2). Thus the origin weights decrease, and their max/min on j∈[L/2,2L] is at most
 ((2L+1/2)(2L+3/2))/((L/2+1/2)(L/2+3/2)) <17 for L≥100.
The formula also holds with integer ceilings/floors by monotonicity. Since the even-Poisson mass of this good region exceeds 17/18 for L≥100 by the existing Chernoff bound, the exact native origin posterior to even-Poisson density ratio is ≤18 on that region (rather than 30000). The [previous two-sided origin norm](EFFECTIVE_GLOBAL_RELATIVE_LEFT.md) and exponential bad-tail controls can be used unchanged.

## Relative left-edge proof at λ≥10^12

Use the [prior explicit z≤36 disk construction](EFFECTIVE_GLOBAL_WEIGHTED_1E14.md), radii d=(1+x0)/4, |z|≤46, |w|≤92, B=1+|w|≤93, and B/|1+2z|≤3. For L≥5·10^11, good j≥L/2 has √j≥5·10^5. The same Gamma–Young mgf proof with η=1/[10(j+1)] remains valid (4|κ|²/η≤80·92²/j is tiny), so |L_m(κ)/L_m(0)−1|≤5|w|/√j. In the earlier proof the exact prefactor estimate before loosening to 60B² was obtained from (58+15|w|)B/√j and a factor at most 1.01, plus B²/√j. Thus retain the sharper relative bound
 |ρ_j(w/j)/ρ_j(0)−exp(−w)(1+2w)|
  ≤(60+17|w|)B |exp(−w)|/√j.
All ancillary small-parameter inequalities (√j≥40B, etc.) hold with the new lower bound.

With δ=1−j/L, the exact even-Poisson centered cosh mgf and origin factor ≤18 give E_good δ²≤18/L≤(6·10^-6)² and E_good exp(4 Re(z)δ)≤36. Thus E_good exp(2 Re(z)δ)<2, E_good exp(Re(z)δ)<1.5, and E_good[|δ|max(1,e^(Re(z)δ))]<1.1·10^-5 by Cauchy–Schwarz and the real exponential straight-line bound. The relative native mode error aggregate is then
  ≤3(60+17·92)*1.5/(5·10^5) < .01462.
The change φ(jz/L)/φ(z) contributes at most (46+3)*1.1·10^-5<.00054. The discarded bad tails are <2·10^-10 by the previous Bernstein/Chernoff bound already at L≥5·10^11. Thus |rλ/φ−1|<.016 on each disk. Relative Cauchy derivative factoring z/d≤4 yields slope error <.066 and curvature error <.60:
  curvature error ≤(4+32)·.016/(1−.016)+[4·.016/(1−.016)]² < .60.
These remain below the limiting slope margin 2/3 on z≤1 and curvature margin 7/9 on 1≤z≤36. At z≥36, X≤1/2, old effective moving-left tX≥50 and t≥10000 hold. The same effective right-half proof in that reference at λ≥10^12 uses t≥10^5 or bounded Y=10^10 with λ²≥2.24·10^22, and all seams thus meet already at λ≥10^12. Together with the [physical confluent TP3 transfer](../ht-dn-linked-native-source-ten-to-twelve/TP3-audit.md), this gives a full explicit sufficient positive linked fixed-source threshold λ≥10^12. Finite gap above certified compact strips is untouched; no full signed observable claim.