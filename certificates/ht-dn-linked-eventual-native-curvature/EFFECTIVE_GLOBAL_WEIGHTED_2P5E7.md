# Refined eventual positive DN source threshold: lambda at least 25,000,000

For the actual positive linked fixed-source response, every lambda>=25,000,000 has exactly one simple global maximum, with strict slopes on its two open sides. The fixed positive carrier only is used; neither arbitrary mixtures nor the signed Gaussian observable nor the intermediate finite corridor is covered.

The [grouped-mode right proof](EFFECTIVE_GLOBAL_WEIGHTED_1E8.md) already covers X>=1/2 whenever lambda>=25,000,000. The bounded and moving right t regimes join at 2600; both bounds are unchanged. The previous moving-left gate applies for t>=10000, tX>=50, X<=1/2. It remains to sharpen the bounded-left comparison up to z=36. The following relative tangent-disk estimates give that comparison uniformly already at the lower source threshold.

## 4. Bounded left: tangent disks and explicit relative error

Set L=λ/2, z=LX, φ(z)=e^-z(1+2z), and rλ(z)=ρλ(z/L)/ρλ(0). On each disk |z−x0|≤x0 with 0<x0≤36, Re z≥0; thus |1+2z|≥1, |2z/(1+2z)|≤1 and |z|≤72. On 7L/8≤j≤9L/8 write w=jz/L, |w|≤81, B0=1+|w|≤82, √j>3300. Then |1+2w|/|1+2z|≤9/8.

Here is the relative native error with explicit constants:
  |ρ_j(w/j)/ρ_j(0)−e^-w(1+2w)|/(|1+2z||e^-w|) ≤(4.4|w|+12)/√j.
To verify it, take β=|κ|≤.51|w|/j for κ=w/(2j−w). Under L_m(0)'s moment law s=2√(A B_gamma) with independent Gamma shapes j+(m+1)/2 and m/2. Young with η=1/[10(j+1)] controls exp(2βs) by the independent Gamma mgfs with arguments η,4β²/η; the latter <1/20 since 80·81²/j<1/20. The log costs are each <1/8 and E s²≤9j, so the relative L_m deviation is ≤2.55|w|/√j<.063, even for the complex points. Exact coefficient errors |a0−(1+2w)|≤40B0²/j, |a1−(2+2w)|≤20B0²/j, |a2|≤10B0 follow by expansion; in particular (2N+1)κ−2w=(7+2w)w/(2j−w). Divide by |1+2z|≥1 to get a0 norm <1.15, a1 norm <2.14. Using exact L3(0)/L4(0)≤2/√j, L2(0)/L4(0)≤2/j, the numerator costs (1+2.9325|w|+4.55+1)/√j on that scale; normalization by 1+2L3(0)/L4(0) costs ≤4.5/√j. The factor (1+κ)^2 exp((j+2)log(1−w/j)+w) has size <1.01 and deviation ≤12B0²/j, costing ≤.34 B0/√j against the main linear factor. These are the stated constants.

For even Poisson ν at parameter 2L in N=2j, simple Chernoff shifts ±1/16 bound the bad event j outside [7L/8,9L/8] by 4 e^-L/128. The actual origin tilt π has π/ν<2 on good: exact successive origin weight ratios lie between (j+.5)/(j+2.5) and (j+.5)/(j+2), giving max/min<1.7 on good, whose ν mass exceeds .85. Thus good sqrt(E δ²)≤.0004 for δ=1−j/L. Exact Eν exp(sδ)=e^s cosh(λ exp(−s/λ))/cosh λ<2 at |s|≤288; the residual exponent ≤s²/λ and the even correction exponentially small. Cauchy–Schwarz and straight-line exponential variation give good E exp(2 Re(z)δ)≤1+144·.0004√5<1.13. Good native relative error is therefore ≤(4.4·81+12)·1.07/3300<.120. Since φ(w)/φ(z)=exp(zδ)[1−2zδ/(1+2z)], the scale shift costs ≤73·.0004·1.46<.043.

For bad j the exact positive ambient Bernstein row gives |ρ_j(z/L)|≤(N+4)exp((2N+6)72/L). The even-Poisson square moment and Cauchy–Schwarz with the bad event yield bad aggregate normalized by |φ(z)| at most 14400 L^(5/2) exp(9·72+6−L/256), using inverse origin normalization ≤240 L^(3/2). The latter follows from (j+1)^−3/2/20≤ρ_j(0)≤40(j+1)^−3/2 by exact Gamma moments and ν(good)>1/2. Splitting exp(−L/256) and using a cubic series on one half gives <10^-10; the omitted normalized reference mass is <10^-10 separately. Thus |rλ/φ−1|<.164 on each disk.

At center x0>0 Cauchy with radius x0 gives log-slope error <41/209<.20 and log-curvature error <123/209+(41/209)^2<.64. For m=Xρ the reference weighted slope and curvature are 1+z(1−2z)/(1+2z) and z(1−4z−4z²)/(1+2z)^2. The first is ≥2/3 on [0,1] (endpoint slope 1 exactly), the second ≤−7/9 for 1≤z≤36. Hence V>0 or C<0 as required. For z≥36 with X≤1/2 the moving-left conditions hold because tX≥72/√2>50 and t≥10000. This joins all regions.



Use the native integrating factor and strictly confluent TP3 transfer of the [preceding proof](EFFECTIVE_GLOBAL_WEIGHTED_1E8.md) without change. The exact sufficient threshold now follows by the same overlap conditions.