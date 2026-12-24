# Explicit nonzero common-pin radius for the actual k1 regular sign

For k=1, let s_i=δ ξ_i with
 1/8 ≤ |ξ_i| ≤ 1, max ξ_i−min ξ_i ≥ 1/2, 0<δ≤2^(-180).
Use exactly the physical conditional height law and normalization of the preceding common-pin packet, p_i(t)=c_i²/[L_i(cosh s_i−b_i)] where L_i=log[(cosh s_i+1)/(cosh s_i−1)]. Its unscaled regular score Q has the actual negative A−E sign convention of that packet. Then
 E_s[Q] ≤ −δ²/[58320 Π_i L_i] <0.
The mode/period normalization omitted from Q is positive. This supplies a conservative explicit fixed radius for the CONDITIONAL comparable pin wedge, not a radius for the entire core or a whole-mode sign.

## Setup and limit margin

Write w_{i,δ}=L_i p_i and w_{i,0}=1+b_i. Define the regular opposite normalized conditional integral Zδ=−(Π_i L_i) E_s[Q]/δ². Its positive-limit value is Z0=P_1 Σ_i q_i(ξ), with q_i=(5/8)(d_i^ξ)²−(1/2)(X_i^ξ)², as established by the exact common-pin argument. The sum is (1/4)Σ_i(d_i^ξ)²≥1/16. The common positive mark mass P_1 admits a simple uniform lower bound: in the fixed height box [0,1]^3 each w_{i,0}≥1, true limit perimeter L0=2(max t−min t)≤2, sqrt(prod c)≥(sech 1)^(3/2)>1/3, B_i^0≥J_1(1)=2/15, and the mode damping is at least exp(−4)>1/81. Hence P_1>2/3645.

## Central box error with relative carrier comparison

Put T=80 log2. On |t_i|≤T move one axial endpoint along its Fermi equidistant line at fixed t. For each opposite edge 0≤D_i−D_i^0≤2δ cosh T, since the two axial coordinates differ by ≤2δ. Thus 0≤L−L0≤6δ cosh T and log(B_i/B_i^0)∈[0,4δ cosh T] from the true log f_1 slope ≤2. Also
 w_{i,δ}/w_{i,0}=1/[1+(cosh s_i−1)/(1−b_i)],
 0≤cosh s_i−1≤δ², and 1−b_i≥e^(−2T).
Let K_i,δ stand for the positive density (Π w_{h,δ}) sqrt(prod c) exp(−2L) B_i, and K_i,0 for its limit at fixed heights. Write H=δ2^80≤2^(-100). The upper ratio is ≤1+8H using exp x≤1+2x for 0≤x≤1; the lower ratio is ≥1−12H−3H² by the three bounds above. Thus |K_i,δ/K_i,0−1|≤15H. This uses an existing positive limit mass, not a volume estimate growing with the box.

For |ξ_i|≤1, all |q_i|≤5. Using product-to-sum and |X_i|+|Y_i|≤3δ, the unweighted cosh remainder ≤z⁴e^|z|/24 gives |U_i/δ²−q_i|≤21δ². Hence the per-mark compact error is at most 120H K_i,0, so the total compact error is ≤360H P_1 <P_1/64.

## Explicit bound on omitted heights, including the common positive tower

For all heights, w_{i,δ}≤w_{i,0}≤2 and w_{i,δ}≤2 exp(2t_i) for t_i≤0. For |s_i|≤δ≤1/4 use |U_i|/δ²≤32, |q_i|≤5, and the exact localized half-edge upper from the prior packet:
 sqrt(prod c) B_i ≤ J_1(0)[2A+2exp(−(t_j)_+)+2exp(−(t_l)_+)] ,
 where A=max s_i−min s_i≤2δ and J_1(0)<1. Retain exp(−2L)≤exp(−4M), with M=max t−min t.

For the A term one can bound its entire integral without an outer-height cutoff: integrate one seed height with ∫w_h,δ=L_h and the two relative heights with ∫ exp(−2|x|)dx and w≤2, costing at most four. Summing marks gives ≤1536 δ max L_i. From 1/8≤|ξ_i|≤1,
 L_i ≤ 9 log2 + 2 log(1/δ), so δ max L_i ≤369·2^(-180); this uses monotonicity of δ[9log2+2log(1/δ)] on the stated interval.

For a localized exp(−(t_h)_+) term, split the omitted box into |t_h|>T/2 or at least one relative height |t_l−t_h|>T/2. In the first case the seed mass tail is ≤3 exp(−T/2), with relative height factor ≤4. In the second case M≥T/2; reserve exp(−2M)≤exp(−T) and integrate the remaining exp(−2M) against the two relative heights by exp(−|t_l−t_h|−|t_m−t_h|), costing at most 16, and the full localized seed mass ≤3. Their sum is ≤60 exp(−T/2) per localized term. These bounds also apply to the δ=0 limiting density. The scaled score bounds 32 and 5, two marked local terms with coefficient two each, and three marks give total δ+limit localized tails at most (32+5)·4·3·60 exp(−T/2)=26640·2^(-40).
Therefore the combined height-leak error is bounded by
 1536·369·2^(-180) + 26640·2^(-40) < [2/3645]/64 < P_1/64,
a direct integer inequality. Relative to the positive limit Z0≥P_1/16, both error lanes together cost <P_1/32, proving Zδ>P_1/32>1/58320. Every bound is uniform in the stated ray family. The radius is intentionally conservative; no numerical integration, physical normalization change, or endpoint extrapolation is used.
