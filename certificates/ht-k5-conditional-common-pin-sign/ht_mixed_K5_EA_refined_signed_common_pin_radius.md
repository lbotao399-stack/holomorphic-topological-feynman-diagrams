# Larger explicit common-pin sign radius by exact height-range tail

The former explicit comparable k1 pin radius 2^(-180) improves to 2^(-31), by tightening the height tail and the positive limit mass, not by numerical integration. There is still no whole-mode sign or numerical global endpoint.

Keep all definitions from the exact common-pin and original finite-radius notes. For
 1/8≤|ξ_i|≤1, max ξ_i−min ξ_i≥1/2, 0<δ≤2^(-31), s_i=δ ξ_i,
the same actual conditional regular score satisfies
 E_s[Q] < −δ²/[10240 Π_i L_i].
This sign holds uniformly on the indicated ray family.

## Improved positive anchor for the limit

On [0,1]^3, each limiting site factor 1+tanh t≥1 and sqrt(prod sech t)>1/2, since cosh 1<19/12 and (19/12)^3<4. Also B_i^0≥J_1(1)=2/15. Do not replace the phase exp(−4M) by its minimum: the unit-cube height spread M has exact density 6M(1−M) on [0,1]. Therefore
 P_1 > (1/2)(2/15) ∫₀¹ 6M(1−M)e^(−4M)dM
     = (1/15)[3/16+(9/16)exp(−4)] >1/80.
As previously, the positive limit of Zδ=−(Π_i L_i)E_s[Q]/δ² is Z0=P_1Σ_i q_i≥P_1/16.

## Height-tail estimate with seed conditioned AFTER relative height

Split |t_i|≤T with T=20 log2. A localized term in the physical bound is exp(−4M)e^(−(t_h)_+) Π_i w_i(t_i), where w_i is either normalized scaled profile w_{i,δ}=L_i p_i or its limit. Fix r_l=t_l−t_h, r_m=t_m−t_h, so M=range(0,r_l,r_m) is independent of the seed t_h. If any |t_i|>T, then |t_h|>T−M. Since w_h≤2 and w_h≤2e^(2t_h) at t_h<0, the seed integral with this constraint is at most 3exp(−T+M), also valid when M>T. Bound the two relative profiles by 2 each. The exact area {range(0,r_l,r_m)≤u}=3u² (the two same-sign squares and two opposite-sign triangles), hence ∫exp(−3M)dr_l dr_m=6/9. The omitted localized integral is at most 3·4·(6/9) exp(−T)=8exp(−T), rather than losing half the cutoff exponent.

For the nonlocalized A=max s_i−min s_i term, retain the previous full relative integration and the seed mass L_h. At fixed scaled axial gaps a,b, the limit scores are
 q_middle=(a²+3ab+b²)/2,
 q_left=(b²−a²−ab)/2, q_right=(a²−b²−ab)/2.
The negative sum of the two extremes is at most (a+b)²/2 and the total signed sum at most (a+b)²/2. Thus Σ|q_i|≤(3/2)(a+b)²≤6 for |ξ_i|≤1. The true scaled scores differ per mark by ≤21δ² via the preceding Taylor bound, so Σ|U_i|/δ²≤7. Using the actual B_i sqrt(prod c) bound from the common-pin note, J_1(0)<1, and e^(1/2)<2, the total localized δ+limit tail costs at most (7+6)·4·8 e^(−T)=416 e^(−T). The nonlocalized δ term costs at most 7·2A·4 max L_i ≤112δ max L_i. As before max L_i≤9log2+2log(1/δ); uniformly at δ≤2^(-31), δ max L_i≤71·2^(-31).

## Compact relative error and exact budget

Put H=δ2²⁰≤2^(-11). On |t|≤T, cosh T≤(9/16)2²⁰. The same relative physical kernel comparison as before (distance increase ≤2δ cosh T per edge, true log f₁ slope ≤2, and pin density error ≤δ²e^(2T) per site) gives
 |K_i,δ/K_i,0−1| ≤7H,  K_i,δ/K_i,0≤2.
For the lower bound use 12δcosh T+3H²≤(27/4)H+3H²≤7H at H≤1/12; the upper side is ≤8δcosh T≤(9/2)H. The common limiting full mark integral remains P_1, so the compact error is bounded by P_1[42H+126δ²], using Σ|q_i|≤6 and the three score Taylor remainders with factor at most two.

Putting these two lanes together and dividing by P_1>1/80, the exact relative all-error cap is
 42·2^(-11)+126·2^(-62)+80[112·71·2^(-31)+416·2^(-20)] < 7/128.
The simple standard-library verifier checks this and the old radius budget, with cited proof hashes. Thus Zδ>P_1(1/16−7/128)=P_1/128>1/10240. The explicit radius is still very small in physical coordinates, but it removes 149 powers of two from the previous conservative proof. It is a rigorous conditional sign, not a useful certified whole-period debit by itself, and requires no numerical workload.
