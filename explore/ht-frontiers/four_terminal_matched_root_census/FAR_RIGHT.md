# Uniform actual far-right sign and separate old positive scaled root
Put δ=1−1/b, η=(1−2k)/δ, k=t/(1+t), ρ=δξ. For any compact 0≤η≤E, as ρ is large and δ small independently, the pinned gauge G satisfies
G(ρ/δ)/(δ³ ρ^(3/2)) = −2η√(η+1/2)/√π −[√2/(2√π)]ρ^−2 +O_E((δ+ρ^−1)(η+ρ^−2)).
In particular there are R_E,δ_E such that actual G is negative for all ρ≥R_E and 0<δ≤δ_E simultaneously. η=0 is the one-sided t=1 limit; uniformity includes physically positive η approaching that boundary arbitrarily fast. The rho^-2 term handles the degenerating cubic jet and is not a generic fixed-η tail error.

## Uniform two-order far-right sign
Let λ=δ/ρ, and set x=1−λu, xs=1−λv in the normalized angular integral. The kernel is e^−v on 0≤u≤v≤1/λ and the rescaled measure is
ρ^−3/2 du dv/[π√u (1−λu)^(3/2) ((1−qx)/δ)^(3/2)].
The second denominator uses (1−qx)/δ=a+u/ρ+O_E(δ(1+u/ρ)), a=η+1/2. The pinned expansion under x=1−δ y,z=1−δ,k=(1−ηδ)/2 is U_j/δ^(j+3)=P_j(y,η)+δR_j(y,η,δ), with corner polynomials in the previous note. The new exact vanishings checked below are U_j(1,z,1/2)=0 for every j and U_3(x,z,1/2)=0 identically. Thus each R_j, j≤2, is bounded by C_E(η+y) times a fixed polynomial in y, and R_3 by C_Eη times a polynomial. In the wedge y=u/ρ, the j-th term after the stated G normalization contains ρ^(j−3) s^j and this jet. On x≥1/2, s^j differs from 1 by O(λ(v−u)) and dominated wedge moments bound all polynomial factors independently of δ and ρ≥1.

Specifically, P_3(y,η)=−2η(a+y)^2, with leading contribution −2η a². The j=2 leading at η=0 is P_2(y,0)=−y(2y+1)^2/2, giving −u/(2ρ²) after its ρ^-1 coefficient. Its η-dependent remainder costs O_E(η/ρ), and the higher y powers cost O_E(ρ^-3) after integration. For j=0,1 the exact P_j vanish at (y,η)=(0,0), and their ρ factors make their contributions at most O_E(η/ρ+ρ^-3). Angular and Jacobian replacements cost the asserted error by exponential moments; in the small rho^-2 term, replacing a by 1/2 only costs O_E(η rho^-2). The omitted x<1/2 part in the original integral is bounded by polynomial powers in δ^-1 and ρ times exp(−ρ/(2δ)); this is smaller than (δ+ρ^-1)ρ^-2 uniformly for small δ and large ρ. Extending the limiting wedge costs the same. The two elementary integrals are ∫₀∞u^−1/2 e^−u du=√π and ∫₀∞u^(1/2)e^−u du=√π/2, giving exactly the claimed coefficients. Because a≥1/2 both leading terms have uniformly nonzero signed constants in their respective scales, and the error yields the strict sign.

## Persistent old positive phase root and first position correction
Fix η∈[1/8,1/4]. The limiting census and exact monotonicity windows already prove a single simple positive limiting root ρ_+(η) in [7/4,5/2] above ρ=1; the optional born root lies below 1/2. The compact scaled integral comparison, including first derivatives, is uniform on [1,R_E] and has nonzero derivative near the old root uniformly by compactness. Combined with the new uniform far-right sign, this shows actual exactly one simple phase zero in the entire ρ≥1 window for all sufficiently small δ, uniformly in η in that interval. This does not invoke a physical global curvature or density census.

For its position, let P_{j,1}(u,η) be the δ^(j+4) coefficient of U_j after pinned corner substitution in the prior symbolic compiler. A twice differentiable version of the compact wedge expansion gives δ^-3 G=J+δJ_1+O(δ²), uniformly near this root, with
J_1=(πρ)^−1∫₀∞ e^−ρu [√u(u+a)^(3/2)]^−1 Σ_j ρ^j [P_{j,1}+(W(u,η)−j/ρ)P_j] du,
W(u,η)=3u/2+(3/2)(η/2+a u)/(u+a).
Here W is the common Jacobian and angular denominator first correction, and −j/ρ comes from s^j after averaging v−u against conditional Exp(ρ). Expansion errors and differentiated versions are bounded by the same polynomial exponential moments on x≥1/2, and exponentially small off that region. Hence
ξ_old = ρ_+(η)/δ − J_1(ρ_+(η),η)/J_ρ(ρ_+(η),η) + O(δ),
uniformly in that compact η band. No sign of the O(1) offset or smaller positive-phase count claimed.

## Pinned exact coefficient replay
Takes scaled_u.json only. Independent exact replay passed.
Run [the exact replay](check_right.py) as described in [the audit index](README.md).
