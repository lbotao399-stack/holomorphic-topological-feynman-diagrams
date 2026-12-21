# Real discriminant properness through both analytically extended pin boundaries

For the corrected physical four-terminal source, choose its regular positive pin gauge F_s. On every compact ratio interval inside b>1, all multiple real phase zeros are uniformly bounded as the pin ranges over **0≤t≤1**, where t=0 and t=1 mean analytic extension of this specific normalized coefficient, not directly separated physical graphs. Hence a physical fold cannot leave finite real phase merely by approaching either pin boundary with a finite limiting b>1. This does not assert root counts for each boundary fiber, or control complex phase or ratio limits b→1,∞.

## Fixed normalization and left tail

Use z=1/b, k=t/(1+t), q=(1+z)k, and let U_j be the corrected polynomials of the common inverse-three-halves tilt, with the raw numerator multiplied by (1−qx)^2. Set P_j=U_j/x^j and A_j=P_j(1−x)^(−1/2)(1−qx)^(−3/2). The normalized source is
`F_s(ξ)=(1/π)∑_{j=0}^3 ξ^j ∫₀¹ x^(j−1/2) A_j(x) ∫₀¹ v^j e^(ξ xv) dv dx`.
Its pin variables extend analytically through each boundary because U_j and P_j are polynomials in x,z,k and 1−qx is bounded away from zero on any compact z interval inside (0,1).

Set S(s)=s F_s(−s). The incomplete-exponential identity in the physical properness proof gives
`S′(s)=(1/π)∑_{j=0}^3 (−1)^j s^j ∫₀¹ x^(j−1/2) A_j(x)e^(−sx) dx.`
Uniform endpoint Taylor estimates on real s→∞ give
`S′(s)=K_1(z,t)s^(−3/2)+K_2(z,t)s^(−5/2)+O(s^(−7/2)).`
The exact replay checks cancellation of the s^(−1/2) coefficient and yields
`K_1=16(1−z)(1−2k)(1−q)(1−k)^2/√π,`
`K_2(z,1)=3(1−z)^2(1+z)/(16√π)>0.`
Here K_1≥0 on the whole closed pin interval, strictly positive away from t=1. The Taylor coefficients are continuous in the pin variables, so K_2>0 uniformly in a collar of t=1 over compact z. The remainder is uniform on the entire compact parameter box: near x=0 use the cubic Taylor remainders of A_j, and toward x=1 its uniform integrable square-root singularity is exponentially suppressed. Thus S′>0 for all sufficiently large s, uniformly on the entire closed pin interval. A left tail zero then cannot be multiple.

## Right tail and cooperation of the two channels

Put G_s=e^(−ξ)F_s. Substituting y=xv gives a sum of
`ξ^j/π ∫₀¹ y^j e^(−ξ(1−y)) ∫_y^1 x^(−3/2)A_j(x) dx dy.`
At t=1 all P_j vanish at x=1, P_3 vanishes identically, and the exact first-endpoint jet is
`P_2(1−u,z,1)=−(1−z)^4(1+z)u/4+O(u²).`
Consequently the normalized collision gauge has the negative leading right tail
`G_s(ξ,z,1)=−J_0(z) ξ^(−1/2)+O(ξ^(−3/2)); J_0=(1+z)(1−z)^(5/2)/(2√(2π))>0.`
To obtain the coefficient, integrate the u^(1/2) density once in x and use Γ(5/2) in the outer endpoint Laplace integral.

For t near 1, use the analytic identity
`G_s(ξ,z,t)=G_s(ξ,z,1)+(1−t) G_diff(ξ,z,t)`,
where the divided difference is analytic in the pin parameter under the integral. Its j=3 endpoint survives because P_3 at t=1 vanishes identically. The exact generic endpoint is
`P_3(1,z,t)=−8(1−z)^3(1−k)^2(1−2k)(1−q)^2.`
Therefore
`G_diff(ξ,z,t)=−J_1(z,t) ξ^(3/2)+O(ξ^(1/2)); J_1=8(1−z)^3(1−k)^3√(1−q)/√π>0`
uniformly up to t=1. Both right-tail channels have the **same strictly negative sign**, regardless of the relative rate of ξ→∞ and t→1. Away from t=1 the strict original right asymptotic is uniform. All endpoint estimates are obtained by uniform expansions at y=1; near y=0 the inner integral grows no faster than y^(−1/2), while the exponential is uniformly suppressed. Hence the positive real tail is strictly negative beyond a uniform fence on the entire parameter box.

The two uniform fences exclude all infinite-phase multiple-root escape at either boundary. Compactness of the remaining joint-zero set implies properness, and finite accumulated phases at t=0 or t=1 are necessarily multiple roots of the analytic extended boundary profile.

## Collision escape crossover for a simple tail root

Integrating S′ gives
`S(s)=C−2K_1 s^(−1/2)−(2/3)K_2 s^(−3/2)+O(s^(−5/2)).`
The finite-part C here is in the regular normalized gauge. At any joint limit z→z_*∈(0,1), t→1 with C_* =0, the far-left tail has one simple root when C>0 nearby and none if C≤0. Put δ=1−t and u=s^(−1/2) along that root. Then
`C=2κ δu[1+o(1)]+(2/3)K_* u³[1+o(1)]; κ=(1−z_*)²/√π; K_*=3(1−z_*)²(1+z_*)/(16√π).`
In particular, `C/δ^(3/2) → λ ∈ (0,∞)` implies `u/√δ → U>0`, the unique positive solution of `2κU+(2/3)K_*U³=λ`. If the ratio tends to zero, `u∼C/(2κδ)`; if it tends to infinity, `u∼[3C/(2K_*)]^(1/3)`. Along the analytic t=1 boundary itself the latter gives the divergent negative phase magnitude proportional to C^(−2/3). This is tail-only, not a statement about existence of any additional bounded-phase zeros.

Exact replay: [symbolic jet checker](verify_pin_boundary_collision_tail_jets.py). Its identities are symbolic rational polynomial certificates; the uniform analytic proof above supplies every tail remainder condition. Predecessor: [open-domain physical properness proof](REAL_PHASE_PROPERNESS.md), used for its corrected jet conventions and the elementary incomplete-exponential transformation; no monotone-density or root-count chart is needed.
