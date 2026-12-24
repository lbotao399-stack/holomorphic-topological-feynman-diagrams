# Exact nominal zero-phase equality and actual shifted threshold
Set ε=η−1/6→0+, r=r_ε exact born limiting positive root, and L_0=4exp(γ−8/3), nominal ratio for finite matched zero at ξ=0. In the band δ/(L_0r)∈[1/2,2], there is a unique actual zero-phase threshold δ_0 with
log[δ_0/(L_0r)] = (θ_0+o(1))r/ε²,    θ_0=(4−13L_0)/216<0.
More precisely δ=L_0r exp(θ r/ε²) for bounded fixed θ gives the simple physical near-zero root
ξ_small=−5(θ−θ_0) r/ε²+o(r/ε²).
Thus at exact nominal equality δ=L_0r the small root is strictly on the negative side; the already proved positive-phase bridge leaves exactly the one persistent old positive root along this nominal path. No claim about all negative roots or finer sign at θ=θ_0 itself.

## Sharper zero-phase layer expansion
Put y=1−x, a=η+1/2, q=1−aδ+ηδ²/2, h=(1−q)/q, B=(2η+1)(1−6η)/2=−6aε. At ξ=0 only the pinned U0 integral contributes. Write U0/δ²=V(y)+δ T(y)+O(δ²) as fixed polynomials in y, with V(0)=0, V′(0)=B; write V2 for its y² coefficient, T0,T1 for T's constant and linear coefficients. Factor the exact weight:
πG(0)/δ² = q^−3/2 ∫₀¹ y^−1/2(y+h)^−3/2 (1−y)^−1/2[U0/δ²]dy.
Expand the final factor into its first three Taylor coefficients c0,c1,c2 at y=0 plus remainder. Uniformly, c0=δ T0+O(δ²), c1=B+δ(T1+T0/2)+O(δ²), c2=V2+B/2+O(δ). For kernel moments J_m=∫ y^(m−1/2)(y+h)^−3/2,
J0=2/[h√(1+h)],
J1=2 asinh(1/√h)−2/√(1+h)=log(4/h)−2+O(h),
J2=1−(3/2)h log(1/h)+O(h).
The last identity follows by differentiating: J2′=−(3/2)∫y^(3/2)(y+h)^−5/2=−(3/2)log(1/h)+O(1), and J2(0)=1. The Taylor remainder is O(y³) near zero, integrable with its intrinsic (1−y)^−1/2 possible singularity near one, and its h derivative integral is bounded. Thus it contributes its leading finite residual plus O(δ), also after one log-δ derivative of the error. The same derivative precision holds for the listed exact or differentiated moment remainders. Also h=aδ+O(δ²), q^−3/2=1+(3/2)aδ+O(δ²).

The leading finite residual is exactly the previously proved matched formula at ξ=0 (same leading finite parts). Collecting the new logarithmic coefficients therefore gives
πG(0)/δ² = 6η(1−2η)+B[log(1/(aδ))+log4−2+K(0)] + δ C(η) log(1/δ)+O(δ),
C(η)=T1+T0/2−(3/2)a(V2+B/2)+(3/2)aB.
This is uniform in η near 1/6, with the differentiated remainder O(δ). The exact pinned coefficient replay verifies at η=1/6 that V2=46/3, T0=−4/9, T1=17, hence C=13/9.

## Drift, sign and very small phase displacement
From the refined limiting root identity, log(1/(ar))+log4−2−γ=g/ε+(1/54+o(1))r/ε², g=η(1−2η)/a. Since log L_0=γ+K(0), the contact term cancels exactly against Bg/ε. At δ=L_0 r exp(θ r/ε²), the excess −θ r/ε² multiplies B~−4ε, the refined limiting-root term contributes −(2/27+o(1))r/ε, and δ C log(1/δ)=(13 L_0/54+o(1))r/ε by log(1/δ)∼1/(6ε). Hence
πG(0)/δ² = [4θ+(13L_0−4)/54+o(1)]r/ε.
The exact differentiated formula yields ∂_(logδ)[πG(0)/δ²]=−B+O(δ log(1/δ))>0 throughout the ratio band; opposite θ face signs imply existence and uniqueness of the shifted δ_0. Its shift is negative since γ≥1−log2 implies L_0≥2 exp(−5/3)>4/13 (use e<3 and 3^5<(13/2)^3).

For near-zero phase, the earlier uniform matched C¹ convergence applies and K′(0)=−(1/2)∫₀¹ x^(3/2) dx=−1/5, since R′_0(x)=(x−1)/2. Thus the physical normalized amplitude A(ξ)=πG(ξ)/δ² has ∂_ξ A=(4/5+o(1))ε around ξ→0 on these paths, and has a unique nearby phase zero by the transverse matched profile. Mean value with the above A(0) gives the stated displacement and strict negative sign at nominal equality. The positive-phase bridge and persistence theorem isolate the old root elsewhere on ξ>0, so no unproved overall root census is used.

## Exact pinned coefficient replay
Takes scaled_u.json only. Independent exact replay passed.
Run [the exact replay](check_zero.py) as described in [the audit index](README.md).
