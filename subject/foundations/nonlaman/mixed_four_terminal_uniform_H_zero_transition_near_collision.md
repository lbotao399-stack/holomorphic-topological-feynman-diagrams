# Uniform original-source zero transition at pin collision

Use b=b_original/a, t=b_original/c_original, ε=1−t, and canonical real phase ξ of the actual normalized matched source H. In a fixed b neighborhood of b_C, for ε>0 sufficiently small, the exact transition for **real zeros of the original H** is the constant-channel curve itself. There is an analytic b_*(1−ε) with b_*(1)=b_C such that there is precisely one simple real zero when b<b_*(t), and none when b≥b_*(t). No finite zero survives on the curve. The leading shift is
b_*(1−ε)=b_C+γ ε+O(ε²),  γ=F_t/F_b at (b_C,1),   11.3447969452<γ<11.3447969454,
where F=m(q)−r. This is a near-collision statement and does not identify the directly coincident-pin h germ.

## Exclusion of any other finite source zero, uniformly in both pins

Use mathcalH, mathcalC, K1,K2 from the original-source near-collision analysis, so H differs from mathcalH only by a positive ξ-independent normalization. The actual limit at (b_C,1) is strictly negative at every finite ξ, because its ordinary integrable decreasing density has initial value zero. Fix a sufficiently remote negative-phase threshold and a remote positive threshold. On the intervening compact phase interval, strict negativity persists uniformly for b near b_C and ε small by local uniform convergence. The positive tail is uniformly negative by its two negative leading contributions e^s(ε s^(3/2) and s^(-1/2)); the remainder relative to their sum is O(ε+1/s).

For the entire remote negative tail put s=−ξ, y=s^(-1/2). The exact normalized expansion is
J(b,t,y)=s mathcalH(b,t,−s)=mathcalC(b,t)−ε K1(b,t)y−K2(b)y³+O(ε y³+y⁵),
∂yJ=−ε K1(b,t)−3K2(b)y²+O(ε y²+y⁴).
The two K coefficients are continuous positive in this neighborhood. Choose a fixed sufficiently small cutoff y0 so that ∂yJ<0 for all 0<y≤y0 and all nearby parameters, including ε=0. At y=0 the value is mathcalC; at y=y0 the value is negative by compact convergence. Thus there is exactly one simple zero in this tail iff mathcalC>0, and none if mathcalC≤0. The compact and positive-tail sign estimates eliminate all others. In particular even at mathematical C=0, the finite phase J has strict negative sign; only the formal endpoint y=0 has zero value.

## Threshold shift and its certified coefficient

Near (b_C,1) the known sign identity gives mathcalC=P(b,t)F with P>0 smooth (the B<0 branch), F=m(q)−r, q=(b+1)t/[b(1+t)]. At the critical endpoint both F_b and F_t are strictly negative. The implicit-function theorem gives a unique analytic graph b_*(t), and F>0 precisely to its lower-b side locally. Differentiating the graph gives the stated expansion in ε. For a numerical-free enclosure of γ, collision has r=b/(b+1) and
r_t=b(4b²+b+1)/[2(b−1)(b+1)²],
F_b=−m_q/(2b²)−1/(b+1)²,
F_t=(b+1)m_q/(4b)−r_t.
The exact replay verifies the rational r_t identity from the finite-part polynomials and evaluates m_q by positive series and derivative tails using the certified b_C bracket. Propagating rational intervals gives the displayed γ enclosure; it does not rely on a numerical elliptic solver.

## Two-scale escape approaching the shifted curve

Let δ=b_*(t)−b>0 and take ε,δ→0. Define D=−∂b mathcalC(b_C,1)>0 and K1c=K1(b_C,1), K2c=K2(b_C). Then mathcalC=Dδ(1+o(1)), uniformly along approaches, by the smooth derivative transverse to the curve. The unique zero has y→0 and satisfies
Dδ=(1+o(1))[ε K1c y+K2c y³].
Indeed the uniform remainder ε y³+y⁵ is smaller than the sum of the two positive leading terms, and the exact coefficients tend to their collision values.

- If δ/ε^(3/2)→λ∈(0,∞), then y/√ε→z_λ, the unique positive solution of K1c z_λ+K2c z_λ³=Dλ. Consequently ε|ξ_zero|→z_λ^(−2).
- If δ≪ε^(3/2), the linear term prevails, so |ξ_zero|∼(ε K1c/(Dδ))².
- If δ≫ε^(3/2), the cubic term prevails, so |ξ_zero|∼(K2c/(Dδ))^(2/3). In particular fixed b=b_C gives δ∼γ ε and recovers the ε^(-2/3) law.

These balances follow by dividing the positive root equation by ε^(3/2) and, in the resulting scalar z equation, taking its small, finite, or large limit. None introduces a separate zero or analytic branch, since the global-in-phase uniform exclusion has already been proved in this pin neighborhood.
