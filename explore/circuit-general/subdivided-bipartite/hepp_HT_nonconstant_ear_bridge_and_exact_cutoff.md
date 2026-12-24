# Nonconstant HT ear profiles: exact bridge and cutoff correction

Use the same flat constant-coefficient HT complex and oriented kernel composition as the nested-chain note. Let the scalar heat operator have kernel H_t for the flat metric. Write Q*=sum_i ι_i L_i, where each L_i is its signed first-order constant differential component. Put P_t=Q* H_t. For fixed exterior form ω and smooth scalar f of at most polynomial growth (also Schwartz f is fine), insert left multiplication by fω between two oriented arms. No Fourier or momentum-space assumptions are needed.

## Exact noncommuting bridge

Put R=a+b, r=x−y, m=(b x+a y)/R, τ=ab/R, and let fτ=H_τ f be heat evolution as a scalar function with the same metric. The Gaussian bridge integration over w gives
∫ H_a(x−w) f(w) H_b(w−y) dw = H_R(r) fτ(m).
Indeed the Gaussian in w has mean m and heat time τ; the rest is H_R. On the orientation x ← w ← y, the signed derivative on the first arm acts as L_i^x, while the second arm acts as L_j^w on H_b(w−y) and is therefore −L_j^y. Both derivatives can be taken after the w integral, so the exact kernel is
Σ_{ij} ι_i M_ω ι_j (L_i^r+(b/R)L_i^m)(L_j^r−(a/R)L_j^m)[H_R(r) fτ(m)].
Here M_ω is left wedge multiplication and the subscripted r,m derivatives keep the other coordinate fixed. This has an rr piece proportional to fτ·L_i L_j H_R, an rm piece −(a/R)(L_i H_R)(L_j fτ), an mr piece +(b/R)(L_j H_R)(L_i fτ), and an mm piece −(ab/R²)H_R·L_i L_j fτ, in the displayed exterior order. This is an explicit replacement for the invalid step of commuting the profile through H_a. It also recovers the constant-form signed identity: only rr remains when f is constant.

## Scalar obstruction: an explicit physical-kernel tensor component

For ω=1, rr and mm separately vanish because they contract a symmetric Hessian with the antisymmetric product ι_iι_j. Exchanging i,j in rm cancels its minus sign against the exterior exchange, so the surviving kernel is exactly
Σ_{ij} ι_iι_j (L_i fτ)(m) (L_j H_R)(r).
Thus a constant scalar join is zero, and a nonconstant scalar join is not zero in general. The obstruction vanishes precisely at positions where the two gradient covectors in the HT contraction symbol are dependent (for the full exterior operator without projection). It always vanishes at HT exterior rank one. An exterior-degree-appropriate external coefficient would still need to be supplied by any actual gauge vertex; this scalar insertion is a kernel-level counterexample, not an undeformed gauge interaction.

For one holomorphic and one real topological direction, choose unit flat heat coordinates z=x_1+i x_2 and u, with L_1=−2∂_z and L_2=−∂_u on the two test components. Let f=Re(z) u², choose r purely along u with displacement ρ>0, and take both endpoint holomorphic coordinates zero. Gaussian scalar evolution gives fτ=Re(z)(u²+2τ). In the ordered exterior input d\bar z∧du, the only nonzero component is the 1,2 term and its value is
[ρ/(2R)] H_R(r) [m_u²+2τ].
The two minus signs are L_1 fτ=−(m_u²+2τ) and ι_1ι_2(d\bar z∧du)=−1; L_2 H_R=+ρ H_R/(2R). This yields a fully explicit nonzero mixed HT propagator-kernel example at positive times.

For equal arm boxes a,b∈[ε,L], at fixed R∈(2ε,2L) let p=a/R. Its interval is centered at 1/2 with half-width d=min(1/2−ε/R,L/R−1/2). The measure is R dp dR. Write u0=(x_u+y_u)/2. The normalized box average of the bracket is exactly
u0²+R/2+(ρ²−2R)d²/3.
The actual R density of this component is that expression times 2R d·ρ H_R(r)/(2R); the midpoint approximation omits (ρ²−2R)d²/3. Choosing ρ²>4L makes that omitted term strictly positive at every interior R, so the full finite-cutoff R integral cannot restore midpoint agreement by cancellation. In particular this is an exact noncommutation and cutoff counterexample, not a claim that generic nonconstant profiles integrate to elementary constants.

The full time integrals are also explicit finite sums rather than just strict inequalities. For this three-real-dimensional example let A=ρ²/4. Multiply (4π)^(-3/2)ρ by the integral of R^(-3/2)exp(−A/R) times the Laurent polynomial d[u0²+R/2+(ρ²−2R)d²/3]. On [2ε,ε+L], put d=1/2−ε/R; on [ε+L,2L], put d=L/R−1/2. For each Laurent term c R^j on a subinterval [U,V], its exact contribution before the common prefactor is c A^(j−1/2)[Γ(1/2−j,A/V)−Γ(1/2−j,A/U)]. This representation is valid for all integer j because A/V>0. The indices are half-integers, so the incomplete gamma recurrence reduces everything to exponentials, algebraic factors, and erfc. The cutoff kernel is therefore completely calculable for this nonconstant profile.
