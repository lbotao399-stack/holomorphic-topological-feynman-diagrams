# Older physical minimum fold through t=.892, with strict decreasing ratio

The previously identified older ordinary minimum fold extends from t=.796 through t=.892. Here use J=e^(−λ(t)ξ) F_s with λ(t)=.237−.130t through .886 and λ=.119 for the final chart. This positive multiplier does not alter any zeros or exactly double multiplicities. A nested exact t=.796 seam fence b∈[1.209,1.215], ξ∈[−7.25,−6.48] is contained in both previously certified and new charts and identifies the same literal double zero despite the new weight.

The new chart ranges (t;b;ξ) are:
- [.796,.820]; [1.193,1.216]; [−7.42,−6.40].
- [.820,.832]; [1.186,1.200]; [−7.56,−6.70].
- [.832,.844]; [1.177,1.192]; [−7.68,−6.80].
- [.844,.856]; [1.169,1.184]; [−7.81,−6.94].
- [.856,.862]; [1.165,1.174]; [−7.78,−7.17].
- [.862,.868]; [1.160,1.170]; [−7.88,−7.23].
- [.868,.874]; [1.155,1.166]; [−7.99,−7.33].
- [.874,.880]; [1.150,1.161]; [−8.09,−7.42].
- [.880,.886]; [1.145,1.157]; [−8.25,−7.49].
- [.886,.892]; [1.140,1.151]; [−8.23,−7.62].

Each chart has strictly positive J_ξξ, the first phase derivative strictly negative at the left edge and strictly positive at the right edge, and a unique weighted phase minimum at each fixed b,t. Its height is strictly increasing in b and has strictly opposite signs on ratio edges (one negative interior-phase witness at the lower b, and positive throughout the phase interval at the upper b). This proves a unique ordinary minimum fold inside each chart, with its local two-to-zero negative-phase splitting. The previous convexity + b-monotonicity overlap proof joins all new charts since λ(t) is common at each seam having no change of weight. At the second weight transition t=.886, an independent nested seam [1.146,1.151]×[−8.22,−7.64] is contained in both enclosing boxes; its double zero identifies the same older arc across the new weight.

New additional sign: F_{s,k}>0 across every new chart. Here z=1/b,k=t/(1+t), and F_{s,z}<0 also throughout. At the true double root the phase term in the pin derivative equation vanishes. Thus b'(t)=−F_{s,k} (1+t)^−2 / (−z² F_{s,z})<0 on this entire interval. No ratio turn or critical point of the t-parametrization occurs here. The finite-part sign is C>0 all along the connected older fold: it starts C>0 and cannot hit C=0, since the complete lower constant curve has two simple roots only and the upper constant curve no roots. This still does not give the global real-root count throughout the new strip or outside it.

The replay uses the prior centered q Taylor moments with direct raw-polynomial identity. The variable weight multiplies phase-derivative numerators by positive 1000(1−k) and its square. Local master-binomial coefficients are enclosed by floor and ceiling integer recurrence on 1/S; the sum of widths and the sum of center coefficients are checked before the β integration. The centered exponential coefficients are rounded and their absolute sum validated; each fixed scalar coefficient error remains <1e−20. Remaining Taylor tails are bounded as before with q,q0<.9, |ξ|≤9, |p|≤.7 and a conservative 1e11 norm multiplier. The replay includes ∂k U in the coefficient norm, which stays below 3e7; |∂k(δq x/(1−q0x))|≤20 and |∂z(δq x/(1−q0x))|≤10, so these tails and their required derivatives are dominated by this multiplier. Fixed-point rounding summed in the final fields and required derivatives costs <1e−11, below half the 1e−9 guard. All signs are exact integer Bernstein inequalities; the printed floats are diagnostics.