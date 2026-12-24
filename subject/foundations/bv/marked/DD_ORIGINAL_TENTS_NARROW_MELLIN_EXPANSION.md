# Exact narrow expansion of the two original DD tent responses

Keep the original exterior tents f0=tent_(A/2), g=tent_A and the original even Gaussian exp[−(x1/L)^2] at old1. Work in the same orientation as the established L≥A positivity, for either actual named compensated DD old core. Let v=L/A, let μ_± be the fully native named signed measure in s=(x1/x0)^2, with Mellin moments m_±(p), and let C_{−,±} be the corresponding exact cubic small-ratio coefficient of the [far-ratio expansion](DD_UNCUT_FAR_LOG_RATIO_ENDPOINT_EXPANSIONS.md). Then the complete physical original tent responses satisfy
  K_±(L)= (√π/4)m_±(−1/2) v
           − (3/4)m_±(−1) v²
           + (√π/4) C_{−,±} v³ log(1/v)
           + o(v³ log(1/v)).
Neither signed leading Mellin coefficient is individually determined here. In particular one must not infer its sign from positive equal-ratio density, the L≥A result, or the signs of mixed t slices.

## Exact geometry and convergence

The original physical effective even exterior weight at x=|x0| is (1/(4A))(1−2x/A)(1−x/A) on 0≤x≤A/2 and zero beyond, with the common orientation already fixed. There is no extra exterior prefactor in the displayed K expansion. If O_±(R)=∫exp(−R²s)dμ_±(s), exact substitution x=L R therefore gives
  K_±(L)=(v/2)[∫₀^(1/2v) O_±(R)dR −3v∫₀^(1/2v) R O_±(R)dR +2v²∫₀^(1/2v) R² O_±(R)dR].
The fully integrated signed ratio expansion already proves O_±(R)=(√π/4) C_{−,±}R^(−3)+o(R^(−3)). This uses the actual folded signed density, not absolute Fubini at fixed conductances. Thus the first two displayed integrals may be extended to infinity with errors O(v²) and O(v), respectively. Signed measure absolute Fubini is legitimate **after** the ratio fold: the small-s density is O(s^(1/2)), so both inverse powers s^(−1/2) and s^(−1) are integrable there; at ∞ the signed measure has finite variation and the weights decrease. Hence
  ∫₀∞ O_±(R)dR=(√π/2)m_±(−1/2),
  ∫₀∞ R O_±(R)dR=(1/2)m_±(−1).
The third truncated integral is (√π/4) C_{−,±} log(1/v)+o(log(1/v)), by the actual asymptotic and an integrable fixed compact range. Inserting these proves the expansion and its exact coefficients. No unresolved raw ratio moment is smuggled through the real integral: at p=−1 the bare fixed-time unfurled absolute ratio can indeed diverge logarithmically near x=0, and it is the established sign-paired density bound that makes the stated signed pushforward moment finite.

## Consequences that do not presume an individual moment sign

The old responses of the two actual DD labels are E−2J and E+2J, so their order-v coefficients sum to (√π/2) times the **active** m_E(−1/2), which is strictly positive. The active ratio measure is strictly positive after pairing h with 1/h for every nonnegative separately even ratio test; its inverse moment is finite by folded density domination and positive. Thus at least one of the two fixed physical original tent labels has a strictly positive asymptotically narrow response, and in fact one leading coefficient is at least the strictly positive projected coefficient (√π/4)m_E(−1/2). This is a label alternative; it does not pick one label or prove both positive.

For either particular named label, a strictly negative m_±(−1/2) would force at least one actual finite-width zero between a narrow width and the certified positive L=A endpoint by continuity. If that moment vanishes, a strictly positive m_±(−1) would still force such a zero; if both vanish, a strictly negative C_{−,±} would force it. No one of these sufficient sign conditions is asserted here. The other way around, positivity of both leading inverse moments would only certify both sufficiently narrow ends, not preclude intermediate zeros. This identifies the exact needed scalar comparisons; it is not a claimed crossover.

All coefficients here are defined by convergent actual signed-ratio measures.
