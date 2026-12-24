# Direct finite active-mass certificate reaches L/A=11/64 and 1/8

For the original fully uncut physical DD compensated labels, with their original positive exterior tents and finite Gaussian profile, E−2J is positive for every 0<L/A≤11/64 (.171875), and E+2J is positive for every 0<L/A≤1/8 (.125). This is a direct finite-profile inequality and not asymptotic sign extrapolation. The separately certified broad regions remain L/A≥1/2 and ≥7/20, respectively, leaving a gap for each label.

## Exact comparison across widths

Write d=L/A and normalize the exterior tent mass to one. On physical absolute ratio w, its normalized marker is
  G_d(w)=(24/5)∫₀^(1/2) (1−2x)(1−x)exp[−(w x/d)^2]dx.
Its quotient G_d(w)/d is decreasing in d, by substitution s=wx/d and monotonicity of the taper (extended by zero beyond x=1/2). Active ratio density is positive, so E(d)/d≥E(d0)/d0 for all d≤d0. The adverse mixed part /d is bounded above for all d by (12/5)√π times its directional inverse-moment envelope β; apply G_d(w)/d≤ (12/5)√π/w. Use β<.007991 (minus) or <.008715 (plus) from the staged exact angle/phase bounds. Since π<22/7<(1773/1000)^2, the multiplicative factor is <21276/5000. Therefore any finite lower E(d0)>2 d0 (21276/5000)β gives an entire initial width interval.

## Fully directed lower on the actual finite marker

Use the h-paired active signed-ratio chart and exact positive Beta segment representation in DD_PHYSICAL_POINTWISE_ACTIVE_BETA_SEGMENT_MINORANT.md. The direct angle z≥0 factors the compensated ear by Δk=(1−h)(1−z²), then its remaining radial integral by (1−z²). On z≤0 (use c=−z), for each outer ear v=1 or c, split the paired difference as W_v(k1)(1/k1−1/k2)+(W_v(k1)−W_v(k2))/k2, whose two positive expansions have exponents 1/2 and 3/2. The direct positive expansion exponent is 5/2. Retain all terms through total binomial degree 36. The Beta coefficient integrated in U is exactly 4 B(4+m+i,3/2+j−i) for exponent parameter m=0,1,2, and all coefficients are positive; the routine computes them by integer recurrence with outward-rounded binary arithmetic. The segment integral in k is evaluated as (k2−k1)/(i+1) times the finite positive monomial sum in 1−ak1 and 1−ak2, so no unstable subtraction of close powers occurs. In h use h=u², with square-domain factor (5/(6π))u²(1−h²)/(1+h)^4. Integrate using exactly 128² dyadic lower rectangles in u,c for each of the direct and reciprocal terms.

For each angle bin use the highest physical w to get a lower marker. Approximate its x integral by right endpoints of 96 uniform subintervals, because tent times exponential is nonnegative and decreasing in x. The exponential lower is exactly (1−a/256)^256 when 0≤a=(wx/d)^2<256, or zero otherwise, verified by log(1−y)≤−y and evaluated with eight directed squarings. This uses no empirical quadrature; all discarded tails or series terms are positive in the active lower.

The executable obtains E(11/64)>.011915 and E(1/8)>.009343 (actual binary lower outputs about .0119156156814 and .00934366344989). Exact integer comparisons to the two mixed thresholds prove the claimed signs. Multiplying by the original physical exterior mass 5/48 preserves all signs.


[Exact replay](DD_ORIGINAL_TENTS_FINITE_ACTIVE_BETA_CERTIFICATE_REPLAY.js).
