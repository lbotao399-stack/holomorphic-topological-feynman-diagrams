# Smooth nonmonotone width profiles reverse the compensated DD/NN comparison

Scope: this is the same two-label averaged rank-five active projection, with no exterior switch, no named-DD conclusion, and no sign claim for an independent Schwinger shape profile. The prior monotone-profile hypothesis is substantive. Even smooth, nonnegative, compactly supported, height-one profiles flat at the origin can give DD > NN.

Use the folded ratio densities F_N(t), F_D(t), t=u/v, so that the respective coefficients for an even old-terminal profile b are ∫ F_i(t)b(R/t)dt. The broad-width calculation gave F_i(t)=L_i t+o(t) at zero, where L_N=80/2079 and L_D=40/693=3L_N/2. For clarity, these are slopes of the densities, not integrated DD/NN coefficients: the NN bracket at u=tv tends, after division by t, to 2v f'(v), whereas the DD bracket tends to 2f(v) and its sinh supplies 2(1−h)tv². The Jacobian v and the common Gaussian yield respectively v²f'(v) and v³f(v) after removing the numerical factors; the squared Gaussian variable plus Gamma variable beta split gives 2c0 I_N·2B(3/2,5) and 4c0 I_D·10B(5/2,4), I_D=(2/5)I_N. Therefore L_D/L_N=2(2/5)·5·(3/2)/4=3/2.

Choose even smooth χ between zero and one, equal to one around zero and supported in [−1,1]. Choose smooth nonzero φ between zero and one supported strictly in (1,2). For M>2 set b_M(s)=χ(M³s)+φ(|s|/M). The supports are disjoint, so 0≤b_M≤1 and b_M is smooth, compactly supported, and identically one near zero. For any fixed positive R, substitution t=R/(Mx) gives the shell contribution
  ∫ F_i(t) φ(R/(Mt))dt = (R²/M²) [L_i∫_1^2 φ(x)x^(−3)dx + o(1)].
This estimate is uniform for R in any compact subinterval of (0,∞).

The central cap contributes O(M^(−3)), uniformly on the same compact subinterval: it is supported at t≥RM³ and F_i(t)=O(t^(−2)) for t≥2. To check this last estimate directly from the fold, instead take v=u/t and Jacobian u/t². For t≥2, the Gaussian times either hyperbolic factor is bounded by exp(−(u−v)²)≤exp(−u²/4), both f brackets are bounded by two, and the h/p weights have finite total mass. This proves the claimed tail envelope independently of narrow-profile expansions.

It follows that D_{b_M}(R)/N_{b_M}(R)→3/2, with both coefficients positive and with the convergence uniform on positive compact R intervals. In particular, one fixed sufficiently large M gives the strict reversed inequality simultaneously throughout any specified positive compact R interval. For complete averaged amplitudes with a common nonnegative outer weight supported on a compact annulus away from x=0 and fixed L, integrate the same uniform expansions: the ratio also tends to 3/2, since the common positive factor is ∫W(x)(x/L)²dx. No centered-outer-weight or named-label conclusion is needed.

Even without the cap construction, F_D−F_N is positive near t=0 and has negative total integral (D(0)=N(0)/2), so positivity of the profile cannot give a measure-level DD≤NN inequality. The compact cap-and-shell construction shows this obstruction persists after the natural smoothness and peak-at-origin normalizations.

## Centered physical outer markers also reverse

The annular restriction above can be removed when W is bounded and nonnegative on 0≤x≤A, is not zero almost everywhere, and L>0 is fixed. The remote-shell estimate actually has an error bounded by o(1)R²/M² uniformly over 0<R≤A/L: in its substitution the argument of F_i(t)/t never exceeds A/(LM). At R=0 the shell is identically zero, consistent with this weighted bound. For the central cap, split the x integral at 2L/M³. Below that point the total folded mass bounds the coefficient and contributes O(M^(−3)); above it the tail bound gives O(L/(M³x)) and contributes O(M^(−3)log M). This is o(M^(−2)) even if W(0)>0, so the complete physical averaged ratio again converges to 3/2. Thus the reversal also survives the commonly used bounded centered tent outer weight. The result still concerns a nonmonotone *old-terminal* profile, not a nonmonotone exterior marker.

The [sharp density bound](SIMPLE_RANK5_DENSITY_SHARP_BOUND.md) shows that the limit 3/2 cannot be exceeded, even though the monotone bound 1 is exceeded by these smooth profiles.
