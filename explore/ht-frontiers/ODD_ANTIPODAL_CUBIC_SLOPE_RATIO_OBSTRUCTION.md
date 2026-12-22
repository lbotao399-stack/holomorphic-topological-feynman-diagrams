# A finite-scale slope-ratio obstruction to cubic tuning

Use the physical odd antipodal boundary-origin tree with exactly one exposed direct attachment. Let inactive slopes have exact K₁ balance and both signs, possibly with zero slopes. Write S_g=Σ α_i g_i, A=Σ α_i, u_i=√(1+m_i²),
m=S_positive |m_i|=S_negative |m_i|>0,
n=Σ_negative α_i, N=m/n, P=max_positive m_i, R=P/N.
In these symbols N is a negative mean magnitude, not the terminal number. This note proves a finite-scale geometric obstruction for arbitrary distinct inactive pins (no grouping of negative levels required):
K₁=K₃=0 forces
**P/N > √(n²+6n+5)−n.**
In particular a whole physically plausible low-count configuration region cannot be tuned to a leading logarithm even before analyzing its fifth coefficient.

## Exact cubic lower bound from the sign groups

The exact normalized cubic identity on balance is
(A)_3 K₃ = (A+2)S_u + (S_(m²)−2S_(um))S_u + 2S_(um²)−3S_(m³).
This is the finite Dirichlet moment formula from the finite Dirichlet angular moments, not a homogeneous approximation. Indeed, writing \(U=\sum_i u_i \xi_i\), \(V=\sum_i m_i\xi_i\) for the Dirichlet-weighted variables, the cubic term is \(E[-VU^2+V^2U-V^3/2]\) and the lower linear term is \(E[U]/(A+1)\) on balance. The Dirichlet third-moment identity and \(u_i^2=1+m_i^2\) give exactly the displayed sums. The cubic letter m_i inside S is a slope; m without index is the common weighted magnitude above.

For any x≥0 the negative-group contribution to S_(m²)−2S_(um) is f_−(x)=x²+2x√(1+x²). It is convex: g(x)=x√(1+x²) satisfies g″(x)=x(3+2x²)/(1+x²)^(3/2)≥0. Jensen within the negative group thus bounds its contribution from below by n f_−(N)=m[N+2√(1+N²)]. On a positive slope t, factor its contribution as t⋅[t−2√(1+t²)]. The bracket is concave in t≥0, so its minimum on [0,P] is at an endpoint, namely min(−2,P−2√(1+P²)). Summing the positive first mass m gives
S_(m²)−2S_(um) ≥ m min(N+2√(1+N²)−2, P+N−2[√(1+P²)−√(1+N²)]).
The first entry is at least N. If P≥N, the second is at least 3N−P by the 1-Lipschitz property; if P<N, it is already at least N. Hence for 0<R≤3,
S_(m²)−2S_(um) ≥ m N min(1,3−R)≥0.
For the final cubic term, u_i≥|m_i| yields 2u_i m_i²−3m_i³≥−m_i³ on positive slopes and ≥5|m_i|³ on negative slopes. The positive third mass is at most P² m, and the negative third mass is at least n N³=m N² by Jensen. Therefore 2S_(um²)−3S_(m³)≥m N²(5−R²). Finally S_u≥2m. Combining while the middle sign is nonnegative gives
(A)_3 K₃ ≥ (A+2)S_u + m N²[5−R²+2n min(1,3−R)].
For R≤2 the bracket is positive. For 2<R≤3 it is 5+6n−2nR−R², nonnegative up through R_*(n)=√(n²+6n+5)−n (which lies strictly between √5 and 3). The first term is strictly positive, including at equality in the bracket. Thus no cubic tune exists up through R_*(n). The case R>3 already satisfies the stated necessary inequality. If all slopes vanish there is trivially K₃=1/(A+1)>0, and exact balance with only one nonzero sign is impossible.

## Concrete bounded-ratio N15 region

For N15, A=7. Let p=Σ_positive α_i≥2 and assume the actual positive slopes have upper spread
P ≤ C_* (m/p),    C_*=2(√60−5)/5 > 1.
This is an almost ten-percent allowance above their weighted mean and does not restrict the placement/spread of the negative slopes. Since n≤5 and R_*(n)/n=√(1+6/n+5/n²)−1 decreases in n, one has p R_*(n)/n≥2R_*(5)/5=C_*. Therefore P/N≤R_*(n) and the balanced cubic condition is impossible throughout this entire region, even for fully distinct physical pins and every finite slope scale. This includes but is not limited to an exactly common positive level of total shape at least two; no common level assumption is needed. It is complementary to the earlier small absolute spread bound and the negative-cluster certificates, since negative levels may be arbitrarily separated and no upper bound on their magnitudes is imposed here.

For N15 in the [single-direct-exposure antipodal boundary regime](ODD_ANTIPODAL_THREE_GROUP_CUBIC_THRESHOLD.md), failure of K₃=0 after balance leaves a preceding physical pole; the nonzero odd physical ℓ and direct chord do not remove it. This excludes leading logs in the stated region without a claim about high-skew positive configurations, arbitrary N15, different spectral geometries, or differential rank.
