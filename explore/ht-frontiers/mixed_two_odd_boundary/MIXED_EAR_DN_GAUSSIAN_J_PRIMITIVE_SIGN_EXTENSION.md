# Signed primitive extends negative J through b=1/100

Keep fixed a=−1 and the physical Gaussian, and the normalizations in MIXED_EAR_DN_GAUSSIAN_J_SIGNED_ANGULAR_EXTENSION.md. For every 0<b≤1/100,
\[
j(b)<-\mathcal B_1(b)/20.
\]
The requested additional bin [1/400,1/100] contributes at most −7/9600000, in the same normalized J units. This is not an estimate on J beyond the displayed bin.

Rescale L=bλ/w also in the primitive (no change to the physical signed rays). Put k=(1+λ)^−4, E=exp(−4bλ), Q=L/(L+d), g_±=hbar_L(μ_±)/√L. The original factor a=−1 gives
\[
Pflat=-\frac bw\int k F^3[(1-w)g_++(1+w)E g_-]\,d\theta\,d\lambda .
\]
At equality the common radial attenuation has zero derivative, as justified by domination on the rescaled integral (λ times k remains integrable after the angular bound); the phase E is fixed. Subtracting the signed derivative and adding half the value gives
\[
-\dot Pflat+\tfrac12Pflat=b\int kF^3[-g_++2E(\dot g_--g_-)]\,d\theta\,d\lambda .
\]
Here dot differentiates at fixed b,λ. At equality,
\[
\dot g_-=\tfrac Q2 g_- + Q(1-Q)\frac{\mu_-^3}{\sqrt{L+d}}\int_0^1 t^2 e^{-Q\mu_-^2t^2}dt
-\frac{\theta}{\sqrt{L+d}}e^{-Q\mu_-^2}.
\]
Indeed use the physical primitive g(μ)=μ/√(L+d)∫₀¹e^(-Qμ²t²)dt, then distinguish the mean derivative (the endpoint Gaussian) and Q′=−Q(1−Q).

For μ_-=1−2θ≥0, the middle term is no larger than Q(1−Q)μ_-² g_-≤g_-/4; Q/2≤1/2, so dot g_-−g_-≤0. For μ_-<0 the first and middle terms are nonpositive and the last is nonpositive, so dot g_-−g_-≤|g_-|≤(2θ−1)/√d. The plus g_+≥0 everywhere. Dropping only terms that improve the upper and using E≤1 and F³≤27/8 leaves
\[
-\dot Pflat+Pflat/2\le b\,\frac{2(27/8)}{3}\int_{1/2}^1
\frac{2\theta-1}{\sqrt{\theta(1-\theta)}}d\theta=\tfrac94 b.
\]
The angular integral equals 1 by differentiating √d. Dominated differentiation of the remaining smooth terms follows from fixed b, |g_±|≤C/√d locally in w, and the same bound for dot g_±.

Combine the already verified Dflat>1/5, dot Dflat≤√b/4, and U>0 (from |Pflat|≤4b). Thus dot U−U/2<−1/10+√b/4+9b/4≤−21/400<−1/20. The relative shape inequality gives the signed j bound; there is no log counterterm on b<1. Finally integrate B_1≥√b/40, so the added bin contribution is at most −(1/1200)[(1/100)^(3/2)−(1/400)^(3/2)]=−7/9600000.