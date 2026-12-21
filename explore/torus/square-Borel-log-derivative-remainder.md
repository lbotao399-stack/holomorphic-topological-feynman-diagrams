# Subleading Borel profile and logarithmic radial derivative at the four square rays

Keep R=π/√2, N=2J+1+t with J odd and 0≤t≤3, and s_J=(-1)^((J−1)/2). The normalized coefficients have the stronger expansion
R^N d_N/N! = s_J [K_t + M_t/N²] + O(N⁻³),
M=(0,−π²sinhπ, √2π²coshπ, −π²sinhπ).
In particular the t=2 cancellation stops at this order and its leading N⁻² profile is nonzero.

Let G(z)=B(Rz)−z³(K₀+K₁z+K₂z²+K₃z³)/(1+z⁴), the continuous remainder after subtracting the rational model. At each z_*^4=−1 its radial derivative has a genuine logarithmic divergence:
d/dx G(x z_*) = −z_*³[M₀+M₁z_*+M₂z_*²+M₃z_*³] log(1−x)/4 + O(1),  x↑1.
All four coefficients are nonzero. No analytic continuation through the boundary or Borel summability is inferred.

Algebra for the second order. Put j=J−r with r even, L=t+2r and P=N−1=2J+t. In the dominant null pole, factor A(u)/A(0)=1+a₁u+a₂u²+…, with a₁=−5+i and a₂=16−6i. To check a₂ directly, this ratio is (1+n u)/[(1+2u)²(1+d u+e u²)], n=(7+i)/5, d=(12−4i)/5, e=(8−6i)/5. The exact factorial factor R₀=(P−L)(P−L+1)/[P(P+1)] expands to 1−2L/P+L(L+1)/P². The next two Taylor-factor ratios are −a₁L/[2(P−1)] and a₂L(L−1)/[4(P−1)(P−2)]. Multiplying, the P⁻² coefficient before phase projection is L²(1+a₁+a₂/4)+L(1−a₁/2−a₂/4) = −iL²/2+(−1/2+i)L. The normalized pole phase is 1−i; multiplication and taking the real part leave exactly −L(L−1)/2. The first-order real part vanishes as before. Since r even makes z₀^{2r} real for z₀=π(1−i), the new scalar profile at residue t is −(1/2) ReΣ_{r≥0} z₀^{2r}/(t+2r−2)!, interpreting negative factorials as zero. This equals −F_{t−2}/2. In addition to the earlier F₀,F₁, the needed F_−2=Re(z₀² cosh z₀)=0 and F_−1=Re(z₀ sinh z₀)=−π sinhπ. Multiplying by unchanged prefactor (2/π)R^{t+1}(−2)^t gives M_t as listed. Replacing P⁻² by N⁻² changes only O(N⁻³).

Uniform error. Retaining h≤2 Taylor decrements leaves h≥3 with the exact falling-factor ratio (L)_h/(P−1)_h. Extract the first three factors to gain O((L+1)^3/J³) for r≤J/2, and bound the rest by binom(L−3,h−3); the analytic A coefficient bound then sums against C^L/L!. Rational-factor expansions through second order have the same summable O(J⁻³) bound. Subdominant pole and nonshortest shell still decay exponentially for j≥J/2; tails r>J/2 are superfactorially bounded. This justifies the termwise expansion and leaves an absolute summable derivative contribution from the coefficient O(N⁻³).

Radial derivative. For N=4h+3+t and z_*^4=−1, s_J z_*^N=z_*^(3+t). Then Σ_{h≥0}x^(4h+3+t−1)/(4h+3+t)=−log(1−x)/4+O(1), by separating the harmonic series of x^4. The polynomial factor is π² z_*³[√2 coshπ z_*²−sinhπ(z_*+z_*³)]. For z_*=e^(iπ/4), the bracket is i√2 e^−π; for e^(3iπ/4) it is −i√2 e^π; the other two are conjugate. Hence the derivative logarithm is nonzero on all four rays despite continuity of the remainder itself.
