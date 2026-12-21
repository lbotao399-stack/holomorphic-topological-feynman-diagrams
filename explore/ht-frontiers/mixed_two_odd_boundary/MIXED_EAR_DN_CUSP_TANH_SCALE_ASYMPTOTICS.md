# Exact scale dependence of the competing-DN cusp for tanh ear markers

This concerns only the **leading small-ratio cusp coefficient** already proved in MIXED_EAR_DN_EQUAL_EXACT_CUSP_MASTER.md. It is not a statement about an all-ratio amplitude. Use x=|x0|>0, λ=x/B, and let c_B(x) be the positive active-oriented cusp coefficient after multiplying the old folded density by x, so that x F_DN(w;x)=c_B(x)w+o(w). The probability master from that result is
  c_B(x)=(1/40) E sech²(λ Z),
  Z=1−θ+√[θ(1−θ)/(U T)] Y,
where the independent variables are θ uniform on [0,1], U~Beta(1/2,11/2), T~unit exponential, and Y with normalized density exp(−y²)/√π.

The two exact marker-scale limits are
  c_B(x) = 1/40 − (16 ζ(3)/(45π²)) λ + (1/24) λ² log(1/λ) + O(λ²)       (λ↓0),
  c_B(x) ~ (13/1008) λ^(−1)                                               (λ→∞).
For every B>0 a direct finite-scale pair of conservative bounds is
  2^(-28) min(1,B/x) ≤ c_B(x) ≤ min(1/40, (64/3465) B/x).
These bounds and expansions depend only on λ and accordingly hold uniformly in the appropriate scale limit for x restricted to a fixed compact positive band.

## Tail expansion of the probability master

Write M=1−θ, A=θ(1−θ)Y², B0=B(1/2,11/2)=63π/256. Conditional on θ and A, the noise X=Z−M has symmetric sign and |X|=√(A/(UT)), as the sign of Y is independent of Y². Put
  L(a)=E_U[1−exp(−a/U)].
Then the exact small-a expansion is
  L(a)=(2√π/B0)√a−10a+O(a^(3/2)).
Indeed start with the integral against u^(-1/2)(1−u)^(9/2)/B0 on 0<u<1. The reference ∫₀∞u^(-1/2)(1−e^(−a/u))du=2√π√a follows by substitution and integration by parts. The remaining first coefficient before division by B0 is
  ∫₀¹u^(-3/2)[(1−u)^(9/2)−1]du − ∫₁∞u^(-3/2)du
  =−9 B(1/2,9/2).
Integration by parts gives the last identity, and B(1/2,9/2)/B0=10/9. For the remainder use |(1−u)^(9/2)−1|≤(9/2)u and |1−e^(−a/u)−a/u|≤min(a/u,(a/u)²/2), splitting u at a. This is O(a^(3/2)) for a≤1; enlarging the constant gives the same remainder inequality for all a>0, since L≤1.

For z≥2 the two-sided shifted tail is exactly
  P(|Z|>z | θ,A)=(1/2)[L(A/(z−M)²)+L(A/(z+M)²)].
Expand the inverse thresholds; symmetry cancels the first shift from the 1/z term, and the remainder is integrable since all moments of A are finite. Since E√A=√π/8 and EA=1/12, the resulting tail is
  P(|Z|>z)= (64/63) z^(-1) − (5/6) z^(-2) + O(z^(-3)).
The first term is heavy enough that the naive second-moment Taylor expansion of sech² cannot be used.

## Wide ear marker: ζ(3) and the first logarithm

Let f(s)=tanh² s. By positive layer-cake,
  1−40 c_B(x)=E f(λ|Z|)=∫₀∞ f′(s) P(|Z|>s/λ)ds.
The range s<2λ contributes O(λ²), including when restoring truncated leading integrals. On s≥2λ insert the tail expansion, noting f′(s)=2s+O(s³) near zero and decays exponentially at infinity. The O(λ³/s³) tail remainder costs O(λ²); the negative second-tail term contributes
  −(5/6) λ² ∫_(2λ)^∞ f′(s)/s² ds
  =−(5/3) λ² log(1/λ)+O(λ²).
The leading integral I=∫₀∞ f′(s)/s ds=∫₀∞ f(s)/s² ds is exact. From −(sech² s)′=8∑_(n≥1)(−1)^(n−1)n²e^(−2ns), its Mellin transform is 8·2^(-z)Γ(z)η(z−2) initially for Re z>3. The integral extends holomorphically to Re z>−1 by its endpoint bounds, and the apparent pole at z=0 cancels because η(−2)=0. Thus I=8η′(−2)=−56 ζ′(−2)=14 ζ(3)/π², using the standard zeta functional equation at −2. Hence
  1−40 c_B = (64/63) I λ − (5/3) λ² log(1/λ)+O(λ²).
Division by 40 gives the displayed coefficients. The ζ(3) enters this marker perturbation, not any claim about irrationality of another zeta value.

## Narrow ear marker and all finite scales

Z is a continuous bounded Gaussian-mixture density. Its density upper is
  f_Z(z)≤ E√U · E√T · [∫₀¹(θ(1−θ))^(-1/2)dθ]/√π =256/693,
which also dominates the integrand for density continuity. Its density at zero is exactly 65/252. To see this, first integrate T using Γ(3/2):
  f_Z(0)=(1/2)E_(θ,U)[ √U/√(θ(1−θ)) · (1+U(1−θ)/θ)^(-3/2)].
The Beta U factor cancels √U. Setting v=√(1−θ), the inner θ integral after its factor 1/2 becomes ∫₀¹(1−v²)/(1−(1−u)v²)^(3/2)dv. Its exact value is arcsin√(1−u)/(1−u)^(3/2)−√u/(1−u). Therefore
  B0 f_Z(0)=∫₀¹(1−u)^3 arcsin√(1−u) du−B(3/2,9/2)=93π/1024−28π/1024.
The first integral follows by elementary integration by parts after v=√(1−u). Finally a bounded continuous density and the sech² approximate identity give E sech²(λ Z)~2 f_Z(0)/λ, yielding 13/1008. The density upper simultaneously gives the upper bound 64/(3465λ), and c_B≤1/40 is immediate.

For a conservative explicit lower, restrict θ to [1/4,3/4], U to [1/4,1/2], and T to [1,2]. The probability of this event exceeds 2^-10 (the U probability exceeds 1/64 and the T probability exceeds 1/8). Conditional noise standard scale in the exp(−y²) Gaussian convention is between √3/4 and 1, and M between 1/4 and 3/4. Thus for |z|≤1/4 the conditional density is >2^-9, by exp(16/3)<256. With d=min(1/4,1/λ), sech²(λ z)>1/4 on |z|≤d. Multiplying the event probability, density lower, interval length 2d and prefactor 1/40 yields c_B≥2^-28 min(1,1/λ). This lower is uniform for every actual finite B, not an asymptotic construction.
