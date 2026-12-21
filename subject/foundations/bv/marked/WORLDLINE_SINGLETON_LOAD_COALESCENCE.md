# Singleton load coalescence: geometric-mean maximum and exact transverse branch

Scope: one fixed-u outlier among n≥1 other variable-load factors in the normalized marked Gaussian, plus l identical unit-load factors, with m=n+l+2 odd. Put N=n+1 and w=1/u. Write
A(t,w)=2^(1−m)E[F₁(Z)^l F_t(Z)^n F_(wt)(Z)],
where F_a(z)=2Φ(√a z)−1. The merged mass B(τ)=A(τ,1) is the previously classified two-profile mark, with J=l+1 tied heat times and N unit times. The statement below concerns actual variation of this period, not the rank of its parameter derivatives.

## Exact tangent and strict fixed-geometric-mean maximum
Set w=e^ε and t=τe^(−ε/N), so the N variable squared loads are n copies τe^(−ε/N) and one τe^(nε/N), with geometric mean τ. Define C(τ,ε)=A(τe^(−ε/N),e^ε). By ordinary product symmetry, C(τ,0)=B(τ) and ∂_ε C(τ,0)=0 identically; in the original coordinates ∂_w A(t,1)=(t/N)B'(t). Thus the unconditioned first derivative is just a tangent to the merged mass, rather than an independent transverse response.

In fact C(τ,ε)<B(τ) for all positive real τ and every real ε≠0. On z>0, log F_(τe^s)(z) is strictly concave as a function of s. To see it put x=√(τe^s)z and I(x)=∫₀ˣ exp(−y²/2)dy. Its first s derivative is x exp(−x²/2)/(2I(x))>0. The logarithmic derivative of this first derivative with respect to x on log scale is 1−x²−x exp(−x²/2)/I(x)<0, since I(x)≤x and exp(−x²/2)>1−x² for x>0. Therefore the first derivative decreases strictly in s. Jensen applied to the n+1 shifted loads gives the strict product inequality. The full integrands are even by n+l+1=m−1 even; on the positive half-line the fixed F₁^l factor and Gaussian density are positive, so strictness survives integration. In particular for τ=1 the exact uniform merged value is 2^(1−m)/m, a strict upper bound for every nonzero centered splitting.

Let G=F_τ(Z), and use dots for τ∂_τ on this factor. The exact centered curvature is
K(τ)=∂²_ε C(τ,0)=(n/N)2^(1−m) E[F₁(Z)^l (G^(N−1) G̈−G^(N−2) Ġ²)].
Indeed the log-load shifts have sum zero and squared sum n/N; the off-diagonal product second derivatives have the opposite total coefficient. Explicitly Ġ=√τ Z φ(√τ Z), G̈=(1−τZ²)Ġ/2. Strict concavity makes K(τ)<0 for all positive τ, not merely nonpositivity inferred by a local maximum. At τ small the first nonzero centered-response coefficient is
K(τ)=−[n/(6N)]2^(1−m)(2/π)^(N/2) E[F₁(Z)^l Z^(N+2)] τ^(N/2+1)+O(τ^(N/2+2)).
This follows by expanding each F at small load: the geometric mean fixes the product of leading square roots; the first relative correction is −z² τ[n e^(−ε/N)+e^(nε/N)]/6. Gaussian domination justifies Taylor coefficient extraction, and the displayed expectation is positive by parity.

## Exact strongest first branch of the transverse curvature
The first threshold in the centered τ coordinate is
τ_*(ε)=−1/Q(ε),  Q(ε)=n e^(−ε/N)+e^(nε/N).
This follows from the original high-z Gaussian decay exponent and the previous all-positive-fixed-ratio threshold theorem. It is stationary at 0 but τ_*''(0)=n/N³>0. Write δ=τ+1/N on the principal upper continuation, P=(N−1)/2. With H_P(δ)=Γ(−P)δ^P for nonintegral P, and H_P(δ)=(−1)^(P+1)δ^P log δ/P! for nonnegative integral P, the merged leading nonanalytic term is C₀ H_P(δ),
C₀=2^(1−m) i^N N^(N−1/2)/π^((N+1)/2).
The centered curvature has the stronger leading nonanalytic term
K(τ) = analytic background + (n/N³) C₀ H_(P−1)(δ) + less singular terms.
Equivalently it is −(n/N³) C₀ H'_P(δ) modulo analytic terms. For N=2 this is an inverse-square-root divergence; for N=3 a logarithmic divergence. For N≥4 it remains a convergent endpoint value but with lower branch order than the original merged amplitude. In every case the coefficient is nonzero.

Independent direct check avoiding differentiation of a formal moving-cut expansion: on τ=−s+i0, δ=1/N−s>0, the n+1 variable factors on z>0 become powers of i·erfi. For small ε at fixed δ, differentiated original integrals converge absolutely, and large-z expansions are uniform for s near 1/N and ε near 0. The leading half-line tail at ε=0 is B₀(s) z^(−N) exp(−Nδz²/2), with
B₀(s)=2^(2−m) i^N(2/π)^(N/2)s^(−N/2)/√(2π).
The leading load-normalization product is ε-independent, since the sum of shifts is zero. Hence two ε derivatives act on the exponent with factor s Q''(0) z²/2=s n z²/(2N), with the next inverse-z term subleading. At s=1/N the tail now has the power z^(2−N). After substitution v=z² the elementary Gamma finite part yields (n/N³) times the merged coefficient, multiplying H_(P−1) instead of H_P; this also matches the moving-threshold derivative. Analytic backgrounds and less-singular contributions cannot cancel the identified leading term.

These formulas describe a strict physical splitting penalty, the tangent killed by geometric-mean conditioning, and the exact leading singular transverse response. The known order drop at u=1 is compatible with these observations, but there is no claimed minimal order for K or other parameter jets, no general deformation classification, and no arithmetic assertion.
