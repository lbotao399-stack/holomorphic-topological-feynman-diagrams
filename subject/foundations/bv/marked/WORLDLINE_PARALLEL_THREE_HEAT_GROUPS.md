# Three heat-time groups on an odd parallel worldline graph

Scope: two vertices, all edges equally oriented, m odd. There are n edges at time 1, p edges at time u, and J≥1 edges at time t, with u>0 fixed unless noted. Mark one t-edge. Set l=J−1 and N=n+p, so N+l=m−1 is even. For standard Gaussian Z and F_a(z)=2Φ(√a z)−1, the per-mark mass is
A(t;u)=2^(1−m) E[F₁(Z)^l F_t(Z)^n F_(t/u)(Z)^p].
This note proves the full finite nonzero generic fixed-u threshold set for this marked branch. It gives an exact leading-order test and a cancellation family at rational intersections, but not a complete exceptional classification or a claim for other marked groups.

## Exact weighted Stieltjes reduction and generic knot theorem

Expand F₁^l against erfc on z>0 as in the two-time theorem, with k=0,...,l erfc factors. The other n+p parameters on [0,1] produce q=Σ_{i=1}^n v_i²+u^−1Σ_{i=1}^p w_i² in [0,Q], Q=n+p/u. Let ρ(q;u) be its probability density. The exact k-term Gaussian integral has the same formula as the two-time theorem, replacing n by N, ρ_n by ρ and including the global factor u^(−p/2). In particular put λ_k=(N+k+1)/2, N_k=2^(k−l)(−1)^k binomial(l,k). The Stieltjes expression is
A_k(t;u)=u^(−p/2) N_k Γ(λ_k)t^(−(k+1)/2)/π^λ_k ∫₀^(Q/(k+1)) σ_k(r;u)(r+1/t)^−λ_k dr,
σ_k(r;u)=r^(λ_k−2)∫_((k+1)r)^Q q^(1−λ_k)ρ(q;u)L_k(q/r−1)dq for k≥1; σ₀=ρ. Here the radial kernel L_k is analytic above k with onset 2^(−k)(p_rad−k)^(k−1)/Γ(k), where p_rad denotes the radial argument, not the number p of edges. All complex powers continue from t>0 through the upper half-plane. No factor in the radial kernel depends on u.

The weighted squared variables have upper faces at 1 or u^−1. Inclusion-exclusion, shifting a unit faces and b faces of the second type, yields a candidate density knot q₀=a+b/u, with integers 0≤a≤n, 0≤b≤p, a+b>0. For an individual subset-count type its new one-sided term at that knot has exponent β=(N+a+b)/2−1 and coefficient
d_(a,b)=(−1)^(a+b)2^−N binomial(n,a)binomial(p,b) u^((p+b)/2) π^((N−a−b)/2)/Γ((N+a+b)/2).
The factor u^(p/2) is the normalization of p squared coordinates with upper face u^−1; the shifted b coordinates contribute u^(b/2) at the onset. The remaining simplex factors integrate by the same elementary Dirichlet formula as before. Density terms are analytic above their own knots and absent below, and at Q the density extends by zero; if two onset types happen to coincide they must be summed, not treated as independent scalar singularities.

After the radial transport, a type (a,b,k) produces a knot x=r₀=(a+b/u)/(k+1), with x=−1/t. Set h=a+b, P=(h+k−1)/2, z=r₀+1/t (lower-half-plane chart), and H_P(z)=Γ(−P)z^P for noninteger P, or (−1)^(P+1) z^P log z/P! for integral P≥0. Its leading nonanalytic contribution is K H_P(z), where
K=(−1)^h 2^(−N−l) binomial(l,k)binomial(n,a)binomial(p,b) u^(b/2) (k+1)^P r₀^((1−k)/2) exp[−iπ(k+1)/2]/π^((h+k+1)/2).
To derive it, at k≥1 the radial density inherits onset exponent β+k from integrating out a small excluded interval near q₀ against the (k−1)st-power radial kernel; the coefficient is the same elementary beta factor as the two-time theorem. Then the Stieltjes beta finite part changes β+k to β+k+1−λ_k=P. At k=0 the density goes directly into the same final Stieltjes step. This coefficient is nonzero for every individual allowed type.

Call a fixed u generic if equality (a+b/u)/c=(a'+b'/u)/c' among allowed triples (c=k+1) occurs only for proportional triples. Excluded positive u lie among finitely many rational solutions of (ac'−a'c)u+(bc'−b'c)=0 with not both integer coefficients zero; all irrational u are generic. For generic u, proportional coincidences have a primitive triple (a,b,c) with gcd(a,b,c)=1, and allowed higher presentations are (ha,hb,hc), h positive integer. Their powers are [h(a+b+c)−2]/2, strictly increasing in h, so the unique lowest type does not cancel. Therefore the exact finite nonzero thresholds on the continued principal germ are
t=−c/(a+b/u),   gcd(a,b,c)=1,   0≤a≤n, 0≤b≤p, a+b>0, 1≤c≤J.
Their leading exponent is (a+b+c−2)/2, with a log exactly when this exponent is integral. Between these real knots the weighted densities are locally analytic, so deforming the Stieltjes contour gives a local continuation, and off the real supports there are no other finite nonzero candidates. At an exceptional rational u unrelated onset types can mix, so this argument by itself supplies candidate loci there but not a no-cancellation theorem at their intersections. In this statement 'first' means moving from t=0 toward negative t along the principal upper boundary.

## First hypersurface: all positive u, with original-integral coefficient

For N>0, Q=n+p/u is the largest density knot and x=Q is uniquely attained by a=n,b=p,c=1 for every fixed positive u, including the exceptional rational ones. Hence the first genuine finite hypersurface is 1+t(n+p/u)=0, with exponent P=(N−1)/2. Set δ=t+1/Q on the upper continuation. The exact leading nonanalytic term in the δ-chart is
[2^(1−m) i^N u^(p/2) Q^(N−1/2)/π^((N+1)/2)] H_P(δ).
Independent original-integral check: for t=−s+i0 and 0<s≤1/Q, F_t and F_(t/u) on z>0 are i times erfi at the respective scaled arguments. Their product with F₁^l and φ has uniform tail, including the half-line normalization,
2^(2−m)i^N(2/π)^(N/2)s^(−N/2)u^(p/2)/√(2π) × z^−N exp(−Qδ z²/2)[1+O(z^−2)].
Substitution z² and the elementary Gamma finite part gives (1/2)(Q/2)^P H_P(δ) times the displayed tail coefficient evaluated at s=1/Q; this matches the formula. For N=1 the tail is z⁻¹, giving a genuine divergent logarithm; for N≥2 the endpoint is finite but remains nonanalytic. The leading tail is uniform for fixed positive u in compact subintervals, so no exceptional positive u can remove this first hypersurface. The two-variable complex locus away from fixed-positive-u slices is not being claimed here.

At t=0, A/t^(N/2) is holomorphic on Re t>−1/Q by the Gaussian parameter formula, with positive nonzero constant 2^(1−m)(2/π)^(N/2)u^(−p/2) E[F₁(Z)^l Z^N]. This is positive by N+l even. The normalized Taylor radius is exactly 1/Q, and t=0 itself is regular iff N is even. For N=0 the profile is all tied and constant. No arithmetic assertion about endpoint scalar values follows.

## Exceptional rational intersections: exact leading test and a cancellation family
For fixed rational u>0 and candidate r=−1/t, let S be all admissible triples (a,b,c=k+1) with r=(a+b/u)/c. Put D=min_S(a+b+c), P=(D−2)/2, and restrict to triples attaining D. Every such term uses the same H_P in the same local coordinate z=r+1/t. After factoring the common (−1)^D 2^(−N−l) r/π^(D/2), the remaining exact coefficient is
\[
\sum i^c \binom l{c-1}\binom n a\binom p b \sqrt{u^b c^{D-2} r^{-c}}.
\]
This follows from (−1)^(a+b) exp(−iπc/2)=(−1)^D i^c. All radicals are positive rational square roots before their phase. Reduce each rational radical to a positive rational multiple of √d for squarefree positive integer d; here r is rational because the heat-time ratio is rational. The leading coefficient vanishes exactly when the signed rational sums vanish in each real/imaginary and squarefree class. Independence follows by square-root characters in the finite multiquadratic field generated by the occurring primes, separating real and imaginary parts. In particular two different c classes can cancel only if they contribute with opposite signs in the same sector and class; the exact formula, rather than geometric knot counting, is needed. This test is only for the common minimal order, not for the entire germ.

A concrete family shows genuine cancellation of the minimal singular term. Take u=9 and r=1/3, so 9a+b=3c. Write b=3d and c=3a+d. Then a+b+c=4(a+d), so the only minimum-D=4 types (when both exist) are (a,b,c)=(0,3,1) and (1,0,3). All further types have exponent ≥3; neither can affect z²log z. The leading z log z coefficients are
K₀=9√3 i binomial(p,3)/(2^(N+l)π²),   K₂=−3√3 i n binomial(l,2)/(2^(N+l)π²).
Thus leading cancellation occurs exactly when n binomial(l,2)=3 binomial(p,3), assuming n≥1,p≥3,l≥2 and the overall odd-valence constraint. An explicit low-valence example is n=p=3,l=2, so J=3,m=9 and K₀=9√3 i/(256π²), K₂=−K₀.

The full mass is nevertheless singular at this canceled-leading knot. Here are exact next coefficients valid throughout this family:
* For the k=0 type (0,3,1), the density onset d(q−q₀)^β has relative first correction s=−27/[2(β+1)] because three shifted coordinates have upper face 1/9. The first-order simplex correction for any type is s=−(a+u b)/[2(β+1)]; this follows by Taylor-expanding the shifted-coordinate inverse square roots and using their simplex mean 1/(β+1). In the Stieltjes beta formula the correction receives the factor β+1 and H₂/H₁ log-coefficient ratio −1/2. The analytic t^(-1/2) prefactor contributes −1/(2r)=−3/2. Thus the z²log z coefficient from this type is (27/4−3/2)K₀=(21/4)K₀.
* For the k=2 type (1,0,3), write β=(N−1)/2, λ=β+2, q₀=1,r₀=1/3, and e= r−r₀ for the density variable. The excluded interval q=1+3 e x, 0≤x≤1, has base weight x^β(1−x), so E[x]=(β+1)/(β+3). The first correction from r^(λ−3), q^(1−λ), the source density correction s=−1/[2(β+1)], and L₂(p_rad)=(p_rad−2)/4[1−(p_rad−2)/2+…] gives the averaged coefficient
3(β−1)+9/2−[3(β+1)+3/(2(β+1))+9/2] (β+1)/(β+3)=−9/[2(β+3)].
The transported exponent is γ=β+2; multiplying by γ+1 and the H₂/H₁ log coefficient ratio −1/2 gives +9/4, with the analytic t^(−3/2) prefactor adding −3/(2r₀)=−9/2. Thus the z²log z coefficient is (−9/4)K₂.
When K₂=−K₀ the remaining leading branch is (15/2)K₀ z²log z. In the n=p=3,l=2 example this equals 135√3 i z²log z/(512π²). Thus an exceptional rational collision can raise the branch exponent, although this example is not a disappearing threshold. No universal claim that all exceptional rational threshold locations survive is made.

The two candidate types, their opposite exact coefficients, and the two next-order coefficients were independently regenerated by symbolic rational arithmetic for the nine-edge example.
