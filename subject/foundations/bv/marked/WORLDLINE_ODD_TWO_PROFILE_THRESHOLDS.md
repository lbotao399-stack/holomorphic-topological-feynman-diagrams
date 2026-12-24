# Odd higher-valence marked worldline thresholds: two tied heat times

Take m=n+2 odd with n=2k+1≥5; m=5 also supplies a normalization replay. For the same-oriented two-vertex worldline graph with profile (t,t,1,...,1), mark one tied edge. Its mass is A_m=2^(1−m) E[F₁(Z) F_t(Z)^n], where Z is standard normal and F_t(z)=2Φ(√t z)−1, initially t>0. Continue above 0 and write t=−s+i0.

## First genuine threshold: t=−1/n
Parity gives A_m=2^(2−m) i^n ∫₀∞ F₁(z) erfi(√s z/√2)^n φ(z) dz. Near s=1/n from below the tail is
B₀(s) z^(-n) exp(−nδz²/2)[1+O(z^(-2))],
δ=1/n−s, B₀(s)=2^(2−m)i^n(2/π)^(n/2)s^(−n/2)/√(2π).
The branch coefficient in δ^k log δ is
κ₀=−i·2^(2−m)(2/π)^(n/2)n^(n/2)/√(2π) · (n/2)^k/(2 k!).
In detail, the model integral over z≥1 becomes (1/2)∫₁∞ v^(−k−1) exp(−nδv/2)dv. Differentiating k times leaves an exponential v⁻¹ tail and gives log coefficient (−1)^(k+1)(n/2)^k/(2k!). Multiplication by i^n=i(−1)^k gives the stated sign. Using exact derivatives of erfi, or their uniform large-z expansion, the subleading z^(−n−2) tail has bounded kth derivative; coefficient variations do not change the logarithm. The analytic background through degree k−1 can be subtracted, leaving κ₀ δ^k log δ+O(δ^k). Holomorphy after factoring t^(n/2) for Re t>−1/n follows directly from F_t(z)=√(2/π)√t z∫₀¹e^(−tz²v²/2)dv and Gaussian domination. No earlier finite principal singularity occurs en route along the negative axis aside from the origin's initial ramification.

## Erfc remainder: first threshold t=−2/n, distinct from the next global threshold
Set C_m=2^(1−m)E[sign(Z)F_t^n]. Then A_m−C_m is the same half-line erfi integral with F₁−1=−erfc(z/√2). It has analytic continuation through the earlier threshold, via absolutely convergent integral on the upper sheet for Re t>−2/n locally away from t=0. Set δ=2/n−s. The uniform tail is
B₁(s) z^(−n−1) exp(−nδz²/2)[1+O(z^(-2))],
B₁(s)=−2^(2−m)i^n(2/π)^((n+1)/2)s^(−n/2)/√(2π).
Thus the remainder has a first genuine Puiseux term κ₁ δ^(n/2), after a polynomial background through degree k, with
κ₁=B₁(2/n) Γ(−n/2)(n/2)^(n/2)/2.
It is nonzero, positive imaginary on this sheet: Γ(−k−1/2) has sign (−1)^(k+1). The tail formula follows by substituting v=z² then differentiating k+1 times and integrating back, or taking the finite part of the Gamma integral. The O(z^(−n−3)) subleading tail has bounded (k+1)st derivative, so it cannot change this noninteger coefficient. This is a threshold of the complete mass as well: the continued C_m is locally analytic there by the density argument below, because n/2 is not an integer. This is not asserted to be the second global threshold.

## Integer knots of the sign part and the next global threshold t=−1/(n−1)
Use the parameter product for F_t and do the half-line z-Gaussian integral. With ρ the probability density of q=v₁²+...+v_n² for v_j independent uniform on [0,1], the exact sign component is
C_m(t)=Γ(k+1)t^(−1/2)/(2π^(k+1)) ∫₀^n ρ(q)(q+1/t)^(−k−1)dq.
The prefactor is on the branch from positive t. Indeed the z-integral before extraction of the t powers is 2^k Γ(k+1)(1+tq)^(−k−1). To understand ρ, write w_j=v_j², so its joint density is 2^(−n)∏w_j^(−1/2) on [0,1]^n. Inclusion-exclusion on the upper faces gives one contribution per subset of j violated inequalities, with multiplicity (−1)^j binomial(n,j). For q>j shift the j constrained variables by 1 and put the remaining nonnegative variables on the simplex of mass q−j. Each such density contribution is (q−j)^((n+j)/2−1) times a function analytic near every q≥j, obtained from the factors (1+(q−j)p_i)^(−1/2) on shifted coordinates and p_i^(−1/2) on unshifted ones. Thus ρ is analytic between the integer knots. At noninteger interior x=−1/t, deform the local q segment around x on the upper continued sheet, where ρ has a holomorphic extension; the rest of the integral is holomorphic locally. This proves the local regularity at t=−2/n and between the integer thresholds.

At j=n−1 the new density onset is d_j(q−j)^(n−3/2)[1+O(q−j)] from the n choices of the unique unshifted coordinate, with d_j=n·2^(−n)√π/Γ(n−1/2)>0 by the simplex beta integral. Earlier terms are already locally analytic. With z=j+1/t, whose imaginary part is negative on the upper t-sheet, integrating the onset against (q+1/t)^(−k−1) yields the branch z^(k−1/2) with coefficient d_j Γ(n−1/2) Γ(1/2−k)/Γ(k+1). This local beta formula follows for instance by differentiating enough times in z to get an integrable scaled tail on [0,∞), doing the ordinary beta integral, and integrating back; changes of upper endpoint contribute analytic terms. Multiplying the original prefactor evaluated at t*=−1/(n−1) gives the exact coefficient −i n√(n−1) Γ(1/2−k)/(2^(n+1)π^(k+1/2)). It is nonzero. Since the erfc remainder is holomorphic at t* and C_m has no singularities between the q=n and q=n−1 knots, this is the next global threshold after −1/n. It precedes the erfc threshold because 1/(n−1)<2/n. These first thresholds were obtained by a direct tail argument. The complete list, including overlaps, is proved below. At n=3 the three formulas reproduce respectively the previously audited t=−1/3 logarithm, t=−1/2 square root, and t=−2/3 three-halves power. Neither Puiseux geometry nor the tail coefficients imply arithmetic of finite scalar values.

## Complete rational finite threshold classification for this family
Continue on the principal upper t-half-plane; use x=−1/t, so Im x>0. In the formulas below the local variable z=r₀−x=r₀+1/t inherits the lower-half-plane phase. Define a model singular factor H_p(z)=Γ(−p)z^p for p nonintegral and H_p(z)=(−1)^(p+1) z^p log z/p! for integers p≥0. Terms identified below are the leading nonanalytic terms, with a local analytic background and higher terms. No claim concerns other marked profiles.

### Sign component: all j=1,...,n
At the knot q=j the inclusion-exclusion formula gives a new one-sided density term d_j(q−j)^β_j [1+O(q−j)], for q>j, where
β_j=(n+j)/2−1,    d_j=(−1)^j binomial(n,j) 2^(−n) π^((n−j)/2)/Γ((n+j)/2).
This follows by evaluating the Dirichlet simplex factor at q−j=0, with gamma factors Γ(1/2) for each unshifted variable and Γ(1) for each shifted variable. All contributions with fewer than j violations are already analytic there; those with more are absent locally. At the upper endpoint j=n this local decomposition holds as well by extending the density as zero for q>n, exactly what inclusion-exclusion gives.

For a local onset d(q−q₀)^β and a kernel (q−x)^−a, the elementary beta finite part gives singular term d Γ(β+1) H_(β+1−a)(q₀−x)/Γ(a). One may prove this by differentiating the local integral enough times for an ordinary complete beta integral, then integrating back. If p=β+1−a is an integer, the pole of Γ(−p) corresponds to an analytic monomial; the logarithmic finite term above is equivalently obtained by taking the exponent limit or integrating back the pole. Contributions away from the onset and analytic parts of a density are locally holomorphic on the continued sheet by contour deformation. The model works at both interior and endpoint knots (extend by zero and use a local analytic background plus the onset).

Hence at x=j the sign component C_m has leading nonanalytic term
[−i(−1)^j binomial(n,j)√j /(2^(n+1) π^((j+1)/2))] H_((j−1)/2)(z).
Here t^(−1/2) tends to −i√j on the chosen upper boundary. The coefficient is always nonzero. Odd j gives integer power times log, even j gives a half-integral power. All n rational sign thresholds survive in C_m itself.

### Erfc remainder: all ℓ/2 for ℓ=1,...,n
On the positive axis represent erfc(z/√2) as √(2/π) z∫₁∞e^(−v²z²/2)dv and integrate the half-line z-Gaussian. For D_m=A_m−C_m and λ=(n+2)/2 this yields
D_m(t)=−Γ(λ)t^(n/2)/π^λ ∫₀^n ρ(q)∫₁∞ (1+v²+tq)^−λ dv dq.
Change r=q/(1+v²). This is the exact weighted Stieltjes representation
D_m(t)=−Γ(λ)t^(-1)/π^λ ∫₀^(n/2) σ(r)(r+1/t)^−λ dr,
σ(r)=r^(λ−3/2)/2∫_(2r)^n q^(1−λ)ρ(q)/√(q−r) dq.
The t powers and fractional denominator are chosen by continuation from t>0; the formula is valid in upper t-half-plane. For every interior range away from half-integer knots, σ is locally real analytic by analytically moving the lower q endpoint (the square-root kernel q−r stays strictly positive). At r₀=ℓ/2, the onset in ρ induces a new onset e_ℓ(r−r₀)^γ, γ=(n+ℓ)/2, in σ, with
 e_ℓ=− d_ℓ·2^(γ−λ)/(γ r₀).
Indeed near the crossing, subtract the newly excluded interval [ℓ,2r] of the q-density onset. The smooth weight at q=ℓ,r=r₀ is 2^(−λ)/r₀. At ℓ=n the same decomposition holds after extending σ as zero above n/2, or directly by expanding the shrinking endpoint interval with q<n.

Applying the same beta calculation with a=λ and noting t^(−1)→−r₀ gives the leading nonanalytic term at x=ℓ/2:
[(−1)^(ℓ+1) binomial(n,ℓ) 2^(ℓ/2−n−1)/π^((ℓ+2)/2)] H_(ℓ/2)(z).
This is nonzero for every ℓ. Odd ℓ gives a half-integral exponent, even ℓ gives an integer exponent times a log. No other finite x≠0 branch locations arise from this pair of Stieltjes representations: outside the real supports they are holomorphic on chosen upper/lower germs, and through interior segments between knots the contour can be continued locally. x=0 corresponds to t=∞ and is not covered by this finite-threshold statement; t=0 has its earlier t^(n/2) ramification.

### Interference in the original A_m
Coincidence occurs exactly at x=j with 2j≤n, namely ℓ=2j in the remainder. C_m starts there at order (j−1)/2, log-enhanced when j is odd, while D_m starts at order j with a log. The latter is strictly weaker and cannot cancel the leading sign branch. At a noncoincident knot the other summand is locally analytic, so all branches in the union survive. For m=5 (n=3), this reproduces exactly the finite list other than t=0: x∈{1/2,1,3/2,2,3}. At x=1 the logarithmic sign coefficient is −3i/(16π) in log(1+1/t), reproducing the residual logarithm found independently from the cancellation of prospective log squares. The formulas classify finite principal thresholds of this two-profile odd worldline family only; they contain no statement about arithmetic of endpoint values or about general graph amplitudes.

A separate normalization check compared the density and direct Gaussian-tail factors for n=3,5,7.
