# General tied-time threshold theorem for one odd parallel worldline graph

Scope: two vertices with m odd, all parallel worldline edges equally oriented; J edges have common heat time t and n=m−J edges have unit time. Mark one of the J edges, take J≥1, and write l=J−1, so n+l=m−1 is even. Initially t>0. Use Z standard Gaussian, F_a(z)=2Φ(√a z)−1 and standard normal density φ. The per-mark mass is
A(t)=2^(1−m) E[F₁(Z)^l F_t(Z)^n].
The marked integrand has even parity, even when n and l are both odd. For n>0, the exact finite nonzero principal threshold set is t=−b/a for relatively prime positive a,b with a≤n, b≤J. At this reduced ratio the leading nonanalytic exponent in z=a/b+1/t is (a+b−2)/2. It is accompanied by a logarithm when both a,b are odd, otherwise it is half-integral without a logarithm. All listed leading coefficients are nonzero.

## Exact Stieltjes decomposition and coefficients

On the positive spatial half-line, expand F₁^l=(1−erfc(z/√2))^l and index by the number k=0,...,l of erfc factors. Use erfc(z/√2)=√(2/π) z∫₁∞ exp(−z²v²/2)dv and F_t(z)=√(2/π)√t z∫₀¹ exp(−t z²u²/2)du. Let ρ_n(q) be the probability density of q=Σu_i² with n independent uniform [0,1] coordinates. With λ_k=(n+k+1)/2 and N_k=2^(k−l)(−1)^k binomial(l,k), half-line z integration gives
A_k(t)=N_k Γ(λ_k)t^(n/2)/π^λ_k ∫₀^n ρ_n(q) ∫_[1,∞)^k (1+tq+Σv_i²)^−λ_k d^k v dq.
Then A=Σ A_k. For k≥1 the radial density of p=Σv_i² is
L_k(p)=2^(−k)(p−k)^(k−1) ∫_Δ ∏[1+(p−k)s_i]^−1/2 dσ(s), p≥k,
where Δ={s_i≥0,Σs_i=1} with coordinate simplex measure of total volume 1/Γ(k). Indeed v_i²=1+(p−k)s_i, and dv_i=(1/2)(v_i²)^−1/2 d(v_i²). The density is analytic for p>k and has onset coefficient c_k=2^(−k)/Γ(k) at p=k. Make r=q/(1+p) to obtain
A_k(t)=N_k Γ(λ_k)t^(−(k+1)/2)/π^λ_k ∫₀^(n/(k+1)) σ_k(r)(r+1/t)^−λ_k dr,
σ_k(r)=r^(λ_k−2)∫_((k+1)r)^n q^(1−λ_k) ρ_n(q) L_k(q/r−1)dq.
For k=0 there is no radial integral, and σ₀=ρ_n exactly. These formulas continue to the upper t-half-plane from positive t, where arg t+arg(r+1/t)=arg(1+tr).

For q=j=1,...,n, inclusion-exclusion on upper faces of the squared-coordinate cube gives a one-sided new density d_j(q−j)^β[1+O(q−j)] with
β=(n+j)/2−1,    d_j=(−1)^j binomial(n,j)2^(−n) π^((n−j)/2)/Γ((n+j)/2).
The derivation is the shifted simplex beta integral: j shifted variables contribute exponent zero and the n−j unshifted ones contribute −1/2. At q=n extend by zero beyond support, as the same inclusion-exclusion formula prescribes. Between knots the density is analytic.

For k≥1, at r₀=j/(k+1) the moving lower endpoint crosses this onset; σ_k acquires a term e(r−r₀)^(β+k) on r>r₀, where
e=(−1)^k d_j c_k r₀^(−k)(k+1)^p Γ(β+1)Γ(k)/Γ(β+k+1),   p=(j+k−1)/2.
This comes from subtracting the newly excluded small interval [j,(k+1)r], where analytically extending L_k contributes the sign (−1)^(k−1) from its (k−1)st power. The integral on that interval is a beta integral. No other positive r knots arise: away from these lower-endpoint crossings all kernel factors are analytic and the upper limit is fixed.

Use z=r₀+1/t on the lower-half-plane chart. Define H_p(z)=Γ(−p)z^p for nonintegral p and H_p(z)=(−1)^(p+1) z^p log z/p! for integral p≥0. The Stieltjes beta finite part integrates an onset d(r−r₀)^β against (r+1/t)^−λ to leading term d Γ(β+1)H_(β+1−λ)(z)/Γ(λ); this follows by differentiation until ordinary beta convergence, then integration back, with the integer case producing the logarithmic finite part. Thus both k=0 and k≥1 have the following unified leading nonanalytic term at r₀=j/(k+1):
K_(k,j) H_p(z), with
K_(k,j)=(−1)^j 2^(−n−l) binomial(l,k)binomial(n,j)(k+1)^p r₀^((1−k)/2) exp[−iπ(k+1)/2]/π^((j+k+1)/2).
All factors are nonzero. For k=0 this follows directly from d_j and the original σ₀ formula; no Γ(0) convention is needed. At positive r away from the knots we can deform the local integration contour because the density extends analytically on the crossing segment; away from the positive support there is no local obstruction to the Stieltjes integral. This accounts for all finite nonzero branch candidates of the continued principal germ, while allowing conventional cut placement.

At the same reduced r₀=a/b, representations require j=a h and k+1=b h for positive integers h. The leading exponent p=[(k+1)r₀+k−1]/2 strictly increases with k. The first representation is therefore h=1, which is available exactly for a≤n,b≤J. Its unique lowest singular exponent survives in the sum. In particular integer exponents occur exactly when a+b is even, equivalently both a,b odd since the ratio is reduced. Claims here are about the leading term; subleading coefficients can mix at overlaps.

## Direct original Gaussian check for the largest k=J−1

For n>0 the highest-erfc contribution on t=−s+i0 is the half-line product erfc(z/√2)^l erfi(√s z/√2)^n times phase (−1)^l i^n and normalization 2^(2−m). Near s=J/n from below, δ=J/n−s, its uniform tail is
B(s) z^(−n−l) exp(−nδ z²/2)[1+O(z^−2)],
B(s)=2^(2−m)(−1)^l i^n(2/π)^((n+l)/2) s^(−n/2)/√(2π).
The highest-erfc term is convergent from that side; the Gaussian model tail gives Puiseux coefficient B(J/n) Γ(−p)(n/2)^p/2 in δ^p, with p=(n+l−1)/2 half-integer. It follows by substituting z² and differentiating far enough for ordinary Gamma convergence; subleading inverse powers do not modify it. This agrees exactly with K_(l,n)Γ(−p) after using r₀=n/J, z=−r₀²δ+O(δ²) and arg z→−π: the phase exp[−iπ(J/2+p)](−1)^n equals (−1)^l i^n, and the real constants agree. This checks the highest-erfc onset even if its threshold coincides with a stronger smaller-k term in the full mass.

## Degenerate profiles, origin, infinity, and label relation

If n=0 all times are equal, scaling removes t, and A=2^(1−m)/m from uniformity of F₁(Z) on (−1,1), including m=1. There are no thresholds. If J=1, l=0 and n is even: directly, the original mark is 2^(−n)E[F_t^n], the simple cube Stieltjes formula has prefactor Γ((n+1)/2)t^(−1/2)/π^((n+1)/2), and the only thresholds are −1/j. This agrees with the independent one-outlier recursion and no radial assumptions are used.

For n>0, A/t^(n/2) extends holomorphically to Re t>−1/n by the parameter formula for F_t and Gaussian domination. Its nonzero constant at zero is 2^(1−m)(2/π)^(n/2) E[F₁(Z)^l Z^n]; the integrand is nonnegative and positive off zero because n+l is even. Therefore t=0 is analytic when n is even and has leading half-integer branch when n is odd. The normalized Taylor radius is exactly 1/n from the genuine nearest threshold t=−1/n (k=0, j=n).

Additionally, at infinity A(∞)=2^(1−m)/J by Gaussian uniformity and parity. With w=1/t, subtract the limit in the original half-line integral and rescale the spatial coordinate by √w. The deficit is w^(J/2) times a holomorphic function near w=0, with positive leading factor
2^(2−m)(2/π)^(l/2)/√(2π) ∫₀∞ x^l[1−F₁(x)^n]dx.
This uses the exact entire parameter representation for F₁(√w x)^l/w^(l/2) and the Gaussian decay of the remaining deficit. It is holomorphic after factoring w^(J/2) throughout Re w>−1/J; the normalized Taylor radius is exactly 1/J because t=−J (reduced ratio a=1,b=J) is a genuine finite threshold. There is no principal logarithm at infinity, including odd J when a square-root coordinate is necessary.

If n>0, each unit-edge mark B satisfies J A+n B=2^(1−m) by differentiating and integrating the product of all primitives. All individual labels retain the leading thresholds. Weighted sums are constant exactly when the average weights per t-edge and per unit edge agree. This theorem is about the explicitly defined odd parallel worldline family only, with no conclusions about numerical arithmetic or other graphs.

## Independent reciprocal-profile coefficient check (J=m−1, n=1)
Rescale times by 1/t and exchange the descriptions of the two groups. The unique unit edge becomes the outlier of time s=1/t with one-outlier mass M_J(s), while each tied t-edge becomes a unit label. Thus A_J(t)=[2^(−J)−M_J(1/t)]/J exactly, initially at positive t and then by continuation. At t=−b+δ from upper Im t>0 (1≤b≤J), s is on the lower one-outlier sheet; its local coordinate z'=b+1/s is exactly δ. The conjugated one-outlier coefficient, multiplied by −1/J, is −i(−1)^b binomial(J−1,b−1)/[2^J√b π^((b+1)/2)] times H_((b−1)/2)(δ). Rewrite using the tied chart z=1/b+1/t=−δ/b²+O(δ²). The leading factor turns into b^(b−1) exp[iπ(b−1)/2] times H_((b−1)/2)(z), modulo higher orders and analytic terms (for integral p the constant branch shift of the logarithm adds only an analytic monomial). The result is precisely −2^(−J) binomial(J−1,b−1) b^(b−3/2) exp[−iπb/2]/π^((b+1)/2), the unified K_(b−1,1). This proves the full coefficient range independently for the reciprocal extreme, not merely the locations.

Subleading coincidence precision: at a reduced r=a/b write presentations j=ha,k+1=hb. Their exponents are p_h=[h(a+b)−2]/2 and their subsequent expansions advance by integer powers in the same log/half-power type. If a+b is even, all p_h are integral and a subleading component can mix with prior logarithmic coefficients starting at its own order p_h. If a+b is odd, odd h have half-integer exponents and even h have integer logarithmic exponents; only presentations of the same parity can mix in that respective nonanalytic sector. In either case the unique h=1 term supplies the genuine leading branch, and no uncancelled subleading coefficient is claimed merely from the individual component formula.

Special cases: [one outlier](WORLDLINE_ODD_ONE_OUTLIER_THRESHOLDS.md), [two tied times](WORLDLINE_ODD_TWO_PROFILE_THRESHOLDS.md), and the [fixed five-edge analytic structure](WORLDLINE_FIVE_PARALLEL_TWO_PROFILE_ANALYTIC_STRUCTURE.md). The radial reduction and reciprocal coefficient checks concern the explicitly defined parallel family and do not classify nonparallel graphs.
