# Marked K4 endpoint moment at general source and a general pair reduction

Use the detached K4 geometry and signed channel with edge 01 alone reflected. Its source λ is any zero-sum holomorphic divergence and the two marked real normals here are the reflected endpoint pair 0,1, weighted by sign(x0)sign(x1). All formulas concern the localized Schwinger period of one block. The normalized physical image transform can be applied afterward, but this note does not claim an explicitly winning full physical distinct-articulation label.

## General source evaluated up to two fixed deleted-network moments

Delete ordinary edge 01 and retain the preceding positive five-edge projective measure ν proportional to ∏g_e^{3/2}/τ^{5/2} dlog g, normalized to total mass one. Here τ is the spanning-tree polynomial of the five-edge graph. Let D be the determinant of its 2×2 internal Laplacian at sites 2,3. Write (p,q) for its ordinary harmonic potential there with endpoint voltages (0,1), and (v0,w0) for the internal potentials from injections (λ2,λ3) with both endpoints grounded. The terminal effective conductance is C>0. Define

    μ=(λ1−λ0)/2,
    X=λ2(p−1/2)+λ3(q−1/2),
    L=p w0−q v0,
    M=v0(1−q)−w0(1−p).

With the same overall signed normalization as the unmarked cubic P_01, the marked replacement cubic is exactly

    P_01^marked = μ/8 [ μ² − Eν(X²) + 4 Eν(D L M) ].

For example the normalization to the fixed reference E_ref in DETACHED_K4_GENERAL_SOURCE_CUBIC.md is J_01^marked=−3 E_ref P_01^marked in the non-tree-gauged native representative. Expectations are ordinary source polynomials, with no complex conjugates. This is a reduced exact formula, not an elementary evaluation of both remaining deleted-network moments.

## Derivation and absolute moment controls

Write S=x0+x1, Δ=x1−x0. The Gaussian on endpoints is independent with weight exp(−a S²−C Δ²), where a is the added reflected-edge conductance. The passive real means are x0+pΔ and x0+qΔ, whereas the full hol voltages are (0,u,up+v0,uq+w0). Substituting in the two determinant linear factors from DETACHED_UNBALANCED_K4_POSITIVE_PREFIX.md gives conditional means LΔ and MΔ. Hence the unweighted real Gaussian contraction of the determinant splits into an endpoint-independent term plus the term −2u L M E(Δ²)=−u L M/C. In Wick-numerator units (multiply by 2 det P_signed), the latter is −8 a τ u L M/C, since det P_signed=4aτ.

Put t=a/(a+C), θ=asin√t, and A0=−λ0,A1=λ1,Q=μ+X; then u=Q/(a+C). The angular sign mean for the Gaussian is F0=1−4θ/π. Its Δ²-weighted mean divided by EΔ² is F0−2 sin(2θ)/π, by integrating sin² on the wedge |tan φ|<cot θ after standardizing the two independent coordinates. Let Fx=−2 sin(2θ)/π. Starting with the exact unmarked a elimination, the marked expectation in unnormalized a variable is therefore its unmarked integrand times F0, plus the difference from the Δ² part. In the uniform t coordinate this gives

    ∫₀¹ [F0(t) Q(A0−tQ)(A1−tQ) − Fx(t) D L M Q] dt,

because the determinant factor τ/C equals D by Schur complementation of the ordinary terminal conductance. Integration by parts with d(asin√t)=dt/(2√[t(1−t)]) yields ∫t^j F0 dt = 0,−1/8,−1/8 for j=0,1,2; and ∫ Fx dt=−1/2 by B(3/2,3/2)=π/8. The endpoint swap with respect to ν fixes μ,D and sends X→−X, (L,M)→(−M,−L). Inserting A0+A1=2μ in the resulting cubic proves the displayed formula.

There is no assumed finiteness of a separately divergent Wick summand. Absolute integrability of the raw Gaussian form before Wick replacement is given by the affine exhaustion, for each fixed source. For each fixed conductance set, the Gaussian conditional endpoint expectation of the determinant is c0+c1 Δ². Test this conditional expectation against a bounded even function of standardized Δ whose mean is zero and whose pairing with standardized Δ² is a fixed nonzero number, e.g. a centered indicator of |standardized Δ|>1. Thus |c1 EΔ²| is bounded by a universal constant times the Gaussian L¹ norm of the raw determinant. The same bound follows for c0 by subtracting its unconditional expectation. This permits the angular splitting and integration above by absolute integrability. To see finiteness of Eν|DLM| itself at any fixed internal source, varying μ leaves L,M fixed; two distinct μ values and the triangle inequality on the absolute component integrals show it. In contrast |X| is uniformly bounded because p,q∈(0,1). These arguments also apply coefficientwise for complex sources.

## A distinct real-source null geometry

For λ=(-μ,+μ,ℓ,−ℓ), Cramer's rule in the two internal sites gives D L M=−ℓ²(d+e)(b+c)/D, in the usual edge notation b=02,c=03,d=12,e=13,f=23. Therefore

    P_01^marked = μ(μ²−κℓ²)/8,
    κ = Eν[(p−q)² + 4(d+e)(b+c)/D] > 0.

The constant is strictly positive and finite; a [separate enclosure](DETACHED_K4_MARKED_KAPPA_BRACKET.md) certifies a sign switch without evaluating it completely. The exact marked real-source cubic changes sign across μ=±√κ ℓ and vanishes on one additional μ=0 plane. The unmarked cubic for the same source is μ³/3, with no dependence on ℓ. This is an actual distinction between the marked gluing block and the unmarked period, rather than a rescaling of the reference-source computation.

## Any other two-site mark: elementary local Gaussian formula

At fixed times normalize the two distinct marked real coordinates to unit variables Z1,Z2 with correlation ρ∈(−1,1). Regress any two real linear factors U,V of the Wick determinant as U=α·Z+U0, V=β·Z+V0, with the residual pair independent of Z. This is obtained by inverting the 2×2 covariance. Then the exact weighted contraction is

    E[U V sign(Z1 Z2)] = Cov(U0,V0) · (2/π) asin ρ + α^T T β,

where T has diagonal (2/π)[asin ρ+ρ sqrt(1−ρ²)] and off-diagonal (2/π)[sqrt(1−ρ²)+ρ asin ρ]. For real linear factors this follows from the polar representation Z1=r cos φ, Z2=r cos(φ−acos ρ) with E r²=2. Alternatively, the diagonals follow by conditioning on Z1 and differentiating the Gaussian error-function integral; the off-diagonal is E|Z1Z2| and the same polar representation gives the displayed expression. Complex factors extend by bilinearity. Repeated marked sites square away. Summing this reduction over the linear products in a quadratic determinant gives an exact elementary fixed-time formula for any pair; it does not by itself evaluate the remaining time integrals. The absolute bound follows directly from the bounded sign weight.

The checker verifies elementary angular moments, the centered-source cancellation, and two derivative identities for the pair formula.

[Exact angular and Gaussian regression checker](check_detached_k4_general_marked_moments.py).
