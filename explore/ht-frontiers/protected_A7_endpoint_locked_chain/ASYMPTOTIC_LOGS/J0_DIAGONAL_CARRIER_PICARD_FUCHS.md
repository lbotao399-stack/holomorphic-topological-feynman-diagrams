# Exact diagonal Gauss–Manin/Picard–Fuchs and a universal cancellation

For the actual reciprocal J(0) fiber let A0,G0 be the two positive pole normalization constants after clearing the common angular denominator, in the local radial coordinate z=1+r/q. The matrix-tree/projective identities give A0 proportional to Ψ·L² and G0 proportional to Ψ·Q, with L=k·ũ, Q=ũ·D ũ, and Ψ the weighted tree quadratic. When forming the order-six signed radial numerator F6 with A0^6 G0^6 cleared, the A-binomial term indexed i and G-binomial term indexed j can contribute only if i+j≤6, because their perturbations both vanish at z=0. Each carries Ψ^(12−i−j), so **Ψ^6 divides F6 universally**, leading to at most Ψ^13 in the rational f denominator in every fiber (before any extra cancellations). This is not the full Ψ^9 cancellation seen at W=Z=1.

For diagonal W=Z=w consider P(T,w)=T Ψ(1,T,w,w), Y²=P, η=dT/Y and θ=T dT/Y. Over Q(w), solve for a_i,b_i and G_i(T,w) with deg_T G_i≤2 using the polynomial identities
−T^i P_w/2 = (a_i+b_i T)P + P ∂_T G_i − (P′/2) G_i, i=0,1,
where prime in the last term is ∂_T. These identities express the actual Gauss–Manin derivative ∂_w(T^iη) as a_i η+b_i θ+d_T(G_i/Y). The checker solves two small exact linear systems and re-verifies the identities by rational cancellation. Let a=a_0,b=b_0,c=a_1,d=b_1. The reconstructed b has a strictly positive linear numerator and strictly positive quartic denominator, hence b(w)>0 all along the positive real diagonal.

For any locally flat closed cycle γ, p=∮γ η and q=∮γ θ satisfy p'=a p+b q and q'=c p+d q (primes here mean ∂_w). Eliminate q to get the explicit scalar Picard–Fuchs equation
p''−(a+d+b'/b)p'−(a'+bc−ad−ab'/b)p=0.
The two rational coefficients have numerator/denominator degree (4,5) and (3,5), respectively; the checker reconstructs them directly from pinned circuit data. For the compact second-kind remainder of the actual reciprocal fixed fiber at parameter w, β=h0(w)η+h1(w)θ from the signed Hermite reduction, the compact cycle period obeys
∮γ β=(h0−h1 a/b) p+(h1/b) p'.
This is the relation tying the carrier PF to the actual signed compact component; on the previously certified non-elementarity set h1≠0. It is NOT an assertion that the full fiber, with third-kind pieces and moving relative endpoints, obeys this same homogeneous scalar equation. Nor is it a definite-period computation or an arithmetic classification.

The [signed Hermite theorem](J0_GENERIC_POSITIVE_ELLIPTIC_FIBERS_NON_ELEMENTARY.md) supplies the compact remainder coefficients independently. The source-only script `python check-J0-diagonal-gauss-manin.py signed_grid.cjs` uses the same pinned signed generator as [the carrier quadratic](J0_TREE_QUADRATIC_AND_ELLIPTIC_FIBERS.md) and passed cold.

## Nonisotrivial shape

Write the carrier equation on the diagonal as Y²=T(aT²+bT+c) and let ρ=b²/(ac). Then j=256(ρ−3)³/(ρ−4). The exact source-only check finds ρ′<0 for w≥0, ρ>4, and one crossing of ρ=9/2 at w∈(3/4001,2/2667). The derivative of j with respect to ρ has the sign of 2ρ−9, so j strictly decreases up to that point and strictly increases afterward. Its unique diagonal minimum is 1728. This describes the algebraic carrier, not a numerical physical period. Run the cold-verified `python check-J0-diagonal-j-minimum.py signed_grid.cjs`.
