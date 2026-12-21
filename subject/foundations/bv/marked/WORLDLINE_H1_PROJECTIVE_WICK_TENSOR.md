# Exact projective Gaussian Wick tensor for all critical H=T=1 exterior graphs

Fix a connected loopless graph with N relative vertices and E=2N−1 ordered edges. Its rank is L=N−1. Use the physical radial primitive and the ordered exterior Leibniz derivative exactly as in the general Ward theorem. Let e edge differences be encoded by rooted incidence B. This statement is for the ordered unweighted exterior sum, not arbitrary coefficients multiplying individual marks.

Write ℓ_e=bar z_e du_e−(u_e/2)dbar z_e, and let ω be the ordered interleaved anti-top volume form on the N relative blocks. Define the polynomial J by

    ∧_e ℓ_e = J i_Eul ω.

It is a polynomial of degree E−1: each side is proportional away from Eul=0 because contraction by common Eul kills the left side, and comparing any two coordinate cofactors shows the corresponding linear Euler coordinate divides its cofactor (independent coordinates are coprime). A rooted basis reorganization is harmless, or one can fix all orientations in the displayed identity. Write Sλ=B^T diag(λ)B and Gλ(m)=∫ J(X) f(z) exp[−X·(Sλ+mI) X] dX for any homogeneous holomorphic f of degree L. Then

    Λ(f) = −(−2i)^N ∫_(Σλ=1) (∏λ_e^(1/2)) Gλ(0) dλ_1…dλ_(E−1).

The Gaussian integral Gλ(0) is explicitly π^(3N/2) det(Sλ)^(−3/2) times finite Wick pairing, with real top covariance (1/2)Sλ^−1, covariance between holomorphic and antiholomorphic positions Sλ^−1, and all other complex mixed blocks zero. The displayed projective integral **after Wick pairing** is absolutely convergent. This includes sources whose unregularized position-space absolute integral diverges at a proper cluster. Independent positive heat widths may shrink at arbitrary relative rates.

If any proper connected subgraph saturates or exceeds e=2r with r its relative rank, the exterior wedge already vanishes identically by the slot/Euler theorem, and the formula is zero. Indeed the restricted wedge factors out in its own internal differential block before other edges are applied. In the following proof assume none does. A rank-deficient high-edge set with e edges and rank r (union of its nontrivial connected components) then has e<2r.

## Finite heat width and exact integration of the overall Schwinger scale

The primitive factor has gamma representation Γ(3/2)r_t(p)=∫_0^{L_e} α^(1/2)e^(−α|p|²)dα, L_e=1/(4t_e). Pair the finite-width Ward derivative against holomorphic f and Gaussian χ=e^(−|X|²). The limiting Ward contact is order L, so this Gaussian's value 1 at the origin is sufficient; compact truncations of χ converge in the pairing, uniformly in widths, by the Ward annular bounds and Gaussian derivative decay. Because E is odd, Ward integration by parts has a plus sign when the cutoff differential is at the end. The identity i_Eulω∧d'χ=−(Eulχ)ω=|X|²χ ω and Ω∧ω=(−2i)^N(dX) give the constant −(−2i)^N after cancellation of the gamma factors. At each finite L_e all the Schwinger steps are ordinary absolute integrals.

Put α_e=sλ_e and m_0=max_e(λ_e/L_e). Total degree of J f is (E−1)+L=3N−3. The ordinary Schwinger simplex/radial measure contributes s^(3E/2−1), and the Gaussian with |X|² inserted contributes s^(−(3N+3N−3+2)/2), leaving s^(−2). Thus the scale integral is exactly

    ∫_0^(1/m_0) s^(−2)[−Gλ'(1/s)] ds = Gλ(m_0).

The endpoint at massive infinity is zero. Therefore it remains to prove a graph-uniform integrable bound for the massive Wick projective density as m_0→0. No exchange of an unregulated position integral is involved.

## Sorted-rate spanning tree and an inverse-covariance min/max lemma

On each strict rate-order chamber use projective gauge λ_1=1≥λ_2≥…≥λ_E, preserving the projective integral by its homogeneity (including m_0, which scales with λ). Put s_i=λ_(i+1)/λ_i. Choose the maximum spanning tree by Kruskal; its tree differences are independent rooted coordinates and its edge rates q_j decrease with the order. Every non-tree edge is the signed sum of the edges on its unique tree path, and each path rate is at least that edge's rate. Thus in tree coordinates the precision matrix Sλ+mI is comparable to diag(k_j), k_j=q_j+m, with uniform upper and strictly positive lower comparison constants: tree edges supply the center diagonal, the path inequality bounds each remaining edge, and the mass is a fixed positive matrix in tree coordinates.

More is true. Normalize this precision by the diagonal k_j^(−1/2) and call it A. Every off-diagonal entry |A_jk|≤C√(min(k_j,k_k)/max(k_j,k_k)). Each edge contributing a cross entry has both tree slots on its path so its rate is at most min(q_j,q_k); each mass entry has weight m≤min(k_j,k_k). Its inverse satisfies the same structural estimate exactly up to a graph-uniform multiplier. Indeed a cofactor numerator term for A^−1_jk consists of one directed path joining j to k and disjoint directed cycles: rows and columns each occur once except the omitted, distinct endpoints. Along the path the product of √(min/max) is at most √(min(k_j,k_k)/max(k_j,k_k)) by the triangle inequality of successive log k. Cycles contribute at most the fixed entry bound. The determinant is uniformly bounded below by positivity/comparability. Diagonal entries are uniformly bounded by the same comparability. Undoing normalization yields

    |(Sλ+mI)^−1_jk| ≤ C/max(q_j+m,q_k+m) ≤ C/max(q_j,q_k).

In addition the Gaussian determinant factor is bounded by CΠ_j q_j^(−3/2). These estimates cover all splits at once, not just separately near successive faces.

## Simultaneous positive exponents for each Wick monomial

After the i-th high edge let H_i have e_i=i edges and rank r_i, and let c_i=N−r_i. If r_i=N there are no low tree coordinates and no covariance denominator singularity at this split. Otherwise the first r_i tree-edge variables are internal to the high-edge components, and the last tree edge lies outside them. For all such splits simultaneously compute J by omitting the last tree anti/top volume slot and dividing by its corresponding external Euler coordinate. This polynomial division cannot alter internal degrees.

In the expanded exterior product every factor from the e_i high primitives has internal polynomial degree one and internal differential slots. There are at most r_i internal antiholomorphic differential slots, so at least k_i=e_i−r_i of the high primitives have antiholomorphic coefficient factors (they removed their original antiholomorphic differential). Consequently each monomial of Jf has internal degree e_i+d_i with d_i≥0 and at least k_i internal bar-z factors, whereas at most d_i internal z factors can occur, because only the holomorphic source supplies them. This assertion holds termwise before cancellations and survives polynomial division by the external Euler coordinate.

Any nonzero Wick contraction of that monomial therefore has at least p_i=(k_i−d_i)_+ pairs crossing the high–low tree split: a surplus internal antiholomorphic slot must match an external holomorphic slot, since the mixed top and same-helicity covariances vanish. An actual term may cross more often. If the total number of low polynomial slots is D_i=3N−3−e_i−d_i, the covariance bound above assigns a low denominator only to low–low pairs, at most (D_i−p_i)/2 pairs; a cross pair is bounded by the high rate reciprocal. Thus for each fixed term, for every split simultaneously, its denominator exponent in s_i is at most (3c_i+D_i−p_i)/2 including the Gaussian determinant factor. The sorted-rate measure weight Πλ_e^(1/2)dλ contributes 3(E−i)/2−1 there. The net projective exponent (plus one) is at least

    (3r_i−2e_i+d_i+p_i)/2 ≥ (2r_i−e_i)/2 > 0.

If r_i=N the net exponent is simply the positive 3(E−i)/2. Because each pair uses the larger of its two rates, these gains multiply over all crossed cuts in that one term. A finite sum of Wick terms and order chambers is therefore dominated by products of integrable powers in the s_i, uniformly for all m≥0. Dominated convergence is now valid even if the L_e diverge at different speeds. This proves the stated formula for every quartic in the prism and more generally the entire degree-L holomorphic contact tensor for H=T=1; it is a convergent reduction, not a claim that all resulting projective periods or signs are known.

### Scope and checks

- N=1 gives the single-edge normalization 2iπ^(3/2) on the constant source.
- In the prism case J=−F/16, N=5, so the formula gives exactly −2i times the Gaussian Ff integral, equivalently −iπ^(15/2)/2 after factoring the four top slots' two covariance half-factors and the determinant.
- This is a post-Ward universal radial Schwinger representation for the fixed physical primitives, not an arbitrary pre-ear regulator theorem or a statement about signed graph/color/diagram weights. It also does not establish period arithmetic beyond what separate projective integrals prove.