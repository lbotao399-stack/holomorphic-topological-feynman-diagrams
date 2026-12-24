# Marginal corner classification for the actual mixed H=1 marked triangle

This uses the archived physical triangle, Eq. (5) of worldline_walls.md (mark on x, spectators y and x−y). The verified exterior prefactor is κ=π^(5/2)/2 in that order. Define Δ=u_y bar z_x−u_x bar z_y and R_t(r)=γ(3/2,r²/(4t))/(Γ(3/2)r³). The actual coefficient is κ G_a^(3)(x)R_b(|y|)R_c(|x−y|)Δ(x,y) with ordinary real d³x d³y. Cyclic physical mark changes relabel vertices with the archived exterior sign; none of the statements identifies an entry-10 ear.

## Critical tangent and distributional normal scaling

Let χ be a smooth compact bump equal to one near the full collision. For any continuous H on R⁶ homogeneous of degree 1 (equivalently bounded continuous angular data on the five-sphere), the exact limit of the marked triangle on χH with widths (aε,bε,cε), a,b,c>0 fixed, is the finite linear functional
     
    T_(a,b,c)(H)= κ ∫ G_a^(3)(X) R_b(|Y|) R_c(|X−Y|) Δ(X,Y) H(X,Y) d³X d³Y.
     
The cutoff does not enter this answer. The factors in x=√ε X, y=√ε Y are ε^−3/2 for the mark, ε^−3 for the two radial spectators, ε for Δ, ε^1/2 for H and ε³ for the measure. Their product is exactly one. For domination at infinity in Y, when |Y|>2(1+|X|), the product of spectators decays |Y|^−6, |Δ H|≤C|X||Y|², and |Y|^−4 is integrable in three dimensions. In the other Y-region both fixed-scale R's are bounded and the Gaussian in X dominates a polynomial bound. This is a finite contact *on critical germs*, not a counterexample to the ordinary smooth-test distributional zero. It depends on ratios but not a common rescaling of (a,b,c), by a second change of variables. The earlier conjugate-Δ/r test is the concrete nonzero positive witness and is strictly b-dependent.

More generally for W with a full-corner expansion W=W(0)+H+o(√(|x|²+|y|²)), with compact support and that uniform radial little-o, the same formula is its entire leading limit along fixed ratios: constants and real-linear monomials times a symmetric bump are annihilated by the existing rotation and top-reflection selection rule; the remainder tends to zero even uniformly over arbitrary ratios, as below. H may already contain the affine tangent, which the functional then annihilates.

## Complete criterion for zero at all fixed positive ratios in this critical class

Let s=|X|, r=|Y|, w=|X−Y|, and let Ω be the strict triangle region s,r,w>0, |s−r|<w<s+r. For each triple choose one ordered pair X,Y realizing it and put
     
    A_H(s,r,w)= ∫_{SO(3)} Δ(gX,gY) H(gX,gY) dg
     
with normalized Haar measure. This is well defined because the noncollinear ordered pair with given Gram data is one SO(3) orbit. It is a **weighted** angular average, not the ordinary spherical mean of H. The exact angular disintegration has Jacobian 8π² s r w ds dr dw: first integrate direction of X and azimuth about X, then use d(X·Y/(sr))=−w dw/(sr). Thus T=8π²κ∫_Ω s r w G_a(s)R_b(r)R_c(w) A_H ds dr dw. It follows immediately that A_H≡0 a.e. gives zero at all ratios.

The converse is exact. If T=0 for all a,b,c, take derivatives with respect to b,c. For positive finite widths the differentiation is dominated on compact width intervals by Gaussian functions of r,w, and ∂_bR_b(r)=−b^−5/2 e^(−r²/(4b))/(4^(3/2)Γ(3/2)), with its c analogue. Divide the nonzero width scalars and the normalization in G_a. We obtain
     
    ∫_Ω s r w A_H(s,r,w) exp(−λ₁s²−λ₂r²−λ₃w²) ds dr dw = 0
     
for every positive λ_i. To prove injectivity without an inversion formula, tilt the complex signed shape measure by exp(−s²−r²−w²), making it finite by polynomial growth. Push forward under (s,r,w)↦(e^−s²,e^−r²,e^−w²) into [0,1]³. Integer moments all vanish by taking λ_i=1+n_i, n_i≥0. Polynomials are uniformly dense in continuous functions on the cube, so the pushforward finite measure is zero; the map is injective on Ω, and hence A_H=0 a.e. An allegedly nonzero universal ratio-independent constant is impossible as well: b→∞ with a,c fixed sends R_b to zero, dominated by any fixed initial b>0. Therefore **ratio-independence for all fixed ratios is equivalent to zero and to A_H vanishing**, in this homogeneous critical class. In fact this zero criterion suffices even for divergent ratios in the stated fixed-test germ class. Choose a compact bump depending only on |x|²+|y|² and equal to one near the corner. Then its product with H has exactly zero pairing at every positive cutoff tuple, because the bump is constant on each Gram orbit and A_H vanishes. The difference of compact bumps is bounded and zero near the corner, so has the ratio-uniform small-contact estimate below. The little-o remainder also tends to zero uniformly. This does not assert uniformity for a moving germ with no uniform little-o control.

A directly readable sufficient symmetry is that H has no component of simultaneous transverse weight +1 and odd simultaneous real reflection, since Δ transforms with weight −1 and odd reflection and the scalar radial factors are invariant. All linear tests are killed: only holomorphic linear terms could match the weight, but they are top-reflection even. The full weighted SO(3) condition above also characterizes possible additional cancellations beyond this sufficient Fourier rule.

## Sharp guaranteed regularity at the corner

For compact tests, mere Fréchet differentiability *at the full collision* (without any Hölder modulus on the derivative elsewhere, or even a derivative away from the collision) guarantees ratio-uniform zero. Remove the affine tangent times a symmetry-invariant bump. The residual bound is ρ ω(ρ), ω(ρ)→0, on the corner scale ρ=max(|y|,|x−y|), with |x|=s≤2ρ. At fixed s, the existing actual spectator shell bound is C s ρ^−2 uniformly in b,c (use |Δ|≤C s min(|y|,|x−y|) and the R_t≤r^−3 envelope). The absolute pairing over shell ρ≈2^j s is at most C 2^−j ω(C2^j s). The sum tends to zero by summable domination and pointwise ω→0. Outside a fixed corner neighborhood the same shell estimate is O(s) against a bounded compact test. Integrating the normalized marked Gaussian gives zero as a→0, uniformly in all other lower cutoffs. With remainder O(ρ^(1+α)) this reproduces O(a^(α/2)) for 0<α<1 and O(√a(1+|log a|)) at α=1. Smoothness along open walls is not needed when the compact test is bounded there; their effective spectator trace is zero already.

This guarantee is sharp in order of vanishing: a merely C^(0,β) bound for 0<β≤1 does not suffice. Take
     
    W_β(x,y)=χ(x,y) overline{Δ(x,y)} (|x|²+|y|²)^((β−2)/2),  W_β(0,0)=0,
     
smooth away from the corner and Hölder β by homogeneity and bounded angular derivatives of its degree-β factor. For β=1 this is Lipschitz and its limit is finite positive and ratio-dependent. For 0<β<1 the pairing along widths (a,b,c)ε scales as ε^((β−1)/2) times a strictly positive convergent scaled integral, so can diverge; it still has zero open-wall trace. The scaled integrability at fixed ratios is even stronger in large Y than the β=1 bound. Thus there is no lower standalone Hölder exponent sufficient for universality. The exact critical criterion applies to germs with a well-defined first homogeneous blow-up profile; absent such a profile, ordinary Lipschitz regularity alone allows nonuniversal subsequences.

No numerical cubature, no implicit identification with pre-ear entry 10. All formulas are for the genuinely archived position kernel with its marked orientation and normalized Gaussian. The local criterion exposes precisely what would need to be checked about an actual ear spectator.

An explicit nondifferentiable but universal critical germ is H=Δ/√(|x|²+|y|²) (rather than its conjugate): ΔH has transverse weight −2, so its full weighted orbit average vanishes identically. Thus differentiability is a sharp guarantee for a regularity class, not a necessary property of each individual successful spectator.
