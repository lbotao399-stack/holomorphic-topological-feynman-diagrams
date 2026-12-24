# Compact complex torus × circle: genuine finite-rank harmonic gauge defect

Work in the flat rank-two HT cotangent matter complex on a rectangular flat complex torus times a flat S¹. Use finite-dimensional ordinary color, smooth periodic profiles, positive heat cutoffs, and a fixed finite coefficient of the formal source and true gauge orbit. This note addresses the compact harmonic term, not a physical anomaly or a prescription for integrating zero modes.

## Exact retained projection

Let Π project onto spatially constant forms (with all exterior and color components retained). It is the flat harmonic projection. The derivative propagator P_(ε,L)=∫_(ε)^L Q*H_t dt converges at its upper end exponentially because Q*Π=0. In contrast K=[Q,P]_+=H_ε−H_L and H_L→Π, not zero. The upper term is genuinely finite rank. The local lower cutoff estimates of the flat product apply on the periodic covering: for bulk and heat words count actual arms after profile fusion, use quadratic holomorphic/normal parity for two arms, odd subtraction for three, and power counting for four or more. The heat kernel near short time is the periodized Euclidean kernel; separate factor inversion on the product and joint reversal give the same subtractions, with bounded smooth periodic Taylor remainders. At large time use the positive spectral gap on nonconstant modes for each derivative arm and for H_L−Π. Thus coefficientwise the lower H_ε−I contribution vanishes, and the only surviving heat part is −Π. These are scalar trace limits at fixed formal order.

In the notation of the all-order pullback identity, the compact limiting first orbit derivative of the background-subtracted source functional is
∂_i Δ/κ = Str(L_U(V) C(V) L_U(V) b_i)
− Str([R_U(V) UΠU^(-1) S_U(V) − R_U(0) UΠU^(-1) S_U(0)] b_i).
Here R_U,S_U and L_U use the limit of P on nonzero modes, and b_i=(∂_i U)U^(-1). The projection term is finite rank coefficientwise; at fixed external order its composition with the local smooth profiles and P is well-defined. Higher true gauge derivatives act on all pulled factors but not on the original fixed curvature. The background subtraction removes the common pure-gauge orbit expression, not the V-dependent dressing of Π.

## A nonzero harmonic coefficient, even for a flat scalar source

Take scalar color. Choose orthogonal nonzero reciprocal-lattice wavevectors p along a real complex-torus axis and q along the topological circle. Let the three labels be
A=e^(ip·x) dbar z,   B=e^(iq·x) dt,   f=e^(−i(p+q)·x).
Both degree-one forms A,B are closed and exact periodic forms, and abelian V=t_A A+t_B B is flat. At the reference orbit U=I, the only possible variation term at the coefficient ABf is the harmonic defect. The background projection E(0)=−Π has no AB component.

Use normalized Fourier modes and let v_k be the two-component contraction symbol of P at nonzero k, namely the Q* multiplier divided by the heat Laplacian eigenvalue; at zero k set it to zero. Then v_(−k)=−v_k, and for the chosen orthogonal pair,
v_(p+q)=a v_p+b v_q,   a=|p|²/(|p|²+|q|²), b=1−a.
The two vectors v_p,v_q are independent; denote Δ=det(v_p,v_q) in the ordered exterior basis (dbar z,dt). Expand RΠS at order AB, with R=(I+PV)^(-1), S=(I+VP)^(-1). There are three placement classes, each combined over which of A,B is at its first label:
(PV)^2 Π f contributes Δ;
PV Π VP f contributes 2Δ;
Π (VP)^2 f contributes Δ.
For the first class the ordered contractions are (v_(p+q), v_q), or (v_(p+q), v_p) with swapped wedge polarizations, giving aΔ and bΔ. For the middle class the contraction pairs are (v_p,v_(−q)) and (v_q,v_(−p)); the two exterior wedges first combine to the rank-two volume form, and its degree-one supertrace gives Δ in each order. For the last class one cyclic move of the first degree-one wedge uses a minus, and the two contributions are bΔ and aΔ. The Fourier trace in each word is a single allowed starting mode because Π forces its slot momentum to zero; total momentum p+q−(p+q)=0. There is no volume factor with normalized plane waves and ordinary multiplication by the displayed exponentials.

Thus the coefficient of Str(RΠS f) is exactly 4Δ≠0 and the surviving defect in the Ward response is −4κΔ. With the common convention v_p=−i times a positive multiple of the first basis vector and v_q=−i times a positive multiple of the second, Δ is strictly negative real. Real-profile variants choose cos(p·x), cos(q·x), and cos((p+q)·x) in the same respective polarizations; the two simultaneously conjugate matching triples contribute equally and give one quarter of the displayed complex pure-mode result. Nonmatching triples vanish by translation invariance. In all cases C=0: the effect is a harmonic basis/projection contribution in the unrepaired source functional, not nonflat curvature or a UV divergent term.

## A sufficient vanishing class

For labels independent of the topological circle coordinate (including the gauge parameters), all space-dependent products and exponentials remain so. In a trace word containing Π, internal topological momentum is zero on the Π edge and stays zero around the entire cycle because no source transfers it. Every P contraction is then purely holomorphic. If any tangential-form degree balance permits a diagonal term, the unused topological exterior generator is an identity spectator; otherwise the term is off-diagonal. Either way the rank-two supertrace is zero. This concrete class has no harmonic defect even though the operator Π exists. At arbitrary Fourier support, lack of total external momentum matching also forces that coefficient to vanish, but absence of zero proper partial sums is NOT sufficient: those partial sums allow, rather than obstruct, ordinary P factors adjacent to a zero-mode cut.

Thus the background-subtracted one-curvature formula really needs the finite-rank zero-mode correction on a fully compact product. No integration over harmonic fields, effective gauge-invariant determinant completion, or physical anomaly claim is made here.
