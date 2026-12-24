# A curved compact sector with nilpotent harmonic transfer and unchanged Schur correction

Use the flat compact complex torus × S¹ rank-two HT cotangent source model with Green homotopy P on nonzero modes and ordinary finite-dimensional color. Let the BASE source be V0=b(z,bar z)dt, an arbitrary smooth periodic matrix-valued profile independent of the circle. Choose a circle-independent formal gauge map U(z,bar z), even and near identity. This is a genuinely curved class whenever ∂bar b≠0. The statements below concern the exact finite-dimensional harmonic transfer and its correction to the cutoff-removed Ward expression, not global gauge invariance of the curved functional.

## Curvature-corrected finite-rank Ward term

Let D0=Q+V0, D=U^(-1)D0U=Q+V, C0=D0², C=D²=U^(-1)C0U. Let i_V,p_V,h_V,L and base versions i_0,p_0,h_0,L_0 be as in hepp_HT_compact_harmonic_Schur_Berezinian_completion.md, so
D i_V=i_V h_V+L C i_V,  p_V D=h_V p_V+p_V C L,  h_V²=p_V C i_V.
Set A_U=p_0 U i_V and F=U^(-1) dot U. Here p_0 is the TRANSFERRED base projection, not the bare harmonic projection p. Define the finite maps
X=p_0 U L F i_V,
Z=h_0 A_U−A_U h_V=p_0 U L C i_V−p_0 C0 L_0 U i_V,
Y=p_0 C0 L_0 U L F i_V−p_0 U L C L F i_V+p_0 U L F L C i_V.
Then direct differentiation, using DL+LD=I−i_Vp_V+LCL, gives
dot A_U=A_U(p_V F i_V)+h_0 X+X h_V+Y.
Taking the finite supertrace of A_U^(-1) dot A_U eliminates the anticommutator part and yields
d log Ber A_U=Str_H(p_V F i_V)+Str_H(A_U^(-1)Y+A_U^(-1)Z A_U^(-1)X).
Thus the transport factor always removes the bare Π term along the orbit; in general the two displayed finite-rank corrections survive and are linear in the pulled or base curvature. The corrected response is the bulk one-curvature trace plus these finite-rank curvature terms. This formula does not infer nilpotence from variance cancellation.

## Explicit nonflat criterion for vanishing projected curvature

In the specified class write
V=a dbar z+b^U dt,   a dbar z=U^(-1)bar∂U,   b^U=U^(-1)bU,
C=U^(-1)(bar∂ b ∧dt)U.
Every transfer map from or to a harmonic mode uses only circle momentum zero: all profile multiplications are circle independent. In this sector P has holomorphic contraction only and cannot remove a dt factor.

On exterior degree zero, i_V agrees with the lift of the pure tangential gauge potential a dbar z: the P b^U dt term annihilates every scalar input. Its lift is
i_V^(0)=U^(-1)⟨U^(-1)⟩^(-1),
where ⟨·⟩ is normalized complex torus averaging; this is the unique formal pure holomorphic closed lift of mean identity. On top exterior degree, p_V agrees with the transfer projection of the same pure tangential gauge potential: P leaves a dt factor and the following b^U dt wedge is zero. Its coefficient map is
p_V^(2)(ξ)=⟨U⟩^(-1) ⟨U ξ⟩.
To verify this, the pure gauge projection annihilates D_a-exact top forms, which after multiplication by U are the zero-mean bar∂ top coefficients at circle momentum zero. Its action on a constant top form is identity since P kills constant modes, fixing the average normalization. All inverses are understood formally near identity.

Projected curvature can only map exterior degree zero to degree two. For that matrix the preceding two formulas give exactly
p_V C i_V = ⟨U⟩^(-1) ⟨∂bar b⟩ ⟨U^(-1)⟩^(-1)=0.
The torus derivative averages to zero. This argument does not require b(z) at different points to commute. Consequently h_V²=0 along this orbit despite the genuine pointwise curvature. At the base the transferred h_0 is multiplication by ⟨b⟩dt on H (a second normal wedge in the transfer vanishes); if b has mean zero then h_0 itself is zero. The nilpotence statement does not set C to zero.

## Why the curvature corrections to the finite Jacobian vanish here

On the same circle-zero sector every P/L contracts only in the holomorphic exterior direction. Every connection multiplier, gauge source, transfer map, A_U and its formal inverse therefore preserves OR RAISES normal exterior degree; none decreases it. This includes A_U^(-1) because A_U is a filtration-preserving matrix near the identity. Each term of Y and Z contains one factor C0 or C, which raises dt degree by one strictly. Consequently A_U^(-1)Y and A_U^(-1)Z A_U^(-1)X are off-diagonal with respect to normal degree, or zero. Their finite harmonic supertraces vanish separately. Thus the same Schur transport factor cancels only the bare harmonic projection term, with no extra finite-rank curvature correction in this class. Indeed the bare harmonic trace itself also has the unused normal-generator cancellation for circle-independent profiles; the matrix transport proof is stronger in identifying all potentially present correction factors and the nilpotence separately.

No conclusion of bulk Ward response vanishing follows. The bulk trace is not constrained to circle momentum zero as a harmonic transfer circuit is, and projected curvature vanishing is a statement about the finite differential only. This sufficient class is a precise curved compatibility result for the cutoff-removed Schur completion; it is not a general curvature identity or a physical anomaly claim.
