# Fifth W6 physical fibre: full relative q-bar transfer, including the Tate product

Scope: exact comparison for the single u=t34 fibre after the fourth t transfer. No whole-graph ordinary filtered claim; no new residue computations. Inputs: complete Φ_i from period_w6_fourth_fibre_formal_transfer.md and the proven opposite u residues of G3 from period_w6_sixth_actual_paired_G3_projection.md.

For fixed later positive outside variables let h=b−g, j=f−g, and set ξ=g/h, η=j/h, κ=g0/h with g=g0+du. Then ξ traverses κ→∞ as u traverses 0→∞. After the rational IBP exact parts, the three surviving weight-three channels are
  K1=∫_(κ)^∞ Φ1 dlog(ξ+1),
  K2=∫_(κ)^∞ Φ2 dlog ξ,
  KΔ=∫_(κ)^∞ Φ3 [dlog ξ−dlog(ξ+1)].
This is a formal relative simple-pole decomposition of the rational u forms: higher poles are dQ and lower weight under the same physical tangential IBP. The G3 pair uses opposite residues before integrating either term separately.

Put q=κ/ξ, with chronological letters A=−κ(1+η)/η, B=−κ, F=−κ/η and 0. Let L_a(q)=I(0;a;q), including L_0(q)=log q at tangent 1. The reversed q interval is (0,1); the corresponding outer one-forms are respectively ω0−ωB, ω0, ωB. Although q~(g0/d)u^-1 near the original upper endpoint, no tangent log term changes the assembled transfer: Φ1 vanishes at q=0; Φ2 has exactly zero formal limit (±ζ2 and ±D(1/(1+η)) cancel in pairs and the first log factor vanishes); and the paired measure for Φ3 is regular at q=0, where only log powers occur. These statements hold as formal endpoint limits, not numerical relations.

## Complete q transfer identities

Let P=(1+η)ξ+η, D(z)=Li₂(z) in the formal relative path algebra. First Φ1=D(−1/P) starts at q=0 with zero. Its argument dlog is ω0−ωA and its log-complement is L_B−L_A, so its full q word sum is −∫(L_B−L_A)(ω0−ωA). Appending ω0−ωB gives exactly the Brown simple-pole transfer on the K1 channel.

For Φ3=D(−ξ²/P), set C=log κ−log(1+η). Inversion in the relative path algebra gives
  Φ3=−D(−P/ξ²)−(1/2)(C−L_0−L_A)²−ζ2.
The inverse argument starts at zero, its dlog is ω0+ωA, and its log-complement is L_B+L_F. Thus the complete paired KΔ consists of the four words I(0;p,q,B;1) with p∈{B,F}, q∈{0,A}, coefficient +1; the four words I(0;p,q,B;1) with p,q∈{0,A}, coefficient −1; two words C I(0;p,B;1) for p∈{0,A}; and the product −(C²/2+ζ2) I(0;B;1). This is the full degree-three expression, including the last Tate product. The latter is a permanent constant ζ2 times a lower path word, so subsequent coproduct projections may kill it, but it must not be discarded in a claim of exact filtered equality.

For Φ₂ the four moving dilog complements, in their order from the generic Φ₂ formula of the fourth note, have q-log word parts
  L_0+L_A−L_B−L_F, L_A−L_B, L_0−L_F, L_B−L_A.
The corresponding dlogs of their arguments are
  −ωB−ωF, ω0−ωB, −ωF, −ωA.
The sign with which each complement times its dlog enters dΦ₂ is +,+,−,+; the remaining Li₂(1/(1+η)) has no q derivative. Write P1=L_F−L_A and Q1=log(η/(1+η))+L_B−L_A for the two product logs, so subtract Q1 dP1 + P1 dQ1. The three nonzero complement constants are C1=log[(1+η)/κ], C3=log(η/κ), C4=log[η/(1+η)], with C3=C1+C4. On substitution the only remaining constant term in dΦ₂ is −C3 ωB. Integrate from q=0 (formal Φ₂(0)=0, as checked above), then append outer ω0 to compute K2. This reproduces the exact moving constant required in later η and κ transports; keeping it until the justified final projective coproduct is essential.

All steps are rational substitutions, shuffle, the formal dilog identities proved in the fourth-fibre note, and ordinary relative word appending. Thus this is an additional explicit single-fibre comparison of the Brown path transfer and the nested q representation, with common physical endpoints and the complete product filtration. The comparison stops here; it is not evidence by itself of ordinary MZV weight≤8 for the full graph.
