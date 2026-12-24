# Complete equal/opposite nonzero-projection classification for one shortest pair

Use the paired scalar real actual-minus-specified-real-average contrast, independent primitive lattice sources, any real nonzero covector, and fixed real SPD geometry with unique shortest unoriented pair. In its orthonormal frame normalize integer projections (N,N) or (N,−N) to (1,1) or (1,−1) by dividing sources by N and multiplying the covector by N only in the relative jet formulas; keep K′=2πN at the true integer endpoints. Write transverse coordinates A,B, S=A+B,T=A−B and covector coordinates (D,E) in that normalized frame. The exact repeated-edge moment formula, not the distinct-node top generator, gives the low-jet formulas in hepp_HT_torus_all_covectors_local_unequal_norm_stability.md. Their implications are global for this fixed one-pair channel, even though the reference theorem for all support strata was local.

## Equal nonzero projections (1,1)

Independence gives T≠0. The actual repeated-edge jets are
[
 S_1=(-4D+6SE)/9,qquad
 S_2=-(K'^2T²/12)S_1+(219SE-466D)/108.
]
Their determinant in D,E is 160S/81, giving strict nonvanishing by S2 for each nonzero covector when source norms differ (S≠0). This argument is over the reals; no algebraicity/transcendence is needed. At equal source norms S=0, S1 is nonzero iff D≠0. When D=0, reflect the transverse orthonormal coordinate (w_y\mapsto-w_y). This exchanges the two sources (1,A) and (1,−A) and changes sign of d. The exact paired kernel is even under source exchange and linear in d. The transverse reflection fixes the Fourier direction, so its Fourier coefficient at **every** harmonic of this axis vanishes, for every circle mode and every radius for which it is defined. The massless/lateral matching inherits this same pointwise reflection: it is already odd before integration, and the chosen direction has no perpendicular branch because N≠0. There is therefore exact axis invisibility, not merely vanishing of an arbitrary number of jets.

## Opposite nonzero projections (1,−1)

Independence gives S≠0. The exact repeated-edge formulas are
[
 S_1=0,quad S_2=S(8DT+3ET²+28E)/18,
]
[
 S_3=-S(144DT³+216DT+54ET⁴+9ET²-1676E)/432 .
]
Their two-row determinant is (16S²T(9T²+38)/243), giving strict nonvanishing by S3 for every unequal-norm shape (T≠0) and real nonzero covector. At equal norms T=0, S2 is nonzero iff E≠0. If E=0, the transverse reflection sends a to −b and b to −a while keeping d horizontal. The exact paired kernel changes sign under reversing both source vectors (the two quadratic pair denominators are unchanged, while the combined source-linear numerator reverses). Thus the same exact complete-axis invisibility holds. These are iff criteria in their channels, since outside the indicated cases an exact low jet is nonzero.

For a unique shortest pair, the nonzero-jet branches imply preservation of the geometric action by the fixed strict-gap comparison theorem. The invisible branches remove the whole geometric shortest sector. They do not assert that any longer mode is nonzero or identify the next action: if the reflection is an integral lattice symmetry the complete contrast may be zero. The zero-projection channel and multi-pair ties are separate. This cleanly distinguishes exact pole-center degeneracy from the previously handled distinct-label algebraic bound.

## Exact rank and reflection replay

Run `python hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification_replay.py` from this directory.
