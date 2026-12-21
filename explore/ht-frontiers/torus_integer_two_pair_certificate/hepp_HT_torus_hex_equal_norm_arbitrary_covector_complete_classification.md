# Equal-norm hexagonal shortest triples: complete arbitrary-real-covector classification

Consider the same fixed normalized paired scalar torus contrast on a reciprocal hexagonal lattice, primitive independent integer sources a,b of equal Gram norm, and any nonzero real covector d (not necessarily prescribed, algebraic, or rational). In common orthonormal physical coordinates write (d=κ_+(a+b)+κ_-(a-b)). The geometrically shortest shell has exactly three pairs. Then:

* If κ₊≠0, the geometric action survives by jet 3; when an equal-sign pair appears it survives already at S1.
* If κ₊=0, the complete contrast is identically zero **iff** the two source lines, with their equal source lengths, are related by an isometry of the hexagonal lattice. If they are not so related, the geometric action survives by jet 80. This is a fixed-geometry assertion, not a scope extension to arbitrary unequal norms or moving ties.

## Nonzero even covector

An E pair at equal norms has S=A+B=0 in its unit-label frame. Its exact first jet is a nonzero multiple of the longitudinal d component, which detects precisely κ₊. There cannot be two linearly independent E pairs (otherwise a−b=0). The other pairs' S1 vanish. Without E, each constituent is D, O, or Z. The exact signed (S3-15S2/8) discriminator is proportional to κ₊ with strictly positive multiplier at every pair, and the odd part has zero discriminator. The actual D/O/Z checks, including repeated endpoints, are indexed in hepp_HT_torus_hex_triple_cold_audit_and_checker_index.md. Sum over the three tied pairs to see no cancellation of that discriminator, hence at least one of S2,S3 survives. This does not need an algebraic covector.

## Orbit equality and exact odd cancellation

For κ₊=0, take d=a−b after dividing out its real nonzero scalar. At equal norms the source numerator of each paired circle link is a common radial factor times (x_a²-x_b²), and
[
 \frac{x_a²-x_b²}{P_a P_b}=\frac{P_a^{-1}-P_b^{-1}}{4ρ²},\qquad x_i=w·i.
]
The individual denominators depend on the source line and norm, not its sign. If the lines are in the same hexagonal isometry orbit, the two terms cancel exactly by change of variables across the complete lattice, continuum, and Gaussian-Abel origin convention. The formal and prescribed real-average contribution is equally equivariant, hence the actual contrast is identically zero. The isometry need not be the source-exchange reflection itself.

## Off-orbit implies a unique off-axis pole

First, a common absolute projection magnitude along two shortest frame directions would already imply the same orbit. Rotate the second direction onto the first by a hexagonal lattice isometry. Two vectors of equal length with the same absolute projection on that axis are mapped to each other, up to sign, by its transverse mirror and possibly central inversion. Both are lattice symmetries. Thus off-orbit equal-norm source lines have disjoint signature sets across the entire triple.

No resonance can occur in the off-orbit case. For E or O, the orthogonal source-exchange reflection fixes the corresponding shortest line setwise (its eigenlines are a+b and a−b). The reflections in a shortest axis and its perpendicular are both symmetries of a hexagonal lattice, so the source lines would be in the same orbit. For Z, the perpendicular source has basis labels (0,±1) by primitivity, hence is a shortest direct-lattice source: its squared norm is the common factor times 1 in the form (u²+uv+v²). The only integer solutions of (u²+uv+v²=1) have |v|≤1 by completing the square and are the six signed shortest direct vectors. Equal length forces the other source into the same orbit. This is exactly where primitivity is used in the Z argument.

Both sources consequently have fully distinct nonzero labels in every pair. For each source, intra-source equal absolute projection magnitudes in two directions imply its line is perpendicular or parallel to the third; perpendicular would violate nonzero labels. If both sources were parallel to some shortest axis, their equal lengths and hex rotational symmetry would again imply the same orbit. So an unaligned source has distinct intra-source absolute projections, none horizontal. Since cross-source signature sets are disjoint, a genuine isolated off-axis pole of its top generator survives the sum of all three frames. The explicit degree ≤80 numerator bound then controls the first nonzero jet, as in hepp_HT_torus_hex_triple_general_source_scope_and_equal_label_closure.md. Although d was initially arbitrary real, on the odd line it is a real scalar multiple of the normalized algebraic vector a−b; divide out that scale before using transcendence of π. In the same normalized coordinates the hex Gram is algebraic even if its absolute common lattice scale was arbitrary.

This completes the equal-norm arbitrary-covector classification. It neither extrapolates the odd-only zero statement to unequal norms nor establishes the general arbitrary-covector unequal-norm O/Z mixed triple.

## Portable source-orbit check

In the oriented reciprocal basis with cosine −1/2, source projection columns transform by (R:(n,p)\mapsto(-p,n+p)) and (M:(n,p)\mapsto(n,-n-p)), the 60° rotation and shortest-axis mirror. To test the condition, compare b to the twelve signed-vector possibilities (R^j a,MR^j a), j=0,…,5. Central inversion is already (R^3). Exact elementary verifications:

Run `python hepp_HT_torus_hex_equal_norm_arbitrary_covector_complete_classification_replay_1.py` from this directory.
