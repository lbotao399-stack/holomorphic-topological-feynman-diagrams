# Two-pair scope ledger and exact mixed equal-label/zero-label closure

This is the dependency audit at the E/Z closure stage; its then-open ledger is not a claim about later packets.

Use two and only two geometric shortest reciprocal pairs of a fixed planar lattice and the normalized paired scalar real contrast, with independent primitive integer sources. Let D denote a pair with distinct nonzero **absolute** projections, E equal-sign nonzero projections, O opposite nonzero projections, and Z exactly one zero projection. Neither pair has both projections zero. Throughout, the two shortest reciprocal pairs form a unimodular basis by the centered-coset proof.

## Ledger in this primitive setting

* D/D is complete at algebraic parameters. Unequal norms with some unequal absolute projection give an unmatched pole signature. If both signatures are individually shared, primitivity forces index two, labels of magnitude one, hence not D/D. At equal norms, unequal signature sets have an unmatched signature with a nonhorizontal center: a horizontal projection has absolute value √M and cannot be the unmatched value in both sets, while a completely disjoint set also contains a nonhorizontal value. Matched sets give the swapped equal-norm classification (or individually matched, impossible in D/D). Dependencies: hepp_HT_torus_compiled_unique_and_isolated_pole_tie_theorem.md and hepp_HT_torus_equal_norm_swapped_signature_two_pair_full_classification.md.
* E/E and O/O are impossible by source independence (a−b or a+b would annihilate a reciprocal basis). E/O is fully handled by the exact matched-axis formulas of hepp_HT_torus_all_covectors_local_unequal_norm_stability.md: finite rank at all t≠0; square t=0 gives only the exact odd reflection exception. This allows phase magnitudes N,M different, unlike individually shared magnitude-one specialization.
* Z/Z must be complementary zero slots. Primitivity makes each nonzero entry magnitude one, and equal reciprocal lengths imply equal source norms. It is a swapped-signature reflection case, already covered.
* E/Z is fully closed below at all real shapes and covectors, with survival by S3. In an open two-pair tie its norms cannot be equal: n=1, companion nonzero m≥1 and equality would force m=2t, impossible at |t|<1/2.
* O/Z likewise cannot have equal source norms in an open two-pair tie: the zero slot and primitivity force magnitude 1 in the O pair, and equality would force m=±2t. Its unequal-norm arbitrary-covector classification remains **open** here.
* E/D and O/D at equal norms are closed over the reals. With E, S1 detects the even d component, and on that tune the E pair vanishes exactly while the D pair has nonzero odd S2. With O, the odd component vanishes on that axis; its even (S3−15S2/8) is strictly positive and adds to the D pair's positive discriminant, whereas the D odd S2 is nonzero. Thus both types have rank by S3. Their **unequal-norm** arbitrary-covector classes remain open.
* D/Z at equal norms is also closed over the reals by the exact zero-label even and odd discriminant formulas replayed below and the distinct-label formulas. The sum of odd S2 is a constant times the sum of the two projected cross terms xy; cancellation would force the two axes to be reflected partners or orthogonal. Reflected partners have the same type, excluded here. Orthogonal would make a square reciprocal basis; the zero-label primitive source then has unit coordinate length, so the equal-norm other primitive source must also be a coordinate unit vector, contradicting distinct projections. Thus rank by S3. Its **unequal-norm** arbitrary-covector class remains open.

This ledger concerns arbitrary covectors under the physical comparison assumed throughout. Numerous remaining prescribed-pairing subcases are already independently closed (including the original unimodular full shortest-shell theorem); no extension to arbitrary other prescriptions is inferred. Three-pair ties and nonalgebraic D/D remain outside this ledger.

## Exact E/Z proof

Orient the equal-label pair k and the companion l so integer projections are (1,1) and (0,m) with m≥1. This is possible after source exchange: the source with zero l projection is primitive, forcing the common k label's magnitude one. Write t for the cosine, h=√(1−t²), and choose k-frame transverse coordinates A=−t/h, B=(m−t)/h. The S1-zero line is D=3SE/2, S=A+B=(m−2t)/h; its nonzero covectors have E≠0. The raw E-pair S2 is then −40SE/9. In the l frame after swapping the active label and normalizing its magnitude m, the transverse coordinates and covector are
[
 a_l=(tm-1)/(mh),\quad b_l=-1/(mh),\quad
 D_l=m(tD+hE),\quad E_l=m(-hD+tE).
]
The true repeated-edge Z-pair S2 formula then gives the complete tuned shell coefficient
[
 S_2=\frac{4E}{27h}F(t),\qquad F=-39m²t+104mt²-8m-36t .
]
Since F is convex, F(0)<0 and F(1/2)=−(39/2)m²+18m−18<0, any S2 zero in the physical interval |t|<1/2 must have t<0. It is an algebraic t (fixed integer m). The exact E-pair third coefficient on the S1 tune is
[
 -\frac{ES}{27}\left[(2π)^2(18A²+84AB+18B²+24)+193\right].
]
The Z-pair third coefficient is independent of its endpoint marker 2πm, with rational coefficients in the normalized frame. Substituting A,B into the phase coefficient yields G/(1−t²), with (G=18m²−120mt+96t²+24>0) for t<0. Also S>0. After dividing by nonzero E, the full shell S3 is a polynomial in π² with algebraic coefficients and nonzero π² coefficient. It cannot vanish by transcendence of π. This argument handles arbitrary real Gram and covector: algebraicity is forced only on the tuned reduced geometry, and the potentially transcendental covector scale E divided out. Fixed larger-pair strictness and the established massless matching complete the physical inference.

## Exact replay A: E-pair resonant S3 phase

Run `python hepp_HT_torus_two_pair_scope_ledger_and_mixed_equal_zero_jet3_replay_1.py` from this directory.

## Exact replay B: E/Z shell algebra and zero-label equal-norm identities

Run `python hepp_HT_torus_two_pair_scope_ledger_and_mixed_equal_zero_jet3_replay_2.py` from this directory.
