# Mixed opposite-label/zero-projection two-pair tie: exact fourth-jet closure

For the normalized paired scalar real contrast, take a fixed real SPD lattice with exactly two shortest reciprocal pairs and independent primitive integer sources, allowing any nonzero real covector. Suppose one pair has opposite nonzero projections and the other one zero projection. The complete shortest sector has a nonzero coefficient by S4, so retains its geometric action. This theorem needs no algebraicity assumption on the initial geometry or covector, because the reduced geometric and covector directions are forced algebraic on the nontrivial tune. No claim for moving shape uniformity, tied triples, or other source charges is made.

## Geometry and finite-jet construction

The two shortest vectors form a reciprocal integral basis, by the centered-coset proof. After swapping/ orienting sources and pairs one can take projections (1,−1) along k and (0,m) along l with m≥1; the first magnitude is forced to one by primitivity of the source whose l projection vanishes. Put t=k·l in length-one normalization, |t|<1/2, h=√(1−t²). In the k frame the normalized sources are (1,−t/h), (−1,(m+t)/h). Write the covector as (D,hE) for rational parametrization. In the l frame, swap the active source first, and divide source vectors by m with compensating covector scaling: transverse coordinates are a=(tm+1)/(mh), b=−1/(mh) and the normalized covector is (m(tD+h²E), mh(−D+tE)). Its true repeated phase marker is mK with K=2π, which is required for the S4 phase term. This normalization does not change the common physical relative-jet convention for the two tied directions.

The two kinds both have S1=0. Use exact weighted repeated-edge S2,S3 for O from [hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md](hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md) and the independently checked Z rows in [hepp_HT_torus_zero_projection_unique_shortest_rank_four_jet.md](hepp_HT_torus_zero_projection_unique_shortest_rank_four_jet.md). Each S4 has only K⁰ and K² Laurent powers; the O coefficient is from the direct same-order sparse Gaussian/beta-face replay below, including the simple m=2 circle residue. Let C2 denote the complete shell coefficient of K²; it includes the factor m² on the l-side. All entries of the linear forms S2,S3,C2 in coordinates D,E are rational functions in integer m and t alone. Multiplying by a nonzero dimensionless common normalization does not affect the ranks.

## Exact finite resultant certificate

Form the cleared determinants x=det(S2,S3), y=det(S2,C2) using the common D,E coordinates (discarding only content in t). They are degree 5 and 7 in t. The recorded constant coefficient of x is (24m(m²+4)(3m⁴−8m²+48)), strictly positive for m≥1, so no specialization makes x identically zero. In the exact resultant res_t(x,y), apart from a nonzero rational scalar, the factors are
* m^17(m−2)^5(m+2)^5;
* a polynomial of degree 6 with no root modulo 3;
* a polynomial of degree 56 with no root modulo 17.

The last two assertions are checked on **every residue of their finite fields** in the replay, so neither factor can vanish at any integer m. At m=2 direct specialized gcd of x and y is (t+1)², outside |t|<1/2. Therefore x and y have no joint physical root for any m≥1, with no large-label cutoff or continuum approximation.

If there is a nonzero covector with S2=S3=0, then x(t)=0 forces t algebraic and y(t)≠0 forces the S2 row nonzero. Its one-dimensional kernel gives an algebraic direction for (D,E) after dividing out the arbitrary nonzero real scale. Since y≠0, C2 on that direction is nonzero. The complete S4, after this division, is an algebraic constant plus the nonzero algebraic coefficient C2 times (2π)². It cannot vanish by transcendence of π. Thus the fixed geometric action is retained by jet four, and the standard exact real-average/massless matching transfers the rank result to the actual contrast at the strict longer-shell gap.

## Replay A: independent opposite repeated-face order-four phase coefficient

Run the [standalone checker](hepp_HT_torus_two_pair_opposite_zero_exact_jet4_closure_replay_1.py).

## Replay B: mixed-frame normalization and exact resultant

Run the [standalone checker](hepp_HT_torus_two_pair_opposite_zero_exact_jet4_closure_replay_2.py).
