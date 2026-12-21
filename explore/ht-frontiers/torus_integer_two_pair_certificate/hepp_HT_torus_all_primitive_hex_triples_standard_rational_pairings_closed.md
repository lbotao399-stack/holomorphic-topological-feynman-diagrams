# Every primitive hexagonal shortest triple retains the geometric action under standard pairings

Fix the normalized paired scalar real contrast (actual minus specified real lateral average), independent primitive integer sources a,b, and the rational covector fixed by d·a=0,d·b=−1. Suppose exactly three unoriented reciprocal pairs are geometrically shortest. Then **their complete signed shell always has a nonzero jet**, with geometric action (2π\lambda). In the proofs so far the upper relative jet is 80 for fully distinct labels, 3 if an equal-sign or opposite-sign projection occurs, and 2 if a zero projection occurs and no equal-sign one does (for the unequal-norm case treated below). This does not claim arbitrary covectors, no effect from tied shells in general, or uniformity in moving geometry.

The dependencies and analytic scope are the fixed-Gram massless/real-average matching and strict higher-shell comparison, and hepp_HT_torus_hex_triple_general_source_scope_and_equal_label_closure.md. That prior note closes all equal-source-norm triples by jet 3, all E-containing triples by jet 3, and all fully distinct unequal-norm triples by isolated top-generator pole and algebraic Laurent coefficients. The normalized hex Gram is algebraic since its cosine is −1/2; arbitrary overall lattice scale does not affect the dimensionless finite jets. Here close the residual cases: unequal norms, no E, at least one O/Z. Letters D,E,O,Z denote distinct nonzero absolute, equal nonzero, opposite nonzero, one zero labels, respectively.

## Hex frame and the zero-projection branches

Choose k,l as integral reciprocal shortest basis with cosine −1/2 and oriented third pair k+l. For a source with projections (n,p) in that basis, its transverse coordinates in the three length-normalized frames are
[
 (p+n/2)/h,\quad(-p/2-n)/h,\quad(p-n)/(2h),\quad h=\sqrt3/2 .
]
The same applies to b independently. The signed formulas below are used with true repeated-face normalization, not obtained by substituting zero or opposite labels in the distinct cubic.

For Z, the first formula branch below treats the case in which the **second** source has the zero projection. The first-source-zero case requires the separately computed swapped covector pairing and is treated just after it. Orient k and select l from the two 120° neighbors so labels are (N,0) at k and (u,1) at l, N>0. The nonzero b-label at l is one by primitivity. A zero of a on either other axis would imply u=0 or u=−N, force N=1 by primitivity, and make norms equal, outside this residual case. With no E, the other two axes are D/D or one O (u=−1 or u=−N−1). For the initial b-zero case the exact second coefficient has the following signs:

* ZDD: up to strictly positive denominator and constant, its numerator in (v=2u+N−2) is
[
 141N^6+(123v²+144v)N^4+(51v^4+96v³)N²+5v^6+16v^5 .
]
It is positive for integers v≥0 or v≤−4 termwise. At v=−1,−2,−3 the coefficients after N=y+1 are nonnegative and the constant is positive, checked below.
* ZOD, u=−1: the denominator is (27N²(N−2)²), numerator twice (5N^6−26N^5+94N^4−192N^3+248N²−160N+64). N=1 is the equal-norm case, N=2 introduces the excluded E; all N≥3 are positive by translating N=y+3.
* ZDO, u=−N−1: denominator (27N²(N+2)²) and the same polynomial with N replaced by −N. Every coefficient is positive.

## Zero on the first source: the swapped covector pairing is not discarded

Now swap the names of a,b to put the active source first only for evaluating the same formulas. The covector pairings in this computational order are **(−1,0)**, not (0,−1). The projection labels and geometry are otherwise exactly the same (N,0),(u,1),(N+u,1). The signed ZDD S2 is proportional with a strictly positive factor to the negative of
[
 75N^6+(93v²+144v)N^4+(21v^4+96v³)N²+3v^6+16v^5 .
]
It is positive inside the minus sign termwise for v≥0 or v≤−6. For v=−1,−2,−3,−4,−5 the respective admissible lower bounds on N can be taken as 2,2,3,2,3. Indeed v and N have equal parity; the N=1 cases at v=−1 or −3 give u=0 or −1 and equal norms, and at v=−5 give u=−2 and O instead of DD. In each of these five cases substituting N=y+lower gives all positive coefficients. Therefore ZDD S2 is strictly negative.

For ZOD the actual S2 has numerator −2 times (G(N)=3N^6−14N^5+34N^4−32N^3+8N²+32N−64) with the same positive denominator as for the other pairing. As before N≥3, and translating N=y+3 gives all positive coefficients in G. For ZDO use G(−N), positive at all N≥2 by shifting N=y+2; its isolated value G(−1)=−5 is nonzero. Thus this case also always gives a nonzero S2. These checks separately cover both genuine placements of the Z source.

## Opposite pair with no zero or equal pair

Choose projections (N,−N) at k and (u,v) at l, N>0. Put P=u+v and W=u−v+N; independence gives P≠0, and choosing the other 120° oriented neighbor if necessary makes P>0. The other two pairs are D (each sum is P, so cannot be O; Z and E are excluded). Their combined S2 with the O pair is
[
 \frac{2[33N^6+15N^4W²+15N²W^4+W^6+4PW(W²+3N²)²]}
 {27N²(N−W)²(N+W)²}.
]
If it vanishes, W≠0 and it fixes (P=-[33N^6+15N^4W²+15N²W^4+W^6]/[4W(W²+3N²)²]) exactly. The full S3 evaluated on that tune reduces to
[
 \frac{4[9N^6+63N^4W²−9N²W^4+W^6]}
 {9N²(N−W)²(N+W)²}>0 .
]
Indeed writing X=W²/N² gives (X³−9X²+63X+9=X[(X−9/2)²+171/4]+9>0). The denominators do not vanish in the D pairs. This closure uses exact signed shell sums and covers all ODD candidate labels at standard prescribed d.

## Exact replays

### Zero on the second source

Run `python hepp_HT_torus_all_primitive_hex_triples_standard_rational_pairings_closed_replay_1.py` from this directory.

### Opposite with no zero/equal

Run `python hepp_HT_torus_all_primitive_hex_triples_standard_rational_pairings_closed_replay_2.py` from this directory.

### Zero on the first source (swapped computational pairings)

Run `python hepp_HT_torus_all_primitive_hex_triples_standard_rational_pairings_closed_replay_3.py` from this directory.
