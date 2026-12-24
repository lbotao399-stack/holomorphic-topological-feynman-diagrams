# General primitive-source hexagonal shortest triple: pole and resonance closures

Use the normalized paired scalar torus contrast (actual minus the specified real Laplace average) for fixed algebraic SPD geometry, three geometric shortest unoriented reciprocal pairs, and independent primitive integer sources a,b. Preserve the standard rational pairings d·a=0,d·b=−1 unless stated otherwise. The covector need not be integral and source index is arbitrary. This note closes all equal-source-norm triples, all triples containing an equal-sign nonzero-label pair, and all fully distinct-label unequal-norm triples. It does not claim full closure for unequal norms with opposite/zero resonances and no equal-sign pair.

## Hexagonal geometry and an unmatched-pole theorem

Take two adjacent pairs as an integral reciprocal basis k,l with normalized cosine −1/2. (The usual shortest centered-coset argument shows integrality, and the third pair is ±(k+l).) All three normalized direction frames have the same scaling, so their local signed top generators sum with common physical prefactors.

Assume every pair has nonzero projections with distinct absolute values between the two sources, and source norms are unequal. For a single source, repetitions among its three absolute projections occur by equality of two squared cosines in hexagonal directions. The source must then either be perpendicular to the third axis (forbidden by nonzero projections) or be parallel to it; in the latter case the repeated magnitude is half its full projection. More explicitly for axis angles 0,π/3,2π/3, equality of the first two magnitudes puts the source line at π/6 or 2π/3, and the other cases follow by rotation. A primitive lattice source parallel to any shortest axis has absolute projections (2,1,1) in some order: for an axis k, the k,l projections are r,−r/2; integrality and primitive gcd force |r|=2. Thus two aligned primitive sources would have equal norms in the common reciprocal-length normalization, contrary to hypothesis. At least one source is unaligned and has a nonhorizontal projection magnitude unique among its three frames. Since the other source has a different norm, its pole signature (source norm, absolute projection) is unmatched across all three top generators.

The isolated off-axis pole theorem of hepp_HT_torus_distinct_top_generator_pole_nonvanishing.md now gives a genuine pole of the full shortest-shell top generator, for any nonzero algebraic real covector (not just the prescribed d). The product of the three degree-28 denominators has degree ≤84 and the summed numerator degree ≤80. Thus a nonzero physical relative jet occurs by **jet 80** by the same transcendence and strict-gap argument. This also supplies a general sufficient test without a norm assumption: any signature unique across all three frames with nonzero transverse component suffices. Genuine resonant phases are not silently inserted into this distinct-node argument.

## Every equal-sign nonzero-label pair under the standard pairings

Suppose some shortest k has labels (N,N), N>0. No other independent pair can have equal-sign equal labels, since a−b would then annihilate a basis. Along either companion forming the hex basis write the integer projections (u,v), and h=√3/2. The E-pair normalized transverse entries are A=(u+N/2)/(Nh), B=(v+N/2)/(Nh). The exact repeated-edge first coefficient under the standard covector pairings is (S_1=(2+8(A+B)/(A-B))/9). It is the only shell S1. If it vanishes, (5A+3B=0). The exact E-pair S3 phase coefficient on S1 tune is a nonzero scalar times (18A²+84AB+18B²+24); here a nonzero scalar follows because the tuned nonzero covector has E≠0 and A+B≠0 (otherwise the norm-equal E pair would have S1=2/9 under standard pairings). Every other pair is D, O, or Z, whose exact S3 is marker-independent; these claims use their actual vertex/face formulas, not a distinct-node limit.

Substitute A=−3B/5. Vanishing of the E phase coefficient would give B²=25/27. In integer projection coordinates this forces
[
 (2v+N)/N=\pm5/3,\qquad (2u+N)/N=\mp1.
]
Thus u/N is −1 or 0, while v/N is 1/3 or −4/3. Primitivity of a in the reciprocal basis forces gcd(N,u)=1 and hence N=1, incompatible with integrality of v. Therefore the shell S3 has a nonzero π² coefficient whenever S1 is zero. All reduced Gram coordinates for a fixed hex angle and integer labels are algebraic (an arbitrary overall scale does not change the real nonzero tuned covector direction). Hence transcendence of π excludes cancellation by the constant part. This closes **every** E-containing primitive hex triple by jet 3, regardless of the other two labels or of source norm equality.

## Equal norms, including zero and opposite labels

E-containing triples are already covered. Otherwise every constituent is D, O, or Z. At equal source norms decompose d=κ₊(a+b)+κ₋(a−b), with κ₊≠0 under the standard pairings since d·(a+b)=−1. In each frame write (p,S)=a+b, P=|a+b|². The exact signed discriminator (S_3-15 S_2/8) is strictly proportional to κ₊ with positive multiplier:
* D uses (2P(13+18p²/S²+9p^4/S^4)/27);
* Z uses the same formula by the independently replayed beta-face identities in hepp_HT_torus_two_pair_scope_ledger_and_mixed_equal_zero_jet3.md (rescale its true nonzero integer label as prescribed there);
* O at equal norms has p=0 and gives (26P/27), from the exact repeated-edge S2 and S3 rows.

The odd component has zero discriminator in each case (for O it vanishes on the axis by reflection). The tied sum is therefore strict with that sign: if S2 cancels, S3 cannot. This proves survival by jet 3 for all equal-norm hex triples under the prescribed pairings. It is not stated for generic arbitrary odd-only covectors.

## Exact symmetry for equal-norm arbitrary odd covectors

An independently useful exact exception is available for any equal-norm sources with d=a−b (or a multiple). In the paired kernel at any circle index, its source numerator simplifies to a radial factor times (x_a²-x_b²), where (x_i=w·i). If (P_i=(J_m+ρ²|i|²)^2-4ρ²x_i²), then
[
 (x_a²-x_b²)/(P_aP_b)=(1/P_a-1/P_b)/(4ρ²).
]
Therefore if the two source lines are in the same lattice-isometry orbit, the entire lattice and continuum contributions cancel exactly by changing variables; the prescribed real-average comparison vanishes as well. This includes hex quarter/third turns and hex reflections, and does not require the source-exchange reflection itself to preserve the lattice. It does not conflict with the standard covector pairing, whose even component is nonzero.

## Exact arithmetic checks

Run `python hepp_HT_torus_hex_triple_general_source_scope_and_equal_label_closure_replay_1.py` from this directory.
