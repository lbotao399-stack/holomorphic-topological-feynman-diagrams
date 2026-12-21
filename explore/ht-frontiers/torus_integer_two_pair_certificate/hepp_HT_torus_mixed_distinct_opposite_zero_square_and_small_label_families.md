# Mixed D/O and D/Z ties: square closure, quartic examples, and finite tests

Use the fixed normalized paired scalar torus real contrast, two and only two shortest reciprocal pairs, independent primitive integer sources, and arbitrary real nonzero external covector. D denotes distinct nonzero absolute projections; O opposite nonzero; Z exactly one zero. This note does not assert a total closure for general labels. It proves:

1. **All square two-pair D/O and D/Z shapes**, at all primitive labels, retain the shortest action by S3.
2. For D/Z and D-row labels (p,1) with p=−3,−2,2,3, **every** admissible positive integer magnitude N in the Z row survives by S4, at all fixed real cosines and covectors. For D/O and D-row labels (p,q)=(2,1),(2,−1),(3,1),(3,−1), the same holds at **every** admissible N in the O row.
3. For either general label family, at most five algebraic values of the cosine can support a joint S2/S3 zero, with the exact polynomials and an order-four finite test supplied below. The all-label arithmetic is not closed.
4. D/Z at N=1,p=2 has a genuine physical t and nonzero covector direction with S2=S3=0, and S4≠0. Therefore a general claim of survival by S3 for all mixed patterns would be false.

## Common geometric and normalization table

Use t for the cosine and h=√(1−t²), and write the covector in the resonant k frame as (D,hE), a basis change only. Along k choose the O labels (N,−N) or Z labels (N,0). Primitivity of the source with zero k projection makes its l projection +1 after orienting l. For O the l labels (p,q) obey gcd(N,p)=gcd(N,q)=1. Both kinds use true integer phase magnitudes.

| Frame / contribution | Source entries | Covector used in formulas | Marker in order four |
|---|---|---|---|
| D/Z resonant k | `(1,(p−Nt)/(Nh)), (0,1/(Nh))` | `N(D,hE)` | `K′=NK` |
| D/O resonant k | `(1,(p−Nt)/(Nh)), (−1,(q+Nt)/(Nh))` | `N(D,hE)` | `K′=NK` |
| D/Z distinct l | `(p,(tp−N)/h), (1,t/h)` | `(tD+h²E,h(−D+tE))` | `K=2π` |
| D/O distinct l | `(p,(tp−N)/h), (q,(tq+N)/h)` | same l covector | `K=2π` |

In particular the O or Z contribution to the coefficient of K² has **N³**, not N², relative to evaluating its unit-label C2 formula on (D,hE): one N comes from the covector and two from the true circle phase marker. This factor is implemented explicitly in the O replay, and split into the Z covector and marker transformations in the Z replay. All lower-order formulas are complete signed sums; x,y below do not compare a pole-only expression to a full physical jet.

## Square and finite reduction

The first relative jet vanishes identically in these mixed patterns. Let x be the cleared determinant of the full shell forms S2,S3 in (D,E), up to constant or admissibly nonzero factors. It is a polynomial of degree five in t. At t=0 its factors, up to nonzero constants, are as follows; set Q=p−q in the O case:
\[
\begin{aligned}
 x_{DZ}(0)&=-24N (N²+p²-1)(N²+(p-1)²)
 [3N^4-2N²(p-1)²+3(p-1)^4],\\
 x_{DO}(0)&=-24N Q(p+q)² (4N²+Q²)
 [48N^4-8N²Q²+3Q^4].
\end{aligned}
\]
For admissible labels these are nonzero by completing squares with strictly positive remainders. This proves the universal square statement and guarantees no specialized x(t) is identically zero. If a fixed nonzero covector jointly kills S2,S3 elsewhere, then t is algebraic and one of at most five candidates for the given labels.

The full fourth jet is a Laurent polynomial in K=2π with algebraic coefficient rows at an algebraic t; C2 is its K² coefficient, coming from the exact top-phase generator on the D pair and the true beta-face weighted residues on the O or Z pair. See [hepp_HT_torus_zero_projection_unique_shortest_rank_four_jet.md](hepp_HT_torus_zero_projection_unique_shortest_rank_four_jet.md) and [hepp_HT_torus_two_pair_opposite_zero_exact_jet4_closure.md](hepp_HT_torus_two_pair_opposite_zero_exact_jet4_closure.md) for the two genuinely resonant C2 rows. Let y=det(S2,C2) after admissibly nonzero denominators are removed. If x(t)=0 and y(t)≠0, the S2 row is nonzero and its kernel fixes an algebraic covector direction after division by arbitrary real scale. C2 on that direction is nonzero, so by transcendence of π the full S4 cannot vanish. This argument does not require that its other Laurent coefficients vanish; nor can the projection normalize N out of the phase factor.

## Exact all-N families

For each of the four D/Z values p=±2,±3 the t-resultant res(x,y) factors into linear factors with possible positive N only |p±1|, an optional quadratic N²+3, and two higher factors. Fixed small primes exclude all integer roots of both higher factors. At the remaining N=|p±1|, the specialized t-gcd is a power of t−1 or t+1, outside the physical interval. The removed contents in t are exactly constant 16 and 4 before making x,y primitive, so no exceptional N is lost by content division.

For D/O rows (2,±1),(3,±1) the corrected resultant (with N³) has two higher factors of degrees 6 and 56. With p=2 their only permitted residue obstruction modulo 2 is N≡0 (or no residue), excluded by primitivity; with p=3 use modulo 3 in the same manner. The linear factors yield no positive integer exception for p=2 and only N=1 or 2 respectively for (3,1) or (3,−1). Both exceptional t-gcds are (t−1)². The contents removed here are fixed nonzero integers, explicitly asserted in the replay. This proves all the stated infinite label families.

At N=1,p=2 in D/Z, the low determinant x includes the factor 13t²+52t−6, with one root in (11/100,12/100). There are exactly two shortest pairs at such t: the Gram in the given integral reciprocal basis is [[1,t],[t,1]], so every vector with both nonzero coordinates has squared length ≥2(1−|t|)>1. The source columns (1,2),(0,1) are primitive independent. At that t the resultant/gcd proof ensures y≠0, hence a genuine nonzero S2-null covector makes S3 zero and S4 nonzero. This establishes a real fourth-order example, not just the upper bound.

## Replays with corrected marker scaling

Both scripts use the rational top-phase generator for the distinct fourth coefficient. The checker also compares the distinct formula against an independent rational witness. The finite-field residue sweeps are over the full finite fields, and the N=exceptional gcds are characteristic zero.

### D/Z
Run the [standalone checker](hepp_HT_torus_mixed_distinct_opposite_zero_square_and_small_label_families_replay_1.py).

### D/O
Run the [standalone checker](hepp_HT_torus_mixed_distinct_opposite_zero_square_and_small_label_families_replay_2.py).
