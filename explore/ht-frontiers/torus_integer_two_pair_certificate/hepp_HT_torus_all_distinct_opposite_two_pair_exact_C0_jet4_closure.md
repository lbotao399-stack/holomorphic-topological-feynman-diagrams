# Complete mixed distinct/opposite two-pair shortest-shell closure

On the fixed normalized paired scalar torus contrast, consider exactly two geometric shortest pairs, with independent primitive integer sources and any nonzero real covector. Suppose one pair is opposite nonzero projection type and the other has distinct nonzero absolute source projections. Then **the geometric action always survives by relative jet 4**. This includes all reducible/irreducible shape tests and all off-square primitive labels; no algebraicity assumption on the original real Gram or covector is imposed. It supersedes the partial D/O results in [hepp_HT_torus_mixed_two_pair_unbounded_diagonal_and_quintic_irreducible_classes.md](hepp_HT_torus_mixed_two_pair_unbounded_diagonal_and_quintic_irreducible_classes.md) and the earlier finite tests. D/Z, general triple alternatives, and moving-geometry uniformity are separate from this theorem.

## Normalize sources and angle without altering the physical phase

Use the reciprocal shortest basis with projection rows (N,−N) and (p,q), N>0, (pq(p−q)(p+q)\ne0), and cosine (|t|<1/2). Put (R=(p+q)/N, V=(p−q)/N), both nonzero. The geometry and same-length expansion convention are as in [hepp_HT_torus_mixed_distinct_opposite_zero_square_and_small_label_families.md](hepp_HT_torus_mixed_distinct_opposite_zero_square_and_small_label_families.md). Retain the true integer endpoint marker (K'=N K), (K=2π), when scaling the O pair to (1,−1). If the raw covector is kept unscaled, its K² contribution carries N³ (a factor N from the covector and N² from (K'^2)). This proof instead uses only the K⁰ coefficient C0 at relative jet 4. Both source frame vectors are divided by N and the covector is multiplied by N. In these normalized covector coordinates the D and O C0 rows, like the S2/S3 rows, are homogeneous of degree zero under undoing the scale. In the D moment expansion this follows directly from center/variance degrees: each K^k term carries k factors of source scale, and its K^0 phase integration divides by k powers of integer projection differences. In the O group the corresponding unit-label coefficient is the constant part of the exact repeated-face polynomial in NK. There is no replacement of a repeated face by a distinct limit, or evaluation of noninteger phase endpoints. Both pairs retain the common physical (h_{\rm W}=ρ/(2πλ)) expansion.

## Exact complete fourth-jet constant part

For the distinct pair, expand both translated triple multipliers and phase variance to relative h_W order four, using native exact simplex vertex moments to select K⁰. The replay derives the general rational C0, clears denominator using powers of n±j,2n,2j, and checks its specialization against the independent index-seven physical residue. For the opposite pair, replay B selects K⁰ using the genuine repeated beta-face moment and yields total
\[
 C_{0,O}=\frac{5DST(8T^4+36T²+23)}{96}
       +\frac{ES(360T^6+1140T^4-1125T²+2236)}{2304},
\]
in unit-label transverse frame S=A+B and T=A−B, normalized covector (D,E).

Both include the simple mass-one residue from circle index m=2. Its K⁰ fourth coefficient at arbitrary frame labels n,j is
\[
 \frac8{27}\left[\frac9{128}D(n+j)
 +\frac38(D(n+j)-E(A+B))\right].
\]
To verify independently, on q(w)=−1 at (w=(-i\sqrt{1+y²},y)), the even multiplier at zero finite-radius is ([D(n+j)(1+y²)-E(A+B)y²]/27). Set (y=\sqrt{h_{\rm W}}z), integrate its product with ((1+h_{\rm W} z²)^{-1/2}) and the excess exponential (1+h_{\rm W}z^4/8+h_{\rm W}²(-z^6/16+z^8/128)+\dots). The Gaussian expectation uses moments 3,15,105 and gives 9/128 and 3/8 respectively as displayed. For O this correction is (-ES/9), already included in the constant 2236 above. The signs and inclusion of the two orientations are those of the common Watson normalization.

## Exact elimination in a single rational difference ratio

In any one length-normalized covector coordinate system let (x=\det(S2,S3)), (z=\det(S2,C0)) for the **complete signed two-pair shell**. First project to the reduced rational variables R,V by the frame identities in the replay. Clearing only admissibly nonzero prefactors gives a quintic (X_V(t)) and a degree-seven polynomial (Z_V(t)), **both independent of R**. The former has nonzero constant (24 V(V²+4)(3V^4−8V²+48)) and leading (1664V^4), so any tentative common lower null has algebraic t. Prefactors removed from the latter include powers of R,V and t±1; none vanish in the stated geometry (nor do any original D label denominators). Replay A derives both polynomials, rather than relying on their numerical values.

The exact t-resultant of (X_V,Z_V) has, up to nonzero scalar, these factor degrees and roots:
* linear factors (V^{27}(V−2)^8(V+2)^8(13V−6)(13V+6));
* (V²+4) and (13V²−4), neither with rational real root;
* one degree-six and one degree-34 factor, with unit leading coefficients and no roots modulo 11 and 19, respectively (exhaustive finite residue checks in replay A).

The latter conditions exclude **rational** V even if its denominator is not a unit initially: a rational root of a polynomial having p-unit leading coefficient is p-integral, and would force a residue root. V=0 is forbidden. At the four remaining rational V values, the exact t-gcd is ((t−1)^2) at V=2, ((t+1)^2) at V=−2, (t+1) at V=6/13, and (t−1) at V=−6/13. All lie outside the physical interval.

Thus a nonzero real covector with S2=S3=0 has algebraic t and (\det(S2,C0)\ne0). Its direction in the S2 kernel is algebraic after dividing by a nonzero real scalar, and C0 there is nonzero. The whole actual S4 evaluated on that direction is a Laurent polynomial in K with algebraic coefficients and nonzero constant coefficient. It cannot vanish at (2π). This conclusion does not require other Laurent powers to vanish. Reintroducing the arbitrary real covector magnitude cannot make it zero. The fixed strict larger-shell gap and massless/real-average matching then give the claimed geometric first action in the normalized paired scalar contrast.

## Replay A: general D C0, mixed determinant, rational exceptional cases

Run the [standalone checker](hepp_HT_torus_all_distinct_opposite_two_pair_exact_C0_jet4_closure_replay_1.py).

## Replay B: independent true O-face C0 and simple-sector check

Run the [standalone checker](hepp_HT_torus_all_distinct_opposite_two_pair_exact_C0_jet4_closure_replay_2.py).
