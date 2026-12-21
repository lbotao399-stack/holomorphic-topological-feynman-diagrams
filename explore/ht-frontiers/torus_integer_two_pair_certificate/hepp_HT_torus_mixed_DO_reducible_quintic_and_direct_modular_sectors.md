# D/O mixed ties beyond the irreducible-quintic hypothesis

Use the conventions of [hepp_HT_torus_mixed_two_pair_unbounded_diagonal_and_quintic_irreducible_classes.md](hepp_HT_torus_mixed_two_pair_unbounded_diagonal_and_quintic_irreducible_classes.md). Two and only two shortest reciprocal pairs have labels (N,−N) and (p,q), where N>0, p,q nonzero and p≠±q, and primitive source columns. Define (R=(p+q)/N), (V=(p−q)/N). The complete second/third determinant reduces to a quintic (X_V(t)); the complete (S2,[K²]S4) determinant, after admissibly nonzero factors, reduces to the polynomial (Y_{R,V}(t)=A_V(t)R²+B_V(t)). The proof uses all signed physical contributions and the correct raw O scaling N³. As before, ruling out simultaneous roots of X,Y at the physical cosine implies survival by S4 for arbitrary real nonzero covectors, by algebraic tuning and transcendence of π.

## A truly reducible characteristic-zero family: V=±2

For V=2 the quintic factors, up to nonzero constant, as
\[
 (t-2)(t-1)^2(13t²+52t-6).
\]
For V=−2 reflect t. Only the displayed irreducible quadratic has a root at |t|<1/2, exactly one. Reducing the mixed fourth-jet polynomial modulo the quadratic gives, for V=2 and up to nonzero constant,
\[
 (13190031735R²-24261291352)t-1479903780R²+2725458272.
\]
Its two coefficient polynomials in R have rational gcd 1; for V=−2 the constant signs reflect and give the same conclusion. Therefore Y cannot vanish at a root of that irreducible quadratic for any rational R. This closes both entire unbounded V=±2 families, not just a single (p,q,N) selection. They also provide truly fourth-order shells: at the physical root of X, nonzero y guarantees S2 is a nonzero row. Its one-dimensional real null direction kills S2 and S3, while S4 survives. For example N=1,p=3,q=1 is primitive and realizes V=2; the normalized Gram [[1,t],[t,1]] has exactly the two axes as shortest for |t|<1/2. No quadrature gap is involved.

## Direct modular packages, even when the quintic factors modulo the prime

Let the prime in the table be coprime to N. Whenever the rational residue V mod that prime lies in the listed set, the characteristic-zero polynomials X,Y have no common root for **any** R in Q with denominator dividing N. The table checks gcd over each finite field for **every** R residue, rather than assuming irreducibility of X.

| Prime | All-R allowed V residues |
|---:|---|
| 5 | 1,4 |
| 7 | 3,4 |
| 11 | 1,3,8,10 |
| 17 | 1,3,4,5,6,11,12,13,14,16 |
| 19 | 1,5,8,9,10,11,14,18 |
| 23 | 3,4,7,9,10,11,12,13,14,16,19,20 |

For example at V=3 mod17 the reduction of X factors with degrees 2 and 3, yet the table still excludes common roots; this is not a restatement of the irreducibility filter. To justify reduction even for irrational t, X's leading coefficient is a p-unit at each listed residue and its coefficients are p-integral. Therefore any algebraic common root is p-integral in each embedding into a finite p-adic extension. Reducing in its residue field would give a common root of the displayed polynomial reductions, contradicting gcd 1. The removed normalization factors were nonzero over characteristic zero in the physical regime; Y is the polynomial after their removal, even if some removed factors happen to become zero modulo p. This certificate does not infer divisibility from vanishing of the un-stripped determinant mod p.

This does not classify all reducible X_V over Q. In particular if V falls outside every certified modular class and is not ±2, an algebraic real root of a genuine proper factor still needs a separate rank check. For any exact given V,R the remainder/gcd method is finite.

## Replay

Run the [standalone checker](hepp_HT_torus_mixed_DO_reducible_quintic_and_direct_modular_sectors_replay_1.py).
