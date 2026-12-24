# Two unbounded mixed two-pair sectors with exact fourth-jet closure

Work at a fixed planar lattice with exactly two geometric shortest reciprocal pairs, primitive independent integer sources, and arbitrary nonzero real covector in the normalized paired scalar real contrast. Let D mean distinct nonzero absolute projections, O opposite nonzero, Z one zero. This extends the finite-small-label scope of [hepp_HT_torus_mixed_distinct_opposite_zero_square_and_small_label_families.md](hepp_HT_torus_mixed_distinct_opposite_zero_square_and_small_label_families.md) without extending it to all labels. In both sectors below the original geometric action survives by S4. Three-way ties are not used.

## D/Z with N=|p−1| or |p+1|, every |p|≥2

Use projection rows (N,0) and (p,1) in the integral reciprocal basis and |t|<1/2. The coefficient normalization and C2=[(2π)²]S4 are exactly those of the cited earlier proof. Let x=det(S2,S3), y=det(S2,C2), both with admissibly nonzero denominators cleared. The constant coefficient of x is nonzero for every admissible integer label. Thus a possible joint low-jet zero has algebraic cosine t.

On each of the four signed rays (N=p−1,p+1,1−p,-p−1) (retain only N>0), an exact polynomial gcd known over Q(p) contains respectively ((t−1)^2,t−1,(t+1)^2,t+1). To prevent a specialization gap, divide these exact monic factors from both x and y over Q[p,t] and compute the resultant of the quotient polynomials. The contents removed are exactly proportional to (p(p−1)^8) or (p(p+1)^2), nonzero for |p|≥2. On p−1/1−p rays the remaining resultant factors have degrees 2 and 4; translating (p=±(2+s)) gives strictly positive coefficients in both, so no allowed integers vanish. On p+1/−p−1 rays the factors are powers of p,p±1, a factor p²+1, and one degree-42 factor with **no root modulo 7**; therefore again all allowed p are excluded. This proves the entire diagonal/rank-balance family, not just a generic-in-p branch. Since the only removed t factors have t=±1, there is no physical common root.

## D/O controlled almost entirely by one difference ratio

Use projection rows (N,−N) and (p,q), N>0, with p,q≠0 and p≠±q. Let (R=(p+q)/N), (V=(p−q)/N); both are nonzero. The complete low-rank determinant (x=\det(S_2,S_3)), up to nonzero factors, is a **quintic in the cosine whose coefficients depend only on V, not on R**:
\[
\begin{aligned}
 X_V(t)={}&1664V^4 t^5-(1872V^6+3712V^4+31488V²)t³\\
 &+(1872V^7+768V^5+30720V³+9216V)t²\\
 &+(20736-351V^8-1368V^6-2272V^4-20352V²)t\\
 &+72V^7+96V^5+384V³+4608V.
\end{aligned}
\]
Its degree is exactly five for V≠0. In particular (X_V(0)=24V(V²+4)(3V^4−8V²+48)\ne0). For **any rational (V\ne0) for which (X_V) is irreducible over Q**, the two low jets and the physical fourth jet cannot all vanish, **for every admissible R**.

The fourth-jet phase row is derived from the true O beta-face C2 and the distinct top rational generator, not by inserting opposite labels into a distinct denominator. In original (pre-rescaling) covector coordinates the repeated O phase term uses N³ (covector N and phase N²). It is convenient in the calculation to divide both source frames by N and multiply d by N simultaneously. The S2/S3 formulas in pairings are homogeneous of degree zero, and top C2 scales by N² in both rows after this matched transformation: for the distinct generating function use (T_N(z)=N^{-2}T(Nz)), and the O term follows by its exact endpoint marker N K. This common nonzero global factor is irrelevant in the determinant. No physical unit-integer endpoint assumption is made for the derived rational ratios p/N,q/N.

After clearing only nonzero geometric denominators and removing factors R²,V²,t±1, the determinant y=det(S2,C2) has form (A_V(t)R²+B_V(t)) of degree ≤7 in t. Neither A nor B nor their rank is assumed generic. In the exact polynomial division modulo (X_V) form the five rational coefficient rows of the two remainders of A and B. Their coefficients only have powers of V in their variable denominators. The numerator polynomials in V of the minors from orders (0,1) and (0,2) have gcd 1, checked explicitly in replay B. Consequently the remainder vectors are independent for every V≠0. They cannot combine to the zero polynomial for any R². If (X_V) is irreducible, any characteristic-zero common root would force polynomial divisibility, impossible.

This scope is genuinely unbounded in both source labels. For example, if N is prime to 7 and (V\equiv ±3\pmod7), then the degree-five reduction of (X_V) is irreducible; every admissible R is covered. Other explicit full congruence rows certified below are V≡±1 mod11, V≡±6 mod17, and V≡±5 or ±9 mod19, with N prime to the given prime. These are sufficient tests, not a claim about all reducible or irreducible behavior in the omitted residues.

## Transfer to actual S4

In either sector, if a nonzero real covector kills S2 and S3, t is algebraic and y≠0. The S2 row is nonzero, so its one-dimensional kernel has algebraic direction; divide out any arbitrary real common scalar. Since C2 is then nonzero, the full S4 is a nonzero algebraic Laurent polynomial in K=2π, whose value is nonzero by transcendence. The strictly longer geometric-pair gap and established massless matching then preserve the fixed action. There is no uniformity in moving t, and no claimed closure for general D/O reducible quintics or D/Z labels off the proved rays/small-index subsets.

## Replay A: D/Z diagonal rays

Run the [standalone checker](hepp_HT_torus_mixed_two_pair_unbounded_diagonal_and_quintic_irreducible_classes_replay_1.py).

## Replay B: D/O dimensionless rank and finite-field irreducibility

Run the [standalone checker](hepp_HT_torus_mixed_two_pair_unbounded_diagonal_and_quintic_irreducible_classes_replay_2.py).
