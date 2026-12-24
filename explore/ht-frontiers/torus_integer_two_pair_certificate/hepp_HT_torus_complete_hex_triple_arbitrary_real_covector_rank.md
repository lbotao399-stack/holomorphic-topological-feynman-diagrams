# Complete primitive hexagonal shortest-shell theorem for arbitrary real covectors

Fix the normalized paired scalar real contrast (actual minus specified real lateral average), a fixed reciprocal hexagonal lattice, two independent primitive integer sources, and **any nonzero real covector**. The geometric shortest shell consists of the three unoriented pairs of equal length λ. The corresponding geometric action is (2π\lambda).

* **Unequal source norms:** the geometric action always survives. In all resonant projection types it survives by S3 (indeed by S2 for E-containing triples); fully distinct labels have a finite upper relative jet bound 80.
* **Equal source norms:** the complete contrast vanishes identically exactly when the covector is purely odd, (d·(a+b)=0), and the two source lines are in the same hexagonal lattice-isometry orbit. In every other case the geometric action survives, by S3 for a nonzero even component, or by S80 for a purely odd off-orbit covector. This branch, including the exact 12-element source-orbit test, is proved in hepp_HT_torus_hex_equal_norm_arbitrary_covector_complete_classification.md.

The input and normalization ledger for the original prescribed-pairing special case is hepp_HT_torus_hex_triple_cold_audit_and_checker_index.md. The exact normalized massless comparison and longer-pair gap are the same stated dependencies. This result is for this scalar contrast and the actual three-pair first shell, not arbitrary Feynman graph observables or a moving-shape uniform estimate.

## Orientations and the unequal-norm E-tune identity

Use the hex basis k,l at cosine −1/2, projected columns (n,u),(j,v), third axis k+l and height h=√3/2. Use E for equal nonzero projection type, O opposite, Z one zero, D distinct nonzero magnitudes; the transverse covector component is written E_d to distinguish it from the label type.

If a shortest pair is E, orient it to have labels (N,N) and put (S=(u+v+N)/(Nh)), the sum of its normalized transverse source coordinates. The E pair is the only pair with potentially nonzero S1, since two E axes would imply a=b. Its true repeated-edge first jet puts the tuned covector on (D_d=3S E_d/2). A nonzero tuned covector has (E_d≠0). The raw E-pair S2 is then (−40NS E_d/9), whereas the **total over all three** is exactly
[
 S_2^{\rm shell}=-16 NS E_d/9.
]
The exact identities are checked in replay A for EDD, EZD, EOD and EOZ, using each true repeated-edge coefficient. These exhaust unequal norms with E: two O axes would force a=−b; two Z axes, for primitive independent sources, force equal norms (see below). E is unique. One can also see the EDD identity by using the two-pair tuned polynomial (F(r,t)=104rt²-(39r²+36)t−8r) in the D/E proof. For both companions at cosine −1/2, the parameters are r and −2−r, but the second lies on the negative transverse side, so its covector component is **−E_d**, not E_d. Then (F(r,−1/2)-F(-2-r,-1/2)=-42(r+1)); restore the E pair once, not twice. This fixes the sign in the displayed shell value. Unequal norms imply S≠0 because (A²−B²=S(A−B)) and E independence gives (A−B≠0). Thus S1 or S2 survives.

## Unequal norms without E: exact two-row determinants

Use (alpha=d·a,eta=d·b) (invertible coordinates for d). In the absence of E, all S1 vanish. The following determinants are those of the complete shell rows ((S_2,S_3)) with respect to ((alpha,eta)); the mixed-type formulas are **not** distinct-label limits. Define the strictly positive homogeneous polynomial
[
 H_N(x)=x^6-9N²x^4+63N^4x²+9N^6
       =N^6 H_1(x/N),\quad H_1(y)=y²[(y²-9/2)^2+171/4]+9.
]

* **ODD.** Orient k=(N,−N) in source label coordinates, let l=(u,v), put P=u+v and W=u−v+N. Then
[
 \det=-\frac{64 PW(3N²+W²)^2 H_N(W)}
 {243N^4(N-W)^4(N+W)^4}.
]
P≠0 by independence; W≠0 by unequal norms; W≠±N by the D label conditions. Replay B derives this determinant. If there is an O but no E/Z, there is just one O, leaving this case.
* **ZDD.** Choose the computational source order so k=(N,0), l=(u,1), and let w=2u+N−2. The unit label from the zero source's other projection is forced by primitivity. The determinant is
[
 \det=-\frac{64(3N²+w²)^2(3N²+w²+4w)H_N(w)}
 {243N^4(N-w)^4(N+w)^4}.
]
The factor (3N²+w²+4w=4(N²+Nu+u²-1)) is proportional to the source-norm difference; w≠±N by the D hypotheses. Replay C derives the formula. With arbitrary pairings, swapping the computational source columns only changes the determinant coordinate sign, not nonvanishing.
* **ZOD/ZDO.** The same Z coordinates have u=−1 or u=−N−1. Set ε=−1 or +1 respectively and L=N+ε. Then
[
 \det=-\frac{64 L(L²+3)^2 H_1(L)}
 {243N³(N+2ε)^4}.
]
For ZOD, N≥3 because N=1 gives equal norms and N=2 gives E; for ZDO N≥1. Therefore all factors are admissible and H_1(L)>0. Replay D derives this signed factorization.

Two Z axes for primitive independent sources force equal norms: write one as k=(N,0), l=(u,1). A second zero requires u=0 or −N, giving N=1 by primitivity and equal norm under the hex quadratic form (x²+xy+y²). This proves the geometric exhaustion for the unequal-norm, no-E case containing O or Z. All these finite-rank tests hold for **any real** nonzero d; no transcendence is needed through S3.

## Fully distinct unequal norms: promotion from algebraic to arbitrary real covectors

The unmatched off-axis pole proof in hepp_HT_torus_hex_triple_general_source_scope_and_equal_label_closure.md, joined with hepp_HT_torus_distinct_top_generator_pole_nonvanishing.md, actually gives an injective real-linear top-generator map on the two-dimensional real covector space: for every nonzero real covector the isolated simple-pole residue contains (d·w\ne0) for a nonzero complex null w, and its other factors are nonzero. The combined rational function has common denominator of degree ≤84, numerator of degree ≤80, and regular nonzero denominator at zero. Thus the finite linear map (d\mapsto ([z^j]T)_ {0≤j≤80}) is injective, and at least two displayed coefficient rows are independent. This gives more than one nonzero coefficient for an assumed algebraic covector.

In a fixed real algebraic normalized frame (hex angle and integer labels), these two top rows are algebraic. Their corresponding **full** relative-jet rows are Laurent polynomials in K=2π with algebraic coefficients and maximum degrees j−2. The determinant of those two full rows is a Laurent polynomial whose highest term is the nonzero determinant of the two top rows. Hence it is not the zero polynomial, and cannot vanish at K=2π by transcendence of π. This gives rank two at the physical phase, so **every nonzero real covector** has a nonzero jet, even if its own coordinates are transcendental. The same linear-map argument upgrades a single-pair or two-pair unmatched-pole statement whenever the top map is injective on real d; it does not address repeated-label ties where the distinct top generator is unavailable.

The algebraic frame normalization is independent of the absolute common lattice scale: compensate the sources by λ and the covector by 1/λ, preserving its pairings. All physical orientation signs and the matched-massless subtraction are exactly those of the cold audit, and no new angular center term occurs.

## Exact replay A: all E companions

Run `python hepp_HT_torus_complete_hex_triple_arbitrary_real_covector_rank_replay_1.py` from this directory.

## Exact replay B: ODD determinant

Run `python hepp_HT_torus_complete_hex_triple_arbitrary_real_covector_rank_replay_2.py` from this directory.

## Exact replay C: ZDD determinant

Run `python hepp_HT_torus_complete_hex_triple_arbitrary_real_covector_rank_replay_3.py` from this directory.

## Exact replay D: ZOD/ZDO determinants

Run `python hepp_HT_torus_complete_hex_triple_arbitrary_real_covector_rank_replay_4.py` from this directory.
