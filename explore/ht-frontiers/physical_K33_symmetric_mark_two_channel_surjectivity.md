# Primitive physical K3,3: exact two-channel image of the symmetric current-mark algebra

Work in the pinned H=T=1 oriented physical graph convention, ordered (03,04,05,13,14,15,23,24,25), root 5, zero topological momentum, actual signed Pfaffian. As detailed in [the source-shape lemma](physical_K33_symmetric_mark_source_shapes.md), use the notation x,y for centered source triples, a for left mean, S2,A2,S3,A3 for sum/difference power invariants, and Δ_LΔ_R for ordered Vandermondes. In current variables y_ij, put X_i=r_i-a and Y_j=c_j-a where r and c are row and column sums and a=Σ y/3; Kirchhoff gives X=x and Y=-y. A symmetric mark means invariant under row/column permutations and ordinary transpose of the current matrix.

## Exact new degree-five two-current marks

Use the following homogeneous, symmetric original-current polynomials:
P=Σ_ij y_ij² (X_i²Y_j+X_iY_j²),
P'=Σ_ij y_ij² (X_i³+Y_j³).
They are degree five as original marks, but since the row/column sums equal fixed sources at a given integral, one need only integrate degree-two currents with fixed weights; q=13/2, not 19/2. The canonical pinned physical numerator and the independent pinned position-star scalar evaluator give:
* Fixture A, λ=(-1,0,1;-2,-1,3), a=0, Δ_LΔ_R S3=720. P=(1368628/72765)π²−(148/77)π⁴, P'=0. Physical numerator has 1989 bare terms, then 113966 and 114311 collected terms for P and P'. A joint scalar orbit cache integrates 1826 orbits, every one strictly convergent.
* Fixture B, λ=(0,1,2;-3,-1,1), a=1, S3=0, Δ_LΔ_R a A2=−192. P=−(65176/72765)π²+(304/3465)π⁴; P'=(728/99)π²−(859/1155)π⁴. This uses 1956 bare terms, 111312 and 114135 marked terms, and 1838 scalar orbits.

By the exact source symmetry basis, this gives the complete source polynomials:
P corresponds to Δ_LΔ_R[( (342157/13097700)π²−(37/13860)π⁴ ) S3 + ( (8147/1746360)π²−(19/41580)π⁴ ) a A2].
P' corresponds to Δ_LΔ_R[−(91/2376)π²+(859/221760)π⁴] a A2.
Compare the earlier linear-in-edge-current degree-five mark P5=Σ y_ij X_i²Y_j²: at fixture A its vector is (23132/945,−157/63). With ARCHIVED-LINEAR P5 first row and NEW TWO-CURRENT P second row, the determinant of their fixture-A (π²,π⁴) rows equals −808172/4584195. The reverse row order is positive. Thus the two marks are rationally independent in the S3 direction.

## Exact module image over the rationals

The sign of graph relabeling forces every symmetric degree-m mark to produce Δ_LΔ_R times a weight-(m−2) monomial combination odd under exchange composed with degree parity. In the polynomial ring on a,S2,A2,S3,A3, this involution negates A2,S3 only. The odd piece is R_−=A2 R_+ + S3 R_+, where R_+ is generated over Q by a,S2,A3,A2²,A2S3,S3². Every R_+ factor lifts to a symmetric polynomial of the row/column sums and hence to original currents, so it multiplies the integrated source output exactly. The two earlier quartic marks realize A2 with independent channel vectors (determinant 200839/61641216000 in their stated row order). Multiply them by a, then subtract arbitrary aA2 channel contributions from the two S3 marks above by rational combinations. This yields pure S3·π² and pure S3·π⁴ as well as pure A2·π² and pure A2·π⁴. Multiplication by R_+ now yields every permitted shape, in both rational period channels, at every degree.

For the upper inclusion into π²Q+π⁴Q use the actual signed physical numerator, not auxiliary scalar powers: at the pin, topological-completion's verify_source_convergence certifies every original bare numerator monomial with a coefficientwise strict cut test (the degree-four source evaluation matrix has exact full rank 70). Its positive Schwinger powers are integer and the denominator q is half-integer. Every signed original current numerator is a sum of spanning-tree cotree monomials with source-linear coefficients. Thus inserting any finite polynomial word changes an original α only by integer cotree incidence vectors and changes q by the number of current factors. Projective homogeneity remains Σα=4q; each strict margin persists since every cotree includes at least the cycle rank of a proper edge set within that subset, or, equivalently, each cotree monomial divided by U lies in [0,1]. Therefore the archival three-point-periods theorem applies to every convergent scalar term, and signed rational summation stays within the two channels. This establishes exact image equality over Q, not simply over a period field or for a toy Gaussian.

## Limitation of archive-linear algebra alone

For a degree-five mark linear in individual edge currents with otherwise row/column-source polynomial weights, project the weights to zero row/column sum after integrated bare vanishing. In the ordinary permutation-covariant basis the four possibilities are x⊗y, x⊗y², x²⊗y, x²⊗y² (center squares if desired), with invariant multiplier degrees 2,1,1,0. Pair with the first-mark matrix in cyclic-difference covariants. x⊗y can only see f22=0. Mixed powers see f12/f21 multiplied by a (the only separately invariant degree-one balanced source), so give only aA2. The only S3 comes from x²⊗y² pairing with f11 and a constant multiplier, so its channel ratio is necessarily that of the archived c coefficient. Thus the new independent ratio genuinely uses two underlying current insertions, rather than a second disguised first-mark contraction.


A cold independent replay of both two-current fixtures matched all four exact results. See the [compact driver](physical_K33_symmetric_mark_graded_replay.py) and the [quartic evaluations](physical_K33_symmetric_quartic_exact.md).
