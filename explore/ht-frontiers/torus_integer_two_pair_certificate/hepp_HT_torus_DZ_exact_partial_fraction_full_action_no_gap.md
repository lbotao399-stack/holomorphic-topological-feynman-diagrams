# D/Z two-shortest-pair closure: exact cancellation of the apparent repeated-edge obstruction

## Theorem and scope

Use the normalized paired scalar torus contrast, actual amplitude minus the specified real average of lateral Laplace integrals, at fixed real SPD Gram, independent primitive integer sources and a nonzero arbitrary real covector. Suppose exactly two unoriented reciprocal pairs are shortest. One projects the sources to distinct nonzero absolute labels (type D); the other has exactly one zero projection (type Z). Then their sum has the geometric shortest action. The first nonzero relative Watson jet is no later than 50; a square already survives by jet 3. This is not a fourth-jet theorem. It does not resolve which remaining finite label candidates can have the entire fourth jet zero. It does not claim any moving-shape uniformity or gauge-anomaly implication.

Public prerequisites on PR #3:

- `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_distinct_node_top_phase_watson_generator.md`: exact distinct normalization and endpoint generator.
- `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_distinct_top_generator_pole_nonvanishing.md`: isolated polar numerator.
- `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_zero_projection_unique_shortest_rank_four_jet.md`: independent all-signed Z calibration at order four.
- `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_mixed_distinct_opposite_zero_square_and_small_label_families.md`: low D/Z determinant and square check.
- `explore/torus/modewise-massless-Laplace-and-massive-Poisson-test.md`, `explore/torus/diag14-total-actual-median-flat-asymptotic.md`: physical comparison and exact mode separation conventions.


## 1. Exact reduction before the repeated-endpoint expansion

In the length-one Z frame write a=(N,A), b=(0,B), N≠0 and B≠0, and O=−i e_x. In the m1 triple (a,b,−b) paired by b, let q(w)=w·w (bilinear), G(w)=−2(d·w)/(q(w)(q(w)+4)), H_b(w)=G(w)(b·w), and D_c(w)=1+|w+ρc|². Then

$$
\frac{H_b(w)}{D_aD_bD_{-b}}
=\frac{G(w)}{4\rho}\left(\frac{1}{D_aD_{-b}}-\frac{1}{D_aD_b}\right).
$$

Indeed D_b−D_{−b}=4ρ b·w. This exact algebraic cancellation is prior to contour, Gaussian, phase, or formal expansion. Both resulting pairs have distinct longitudinal projections N and 0. The complementary m1 triple (b,a,−a) already has distinct projections, and simple m2 is unchanged. There is no need to extend ordinary divided differences to genuinely repeated vertices; this special numerator removes the repeated pair itself. In particular this argument does not resolve generic E/O repeated faces.

Set K=2π, h=ρ/K, and use K as a formal marker after evaluating integer phases. Relative to the cubic common residue normalization, the double pole contributes 4h at leading relative order: exact x-residue factors for pole orders 2 and 3, at w_x=−i, are π/(2h) and π/(8h²), respectively. This follows from −2πi(−i/h)^(k−1)/[(k−1)! (−2i)^k]. Thus the splitting factor 1/(4ρ) supplies the single formal K⁻¹ factor, with no relative h shift. Lower pole-derivative terms have extra h and do not raise maximum K-degree.

For each remaining two-center group, P(s) is polynomial in the interval parameter, and exact phase integration uses finite endpoint integration by parts. In a term containing c translations and q variance factors, before the phase moment the maximal marker degree is c+2q at relative h order at least c+q, as in the distinct triple. V=s(1−s)|a±b|² vanishes at both endpoints, so q variance factors require at least q endpoint derivatives. The interval integral therefore lowers marker degree by at least q+1; combined with the prefactor K⁻¹, the full marker degree of S_j is ≤j−2. Other phase, pole, and Gaussian corrections cannot saturate this bound: a derivative not hitting the endpoint-zero V^q forces more than q derivatives, and an extra h at fixed K-degree lowers the bound. This also derives (rather than assumes from S4) the degree bound at every higher j.

## 2. Exact top generator and its degree

Write e(c,u)=n_c−n_u−iz|u−c|²/2, n_c=c_x. For a two-center pair put

$$
P(c,u;z)=\frac{G(O-zc)}{e(c,u)}+\frac{G(O-zu)}{e(u,c)}.
$$

The exact formal top generator for the repeated group is

$$
\operatorname{Re}_{\mathrm{coeff}}\,i\big(P(a,b;z)-P(a,-b;z)\big).
$$

Here the indexing is explicitly $[z^j]T=[K^{j-2}]S_j$, not $S_{j+2}$. The shared $K^{-2}$ normalization is not a shift of the relative $h$ order. The independent $j=4$ check below matches the coefficient of $K^2$ in $S_4$.

At the top degree all q derivatives must hit V^q, so replacing V by its inward linear endpoint term resums its geometric denominator e(c,u). The endpoint factor is 1/(iK e(c,u)); combine with the 1/K just derived and the partial-fraction order for the displayed sign. Equivalently the same formula is obtained by substituting the exact algebraic splitting into the translated-residue expression and using D_u(O−zc)=2iz e(c,u). The ordinary three-center rational expression at the repeated labels gives this same rational function only after canceling the explicit z in b·(O∓zb)=∓z|b|². This is an identity after cancellation, not a limiting rule for unsupported face integrals.

All q_c(z)=|O−zc|² and q_c+4 factors can be kept as before; there is no edge factor for the unordered pair {b,−b}. Thus a common denominator for the Z total generator (including paired complementary and m2 terms) has degree ≤26 and is nonzero at z=0. Its numerator degree is ≤22: the split terms have numerator degree ≤1 and denominator degree 5, regular terms degree 2/6, and simple term degree ≤4/8. Here a coefficientwise real part keeps the same denominator after positive and negative centers and e(c,u)e(u,c) factors are included. The D generator retains its previous degrees ≤24/≤28. For the sum over the two shortest pairs a denominator of degree ≤54 and numerator degree ≤50 suffice. All normalized frames share the same h,K and overall Fourier normalizing factor.

## 3. Isolation, rank, and why arbitrary real d is allowed

Orient the Z pair to get labels (N,0), N>0, and orient the D pair to get (p,1), |p|≥2. The second D label is 1 by primitivity and the basis property of two shortest lines. If t is their signed cosine, the transverse projection of b in the D frame is t/sqrt(1−t²), after a fixed orientation convention. For t≠0 and unequal norms, select either root of q_b in the D frame. Both roots lie off the real and imaginary axes, by the nonzero longitudinal and transverse projections. They cannot be shared by the Z-frame q_{±b}: those have imaginary part zero. Nor can Z-frame q_{±a} share them: those have modulus 1/|a|, whereas |a|≠|b|. All edge and q_c+4 poles are on the imaginary axis, so none interferes. The already checked three-oriented-contribution pole identity for the D frame gives a nonzero prefactor times d_x±i d_y at the selected pole, including signs and complete real average.

Hence the map from the two covector coordinates to the first 51 combined *top* coefficients is injective over R: any nonzero real covector has a nonzero pole, and degree ≤50 prevents all first 51 Taylor coefficients from vanishing. Two of these real rows are independent. If t is algebraic, so are these rows. The determinant of their two full jet rows, as a Laurent polynomial in K, has the nonzero determinant of the two top rows as highest coefficient, hence cannot vanish at K=2π by transcendence. This establishes rank for all real covectors, including transcendental component ratios, rather than separating marker terms in one scalar expression with transcendental d.

If t is not algebraic, the full S2,S3 rows already have rank. Their determinant is algebraic-rational in t and sqrt(1−t²), and clearing nonzero factors gives a polynomial X(t) with rational coefficients. Its constant term, up to a nonzero fixed scalar convention, is

$$
-24N(N²+p²-1)(N²+(p-1)²)(3N^4-2N²(p-1)²+3(p-1)^4),
$$

which is nonzero. Thus a joint lower-jet zero forces algebraic t. The same formula directly covers t=0. At equal norms use the already proved real two-row classification; alternatively, unmatched pole holds using b when N≠1 and a when N=1: in the last case a has distinct |p| and cannot be horizontal because t=1/p together with equal norms would give |a|²=p²≠p²/(p²−1)=|b|². This establishes the all-shape conclusion with no reliance on residual resultant classification by jet four.

Finally the nonzero finite jet is in the actual paired contrast, by the existing fixed-shape exact cancellation of the massless terms against the real Laplace average and by the strictly larger remaining reciprocal/mass thresholds. Explicit power bound at the retained shell is h^(50+1/2) at worst.

## Independent exact calibration

The replay below checks the rational splitting sign after specialization and the entire symbolic C2 coefficient of S4 against the independent true face-moment calculation, including simple m2. It also checks the forced low-jet highest-marker cancellations at j=0,1,3. Runtime 2.03s wall, EXIT0. The degree and rank parts above are analytic and do not rely on a numerically reconstructed pole.

[Standalone exact replay](verify_zero_repeated_two_center_top_generator.py).

## Independent square determinant replay

This smaller Python/SymPy check verifies the exact normalized nonzero determinant quoted above. Cold runtime 1.86s wall, EXIT0.

[Standalone exact replay](verify_mixed_DZ_square_low_jet_determinant.py).
