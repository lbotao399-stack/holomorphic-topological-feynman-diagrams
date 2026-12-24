# Unique shortest fully distinct pair: all real shapes retain the geometric action

## Theorem

Take the campaign's normalized paired scalar torus contrast (actual amplitude minus the specified real average of lateral Laplace values), independent primitive integer sources, any nonzero real covector and a fixed real SPD Gram with one shortest unoriented reciprocal pair. Suppose its source projections are nonzero and have distinct absolute values (type D). Then the geometric shortest action survives, with a first nonzero relative Watson jet no later than **24**. No exact symmetry null remains in this label stratum.

More sharply, if the length-one orthonormal frame has any nonalgebraic normalized transverse source entry, the first nonzero jet occurs by **5**. This does not equate the sharp cap for algebraic frames to 5. The two statements use distinct mechanisms: low-jet algebraic elimination on real shapes, then exact isolated polar geometry on algebraic shapes. The scope is fixed shape, not a uniform moving-lattice bound or a physical gauge-anomaly statement.

Public references on PR #3 (under explore/ht-frontiers/torus_integer_two_pair_certificate/): hepp_HT_torus_distinct_node_top_phase_watson_generator.md, hepp_HT_torus_distinct_top_generator_pole_nonvanishing.md, hepp_HT_torus_distinct_algebraic_24jet_rational_generator_bound.md, hepp_HT_torus_compiled_unique_and_isolated_pole_tie_theorem.md, and hepp_HT_torus_general_two_pair_criterion_and_bounded_exact_scan.md for the standard signed lower rows. The analytic physical comparison is the separately established fixed-Gram massless/Laplace matching and strict larger-action remainder.

## 1. The exact fourth and fifth marker rows

Orient the reciprocal pair and, if needed, exchange the sources so that b has nonzero transverse projection. At least one is nonzero by independence. With original axial labels (N,J), orient J>0. Divide both sources by J and multiply the covector by J in the relative jet formula, retaining marker K'=2πJ at the genuine integer endpoint phases. Now write a=(n,A), b=(1,B), d=(D,E), n=N/J rational, n≠0,±1 and B≠0. This does not evaluate physical phase exponentials at nonintegral labels: all integer endpoints are evaluated first, and the homogeneous marker expansion is then rescaled. Set r=A/B and v=B²>0.

The two light circle terms are included. With U=(K')², the first two nontrivial rows S2,S3 are marker-independent, and

$$
S_4=C_0+U C_2,\qquad S_5=D_0+U D_2.
$$

The full fifth rows are new; their exact sparse expressions have 218 numerator monomials each in this normalized signed convention. The replay computes both orders together: the m1 cubic contour derivative has only two x-derivatives; at each jet it expands the shifted square-root, variance exponential, and the rational multiplier, using finite Gaussian moments and exact integer-endpoint simplex moments, and applies the coefficientwise real average. To justify the complete marker enumeration, if a monomial has marker degree k before moments, its simplex polynomial degree is at most k. A distinct-vertex divided difference uses endpoint derivatives of order no more than that degree and carries an initial K'^{-2}. Thus the Laurent lower bound is −2. The previously derived distinct-label degree upper bound is j−2. The replay checks every exponent between the two bounds, finding only 0 and 2 for j=4,5. The simple m2 pole starts at relative h²; its exact q=-1 multiplier, pole factor and Gaussian phase are expanded through the remaining relative h³. The source-swap symmetry, including the n² conversion for the marker-square terms, is asserted separately.

A second replay computes the four j=4,5, marker 2,3 fixture values directly from the *translated simple poles* before simplex integration. The sources are (2,1/3),(1,2/5) and the covector (7/17,−3/11). The marker is set only after the integer phases have already been fixed to one. Evaluating each polynomial in U at two distinct artificial marker values checks both marker coefficients. All four rational values agree exactly. This is independent of the higher-derivative Feynman parameter expansion; neither fixture value assumes Borel reconstruction.

## 2. Exact projection eliminates transcendental joint low zeros

Write [P,Q] for the two-row determinant in (D,E). If S2,S3,S4,S5 vanish against one nonzero covector, they are all on a common row line, including if one row itself vanishes. Therefore necessarily

$$
F(r,v)=0,\qquad M(r,v)=0,
$$

where F is [S2,S3]/B up to an everywhere-nonzero n factor, and M is the numerator obtained by eliminating U,

$$
 M=\operatorname{num}\big([S_2,C_0]\,[S_2,D_2]-[S_2,C_2]\,[S_2,D_0]\big).
$$

In the replay each determinant is divided by B before assembly (nonzero and equal on the two products). Real transverse reflection makes the result rational-polynomial in r,v. This necessary condition also holds when [S2,C2] vanishes; no division by a row coefficient or determinant is used. The explicitly used F is

$$
\begin{aligned}
F={}&-27(r-1)^3(r+1)[(13n-3)r+(3n-13)]v^2\\
&-6(n-1)(r-1)[(117n^2+8n+43)r^2-(8n^2+320n+8)r+43n^2+8n+117]v\\
&-(n-1)^3(n+1)[(299n+181)r-(181n+299)].
\end{aligned}
$$

Under each fixed admissible rational n, the resultant in v is not identically zero in r. To prove this without a huge bivariate resultant, specialize r=0. The resultant of the exact specialized F,M polynomials factors over QQ[n] into degrees 1,1,1,2,2,13, with rational roots −1,1,13/3. At r=1/2 the same factor degrees have rational roots −1,1,29/19, so it covers the only potentially admissible exception from r=0. The leading v² coefficient of F is nonzero at the chosen specialization for every admissible n (the r=0 failure n=13/3 is exactly the one rerouted). A degree drop of M upon specialization is harmless: the generic Sylvester determinant specializes to the direct resultant times a power of the nonzero leading coefficient of F, so it remains nonzero. Otherwise no inference from mere genericity is made.

The resultant implies r is algebraic. At such r, F cannot vanish identically as a polynomial in v. Indeed its constant term would require r=(181n+299)/(299n+181); the exceptional vanishing denominator gives a nonzero constant instead. At the displayed r the v² coefficient is

$$
\frac{69204507840000(n-1)^4(n+1)^2}{(299n+181)^5}\ne0.
$$

Thus v is algebraic as well, so both B and A are algebraic. If a normalized transverse entry is nonalgebraic, this contradiction rules out joint S2…S5 failure. At the remaining algebraic geometries, the old rational top-generator theorem applies: a genuine isolated pole at an off-axis signed source pole yields an injective two-covector coefficient map through jet 24; two independent top rows give the nonzero highest coefficient of the determinant of their actual Laurent-jet rows. Transcendence of π then makes that determinant nonzero at the physical marker, even for covector components that are themselves transcendental. This returns the established algebraic bound without assuming that the ratio of d components is algebraic.

## Replays

- Replay A: full marker support and source swap, both exact specialization resultants, absence of entire fibres, and shared fixture.
- Replay B: direct translated-simple-pole calculation of the same four fixture coefficients.

### Replay A


[Standalone exact Python/SymPy replay](verify_unique_D_full_fourth_fifth_marker_and_projection.py).

### Replay B

[Standalone exact Python/SymPy replay](verify_unique_D_translated_pole_crosscheck.py).

[Exact geometry which requires the fifth jet](hepp_HT_torus_unique_D_index7_exact_transcendental_fifth_jet_witness.md).
