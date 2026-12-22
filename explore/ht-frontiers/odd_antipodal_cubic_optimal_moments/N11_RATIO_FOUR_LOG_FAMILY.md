# N11: an analytic A=5 two-group fifth sign and a new ratio-four leading-log family

Use the physical odd antipodal one-height tree with one direct exposed pin. For N11, k=A=5, d=1, β=3. The leading log criterion is K₁=K₃=0 and κ₅≠0 (K₅ differs from κ₅ by a positive fixed radial factor). This note gives a different physical shape allocation from the [earlier ratio-nine N11 example](../ELEVEN_TERMINAL_ANTIPODAL_TWO_MOMENT_LOG.md) and avoids a narrow numerical sign checker for the grouped tune.

## Broad A=5 fifth obstruction on balanced two-slope cubic tunes

Use the same grouped law as in [the exact all-A numerator](../ODD_ANTIPODAL_ALL_LARGE_TWO_SLOPE_OBSTRUCTION.md): U=a+bV, E[V]=0, J=1−b², c=b²−b+1/2, P the positive product of opposite slope magnitudes. At A=5 a cubic tune requires b>0, P=7J/G, a²=1+JP, where
G=(2b−1)7J+4bc=−7+16b+3b²−10b³.
If b≤0, the exact cubic a/(A+1)+a(1−2b)μ₂−c μ₃ is positive. The polynomial G increases on [0,2/5] and G(2/5)=−19/25<0, so a tune necessarily lies in 2/5<b<1.

Specialize the exact joint fifth numerator of [the exact all-A numerator](../ODD_ANTIPODAL_ALL_LARGE_TWO_SLOPE_OBSTRUCTION.md) to A=5. In that notation
K₅/a = −b R₅(b)/[8(A+1)(A+3)(A+4)G²J²].
The 11 ascending coefficients of 5^10(1+t)^10 R₅((2/5+t)/(1+t)) are exactly
[109145400000,1262462712000,5861882304000,14860209150000,23129779950000,23333351400000,15629778000000,6985890000000,2035800000000,350250000000,26250000000].
For exact replay, take the four bivariate coefficient rows in the cited factored-numerator note and combine e^0−2 e^1+4 e^2−8 e^3 coefficientwise (A=7+e=5); equivalently substitute A=5 directly in that integer numerator before the fractional-linear map. [Independent exact replay](check_n11.py) confirms that all integers are strictly positive, so **K₅<0 on every balanced A=5 two-slope cubic tune**, for arbitrary positive group shapes summing to five. In N11 this nonzero fifth jet is the desired resonant log, not a fifth pole (whereas the same sign at A≥7 leaves a pole).

## Exact unique ratio-four tune

Use negative inactive group shape four (one direct shape 3/2 and five subdivided paths) at slope −x, and positive group shape one (two subdivided paths) at +4x. The exposed +i is direct and −i subdivided. These are physical N11 counts, putting eight inactive pins in the intended two groups. On this balanced grouped locus, P=4x² and b=(√(1+16x²)−√(1+x²))/(5x) increases strictly from 0 to 3/5 as x goes from zero to infinity (rationalize, or write b=3/[√(16+x^−2)+√(1+x^−2)]). The exact cubic has sign 1−P H(b), where
H(b)=2b−1+4bc/(7J).
H is strictly increasing on b≥0: (bc)'=3b²−2b+1/2>0 and J decreases. It starts negative and H(3/5)>0. Thus once H becomes positive, P H increases strictly from zero to infinity, giving exactly one simple cubic tune on the entire grouped scale ray. No numerical bracketing is needed. At that tune D²/P=9/4 with D=3x, so its b is the unique physical solution of
16 b²(G+7J²)=63 J³,
equivalently −63+189b²+256b³−365b⁴−160b⁵+175b⁶=0,
and x²=7J/(4G). This pins the grouped parameter algebraically. The broad A=5 theorem gives its exact K₅<0.

## Distinct physical family and parameter openness

Split the two positive path slopes to 4x±η. Keep the negative direct pin at −x and split its five neighboring paths to −x+jη, j=−3,−2,−1,2,4. Their offsets sum zero, so K₁=0 exactly throughout. For sufficiently small rational η>0 the pins are all distinct. The grouped K₃ zero is simple in x, so IFT retunes a unique nearby x(η) keeping K₃=0, and K₅ stays strictly negative by continuity. For each rational η sufficiently small the retuned x is algebraic: K₃ is a polynomial expression with rational coefficients and radicals √(1+m_i²); the nonzero local derivative ensures the algebraic element is not identically zero and its field norm gives a nonzero polynomial constraint on the root. Unlike the former narrow certified construction, no explicit numerical small-η threshold is asserted here.

More broadly, on the local affine hyperplane of balanced inactive slopes, the cubic condition can be solved for a scale coordinate along this same simple direction under arbitrary small balanced pin perturbations. Its distinct portion remains a smooth one-equation locus inside balance, and K₅<0 is open there. For N11, β=3 and the first surviving odd jet n=5 has b_rad=β+5/2=11/2=k+1/2. Exact analytic even-row cancellation and the zero first/cubic jets leave the nonzero leading log −c_5 B_rad κ₅ log(1+σ) in the √σ-normalized cut, with c_5=945/32. The physical odd ℓ and direct chord are nonzero. This is an actual family with two exact cancellations and a leading logarithm, not a claim that the grouped auxiliary geometry is distinct, an N15 theorem, or a priority/rank assertion.
