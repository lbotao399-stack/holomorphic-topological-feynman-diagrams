# Source-neutral signed cuts that are not neutral on individual cube slices

For the actual strict even-path fixed-source HT graph, take one original split fraction \(q_1=g_1/(g_1+t_1)\in(0,1)\) and let \(E\subset(0,1)\) be a measurable cut of length \(\ell\). The known [absolute full-width reduction](../unrestricted_original_widths_exact_beta_elimination.md) makes the dependence on the remaining flat cube variables a polynomial in \(\Lambda=\xi+v/g_0\), where \(v=q_1+\cdots+q_m\). The polynomial degree is bounded by eight already in the inner unrestricted-width reduction. In the fully definite normalized family the [source polynomial](../n10_complete_positive_widths/limiting_source_roots/README.md) has exact degree seven, with source-independent nonzero leading coefficient. All cuts below are inserted as indicators in the original domain, preserving the fixed source, sign, phase and held widths. The established absolute envelope still applies.

## Exact criterion for physical proportionality

At fixed \(r,g_0>0\), remove only the common nonzero source-independent normalization. The full amplitude then has the form \(\mathbb E P(\xi+v/g_0)\), for the actual signed polynomial \(P\) of degree \(d\) with nonzero leading coefficient and independent flat cube coordinates \(q_i\). The cut amplitude is \(\mathbb E[\mathbf 1_{q_1\in E}P(\xi+v/g_0)]\).
    
The cut amplitude is a constant multiple of the full one for **all** source values \(\xi\) if and only if
\[
   \int_E x^k\,dx=\frac{\ell}{k+1},\qquad 0\le k\le d.
\]
Indeed the top coefficient of \(\xi\) forces the multiplier to be \(\ell\). In descending powers of \(\xi\), the leading coefficient of \(P\) gives a triangular test forcing all centered cut moments \(\mathbb E[(\mathbf 1_E-\ell)v^k]=0\) through degree \(d\) (the coefficient of the new moment is the nonzero leading coefficient times \(\binom dk g_0^{-k}\)). Writing \(v=q_1+W\) with \(W\) independent of \(q_1\) turns this into a second unit-triangular test for the displayed moments. This argument is valid for an arbitrary signed coefficient polynomial, not only a positive toy integrand. Conversely the same finite-moment test works even for the intermediate degree-eight polynomial, at fixed old active widths, whenever the first eight moments match.

For example, a raw cut \(q_1\le a\), \(0<a<1\), does not multiply the actual signed full function by a constant: its degree-\((d-1)\) coefficient minus \(a\) times the uncut one is the leading coefficient of \(P\) times \(d g_0^{-1}(a^2-a)/2\), strictly nonzero. This is stronger than saying that the chart variable is not geometrically neutral; it excludes an accidental constant for the whole source polynomial, not an accidental equality at one chosen \(\xi\).

## Explicit semialgebraic non-neutral cuts invisible to the signed amplitude

Fix an integer \(M\ge2\), divide \((0,1)\) into \(M^9\) equal intervals, and assign the interval with left endpoint \(i/M^9\) to the color equal to the base-\(M\) digit sum of \(i\) modulo \(M\). For each color class \(E_c\), all moments of degrees \(k=0,\ldots,8\) equal \(1/M\) of the full interval moments. Thus each \(E_c\) gives exactly \(I/M\) for the actual graph at every allowed source, including before integrating the four old active axes. Any union of \(h\) colors gives \(hI/M\). These are finite unions of strict rational-width inequalities on \(g_1/(g_1+t_1)\); the discarded endpoints are null.

For a proof, for a nontrivial \(M\)-th root-of-unity character \(\omega\) the weighted generating polynomial of the integer labels factors as
\[
 \sum_{i=0}^{M^9-1}\omega^{s_M(i)} z^i
 =\prod_{j=0}^{8}\left(\sum_{a=0}^{M-1}\omega^a z^{aM^j}\right).
\]
Each factor vanishes at \(z=1\). Applying \((z\partial_z)^k\) for \(k\le8\) and evaluating there leaves zero. Character orthogonality gives equal power sums of the integer labels in each color. The integral of \(x^k\) over the interval of index \(i\) is \(((i+1)^{k+1}-i^{k+1})/((k+1)M^{9(k+1)})\), a polynomial of degree \(k\) in \(i\) up to its common rational factor, so the exact integral moments match as well.

These cuts are **not** neutral pointwise on the cube-sum slices. For example, for \(0<v<1/M^9\) the color \(0\) has conditional share one and every other color share zero. The equality after integration is a consequence of the bounded-degree physical source, not a volume-preserving reparametrization at fixed \(v\) and not a claim for an arbitrary function of the summed source.

Run `python check_source_moment_cuts.py` for exact power-sum and moment checks, including a composite color count.


## An optimal half cut with only \(d+1\) switches

If only the degree-\(d\) fully integrated source polynomial is to be matched, a much shorter original inequality is \(U_{d+1}(2q_1-1)>0\), where \(U_n\) is the Chebyshev polynomial of the second kind. This is an inequality in a polynomial with integer coefficients, so the cut is rational semialgebraic even though some component endpoints are algebraic. Set \(x=(1+\cos\theta)/2\) for \(0<\theta<\pi\). The sign of \(U_{d+1}(2x-1)\) equals the sign of \(\sin((d+2)\theta)\), as \(\sin\theta>0\). Each \(x^j\,|dx/d\theta|\) is a linear combination of \(\sin(k\theta)\) with \(1\le k\le j+1\), by repeated product-to-sum. The odd \(2\pi/(d+2)\)-periodic sign function is orthogonal on \([-\pi,\pi]\) to all frequencies \(1,\ldots,d+1\), as summing its \(d+2\) rotations gives a vanishing geometric sum there. Its product with \(\sin(k\theta)\) is even, so the same orthogonality holds on \([0,\pi]\). This proves exactly one half of each required moment, including the mass.

There are exactly \(d+1\) sign switches. No nontrivial binary interval cut with a constant physical multiplier can have fewer: if there were \(s\le d\) switches \(z_i\), choose the overall sign of \(\prod_{i=1}^s(x-z_i)\) to agree with \(\mathbf 1_E-\ell\) on every complementary interval. Its integral against \(\mathbf 1_E-\ell\) is then strictly positive, contradicting the moment test. Thus eight switches suffice and are necessary for the exact degree-seven fully integrated family. Nine suffice even before the remaining old active integrations where the safe upper degree is eight; minimality there would require proving that degree eight is actually attained.

The replay checks the exact rational sine expansion frequencies and the number of distinct interior roots. No angular sampling or fitted cut endpoint is used.


### Uniqueness at the optimal half-cut switch count

Take two half cuts with precisely \(d+1\) switches and make their switch polynomials \(p,q\) monic, replacing a cut by its complement if needed. Both sign functions annihilate polynomials of degree at most \(d\), so \(\int(\operatorname{sgn}p-\operatorname{sgn}q)(p-q)=0\). The integrand is nonnegative and strictly positive wherever the two signs disagree away from roots. Their signs, hence their switch sets and their monic polynomials, coincide. Thus the Chebyshev cut is the unique optimal half cut up to complement.

For \(d\ge2\) the greatest switch endpoint is irrational: \(2\cos(\pi/(d+2))\) is an algebraic integer strictly between 1 and 2. A rational algebraic integer is integral. Consequently a half cut with **rational endpoints** needs at least \(d+2\) switches (there is no assertion of existence with exactly that count). This does not contradict the rational-coefficient polynomial inequality, whose roots need not be rational, or the explicit longer rational-endpoint digit partition above.
