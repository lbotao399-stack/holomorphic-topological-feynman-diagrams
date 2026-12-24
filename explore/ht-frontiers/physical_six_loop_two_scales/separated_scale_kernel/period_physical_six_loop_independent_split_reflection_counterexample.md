# Independent reflection of all six split fractions does not restore positivity

For the actual physical six-loop graph, even the full automorphism average **followed by independently averaging each of the six raw split fractions under complement** has both signs as a shape density. This is a genuine extra averaging operation (most of those complement maps are not graph automorphisms). It preserves the full shape integral when performed on the density with its positive shape Jacobian included. The statement is about finite symmetrization before the remaining continuous integrations, not the sign of an entire continuous split marginal or the full period.

## Geometry and exact orbit reduction

Use the common effective triangle \(z=(49,49,2)/100\) in both branches, in opposite-port order, with physical port lists A=(1,6,4), B=(1,6,3), leaf lists A=(0,7), B=(2,5). Take base splits
\[
 \theta_A=(2/5,3/20,5/8),\qquad
 \theta_B=(17/20,3/5,3/8).
\]
Average the signed density (including \(z_1z_2z_3/[\Delta(a)^3\Delta(b)^3]\) in each branch) over all 64 independent \(\theta_{\ell i}\leftrightarrow1-\theta_{\ell i}\) reflections. These reflections preserve Lebesgue measure in the raw split-fraction cube, not the unsigned Schwinger measure by itself; therefore include the Jacobian before averaging. Each factor of that Jacobian is strictly positive.

First use the fixed source averaged over the graph's 16 automorphisms with its exterior character (eight source-reversal representatives). The averaged density is invariant under graph relabeling at fixed shapes (including pullback of the positive shape Jacobian). Complementing all three splits in one branch is its leaf exchange. Thus choose representatives with the third split in each branch unflipped; only 16 two-pair masks \((i,j)\in\{0,1,2,3\}^2\) remain. The mirror \((0\ 5)(7\ 2)(1\ 6)(3\ 4)\) fixes the base shape and acts on masks by \((i,j)\mapsto(\mathrm{swap}(j),\mathrm{swap}(i))\), where swap exchanges the two bits. Since \(z_1=z_2\), that mirror also preserves the chosen effective triangle and the full integrated scale treatment. This leaves ten exact representatives
\[
 (0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,1),(2,3),(3,3).
\]

For each of these representatives the exact sign-tested **pre-Pf** normalized scalar lies between \(7\cdot10^{14}\) and \(13\cdot10^{14}\), with the source scaled by 1000 and other omitted scales strictly positive. The universal \((-1/2)^3\) makes every physical term negative. Hence the actual reflected density average, with the correct positive Jacobian at each term, is strictly negative. At equilateral effective triangles with every raw split fraction 1/2, the uniform shape is fixed by all 64 complements; the previously exact positive uniform signed fibre therefore stays positive. At matched ZA=ZB the complete separated rank factors have common H dependence, so both of these averaged signs hold at every positive H node as well. All negative sign conditions at the finite reflected set are strict; by continuity there is an open reflection-invariant union of neighborhoods of those shapes on which the corresponding sign persists. In the fixed matched fixture the sign test for each orbit term is a rational numerator inequality after removing positive factors, so this gives an open semialgebraic sign counterexample, not a fitted plot.

## Fast rigorous interval certificate

At each shape use the exact short matched-impedance representation. After both scale weights are inserted, the compact relative-scale integrand is a polynomial of degree ≤10, up to positive outside factors (same cycle- and terminal-precision proof as the matched residue calculation). Six-point Gauss–Legendre therefore gives its exact integral. Its nodes are bracketed using exact integer signs in the degree-six Legendre polynomial, and its weights evaluated by the ordinary exact Legendre derivative formula. At each relative-scale node the actual physical radial polynomial in \(\omega=\kappa/(r+\kappa)\) has support 1,…,5. Evaluate it at \(\omega=1/6,2/6,\ldots,5/6\) and apply the exact radial functional with weights \((32/11,-568/385,256/165,-163/385,416/1925)\), obtained by matching each monomial moment \(\mathrm B(3/2,j)\), \(j=1,\ldots,5\). Negative interpolation weights are enclosed by ordinary interval arithmetic and do not introduce empirical sign assumptions.

All other calculations in the replay are exact Bezout/Bareiss graph integers or outward-rounded fixed-point intervals with 40 decimal places. Pivot intervals are required to exclude zero; no omitted near-zero numerical pivot rule is used in the interval Gaussian evaluation. The ten strict brackets are checked using exact integer inequalities. The old source shape moment factors and positive normalizations are not needed to decide the sign. For orientation, the earlier independent symbolic Beta replay gives a negative complete scale fibre at the unreflected seed as well.

## Standalone Node.js replay

Standalone [exact replay](period_physical_six_loop_independent_split_reflection_counterexample_replay.cjs).

An independent symbolic SymPy/Beta run also completed for all ten masks: each full signed radial coefficient sum produced a strictly positive rational integral before the universal negative Pf multiplier. The displayed interval replay is much faster and does not depend on that symbolic audit.
