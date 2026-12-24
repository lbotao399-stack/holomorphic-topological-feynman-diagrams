# A genuinely mixed Neumann/Dirichlet-sourced three-loop nonzero witness

This supplements MULTISITE_MIXED_SOURCED_WARD.md with a three-site example in which the **two sourced interior branches have different BCs**. It is not obtained by merely reorienting one edge. Use \(m=3\), \(k=2\), A=1, \((\lambda_0,\lambda_1,\lambda_2,\lambda_3)=(0,1,1,1)\), a Neumann central edge, a Neumann first sourced long branch, a Dirichlet second sourced long branch, and a Neumann unsourced long branch. BCs on the two edges of each named branch agree. All signs, measure, and Ward orientation are those of the preceding mixed notes. The junction source is odd, and both sourced interiors have even profiles. The result is for the fully removed normalized Schwinger chain.

Let \(\delta=10^{-3}\), \(W=10^{32}\), and
\[
\varphi(t)=
\begin{cases} e^{1-1/(1-t^2)},&|t|<1,\\0,&|t|\ge1.\end{cases}
\]
Use explicit source profiles
\[
g(u)=i[\varphi((u-1)/\delta)-\varphi((u+1)/\delta)],\qquad
f_1(x)=e^{-x^2/W^2}\cos(x/W^2),\qquad
f_2(x)=e^{-x^2/W^2}\cos(2x/W^2).
\]
The genuinely three-site amplitude is nonzero; more precisely
\[
\left|\mathcal K[g,f_1,f_2]+\frac{2i}{3}\pi^{3/2}\right|<0.091 .
\]
The explicit widths are intentionally conservative, not a numerical optimization.

## One-site mixed jump and profile localization

In the one-site mixed scalar formula, there are two Neumann long branches and one Dirichlet long branch. Put \(f=(1-u)/\sqrt{(1-u)^2+s}\), \(g_0=(1+u)/\sqrt{(1+u)^2+s}\) inside the radial kernel (the subscript distinguishes it from the test profile \(g(u)\)). The central Neumann kernel is
\[
k(u)=-\int_0^\infty(f+g_0)^2(f-g_0)(f'-g_0')\,ds .
\]
This scalar is even. At u=1 the f factor transitions on the shrinking radial scale, with \(g_0\to1\) there. The polynomial at that scale is \(P(f)=(f+1)^2(f-1)\), so the difference of one-sided values is
\[
J=-\int_{-1}^1P(f)\,df=4/3.
\]
More explicitly the two limits are \(-2/3\) and \(+2/3\): the f contribution is \(\int_0^{\pm1}P(f)\,df\) on each side and the g contribution tends to \(1/4\). At u=−1 the jump is −J by evenness.

There is also a direct bound on the ordinary variation near the jumps. Set \(r=|1-u|/(1+u)\) near u=1 and expand the cubic polynomial into its four unit-magnitude coefficients \(f^a g_0^b\), \(a+b=3\). In each f' term scale radial time by \(r^2\) after first scaling by \((1+u)^2\). The deviation from its endpoint limit is bounded by
\[
\tfrac12\int_0^\infty(1+z)^{-3/2}\min(1,(3/2)r^2z)\,dz\le(5/2)r.
\]
The g' terms with \(a=0\) are constant, and those with \(a\ge1\) are bounded by \(\tfrac12[r^2+r\int_0^\infty z^{-1/2}(1+z)^{-3/2}dz]\le(3/2)r\). The scalar integrals in these comparisons are monotone in r on each side, so their absolute variation obeys the same bounds. In particular \(32r\) bounds the regular variation on each of the four bump sides (two signs of u, two sides of each jump). On support radius δ this gives total regular variation ≤\(128\delta/(2-\delta)\). The scalar derivative integration by parts against the odd imaginary bump then has atom contribution \(-2iJ\) and error at most this regular variation. Multiplying by the m=3 normalization \(\pi^{3/2}/4\) gives a one-site amplitude within 0.08914 of \(-(2i/3)\pi^{3/2}\). This argument is valid for this compact smooth source, with both cutoffs removed by the Ward theorem; it uses no assignment to a contact distribution in a physical action.

## Turning on the two distinct source profiles

For the Neumann sourced branch its undifferentiated even projection has anchor-centered gain \(\min(1,1/|x|)\), as in MULTISITE_NEUMANN_BRANCH_PLANE_WAVES.md. For the Dirichlet sourced branch the second-edge image difference gives instead \(\min(1,|u|/|x|)\) outside \(|x|\le2(2+|u|)\), as in MULTISITE_MIXED_SOURCED_WARD.md. Differentiated broad profiles use their own derivative decay. These branch gains, the Ward \(1/R_i\) groups, and the compact g and g' give the same telescoping \(O(W^{-1})\) bound. For an explicit loose budget, use \(B=2+|u|\) and
\(L_*(u)=1+|u|+\sum_\pm\log_+(1/|u\pm1|)\).
A branch unchanged integral is at most \(14 L_*\); a changed cosine-envelope or differentiated branch integral is at most \(64 B L_*/W\), using the reciprocal bound on the bounded interval and the gained tails. Multiplying and summing costs at most \(4\cdot10^3 B L_*^2/W\). On the support \(|u|\le2\), \(|\varphi'|\le8/e\), so \(\int B L_*^2(|g|+|g'|)du<10^7\). With the same six-slot heat and holomorphic envelope of the preceding mixed witness (no larger image multiplicities), the total error is \(<10^{29}/W=.001\). This proves the stated bound and nonvanishing with both distinct even modulations present at finite W.

By the coordinate-hyperplane exclusion in MULTISITE_MIXED_SOURCED_WARD.md, this exact localized witness also implies a nonzero **open** set of jointly removed unwindowed frequencies, with independent nonzero branch momenta, for this truly mixed pair of sourced branches. That support argument does not specify an unwindowed frequency triple; the explicit frequencies above are those of the localized profiles only.

The companion computes the exact one-sided limits and jump, checks the numerical budget, and independently integrates the mixed one-site scalar against the two bump derivatives; the illustrative imaginary result lies inside the analytic enclosure. It does not numerically approximate the full three-source time integral.
