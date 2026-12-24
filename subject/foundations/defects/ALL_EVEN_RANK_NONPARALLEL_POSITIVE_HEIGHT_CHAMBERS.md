# All-even-rank positive-height chambers with sharper explicit constants

This extends the localized positive-height construction to the **same** \(2m+2\) rank family, \(m\ge1\), of the public homogeneous theorem [f942f0ac386457c89e8a814df84919c9f6362287](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/f942f0ac386457c89e8a814df84919c9f6362287). That commit is at A=0 and evaluates the **entire** homogeneous period, where all \(2^{2m+2}\) sign representatives contribute. Here \(A>0\) and localized even sources select the unique balanced **positive-height atomic representative**, with a rigorous uniform estimate of the remaining signed chain. No continuity between the two anchor regimes or physical contact interpretation is being assumed.

Use the same graph (p=2m ears to u, one to w, b,c,e central), all D signs, original inward orientation, and exact hol sources. Let
\[
E=4m+5,\quad n=2m+3,\quad h=2m+2 .
\]
At each free vertex choose a bounded even continuous real profile with absolute value at most one, value one at \(\pm A\), and support in \(\{v:||v|-A|\le\delta\}\), \(0<\delta<A\). Pure tents are one choice. Then the fully jointly removed period satisfies
\[
\boxed{\qquad
K_m(A;\delta)=(-1)^m\frac{\pi^{m+1}}{3(2m+1)}
+O\!\left(\overline C_E \sqrt{\delta/A}\right),
\qquad}
\]
where the O can be read as absolute inequality with coefficient \(\overline C_E\) as specified below. In particular the sign is strictly \((-1)^m\) at every positive height whenever \(0<\delta/A\le(4\overline C_E^2)^{-1}\). This is an explicit m-dependent positive-height chamber. At rank six the sharper estimate gives \(\overline C_{13}<10^{131}\), so the simpler width \(\delta/A=10^{-264}\) already gives error below 0.1 and K>0. The earlier rank-six width \(10^{-2600}\) was not needed. Neither width is claimed near optimal.

## Atomic coefficient and exclusion logic, all m

The [affine-ratio original-sector limit](AFFINE_GREEDY_RATIO_JOINT_LOWER_REMOVAL.md) separates the single total-collapse term at positive A from proper low prefixes. In a rooted gauge every fully compatible signed graph has one balanced representative, entirely direct. Translating the collapsing affine site values to zero maps that direct representative to the original direct contribution at A=0 with no spatial or time orientation change. In the published homogeneous evaluation every sign choice of the \(2m+1\) ears contributes equally (direct and D-weighted reflected convolve to the same surrogate), and the two central e images agree after the indicated w reflection. The published exact homogeneous value divided by \(2^h=2^{2m+2}\) therefore yields the displayed atomic coefficient. The division is derived from the signed representative equality before summing, not imposed on the entire positive-A period.

For any proper compatible low prefix, a detached unbalanced signed component has affine site value zero and is excluded by these supports. If instead there is no free real direction and all free vertices are anchored, the low ranks in both hol and real directions are n. Its maximum low time degree is then \(2(|\mathcal S|-n)<|\mathcal S|-1\) for every proper prefix since \(E=2n-1\). This excludes its compact limiting form; high forms carry no low directions in the adapted two-scale limit. Thus every remaining proper prefix has a surviving real high pivot. For that pivot the support forces its unscaled residual within \(2\delta\) of one of \(0,\pm2A\). In the affine ratios at A rescaled to one this clips the independent Gaussian pivot coordinate to at most three intervals of total length \(12\delta a_p\). The largest high amplitude satisfies \(a_p\le a_{i_1}\prod_{j_1<k<i_1}r_k^{-1}\), with all these ratios retained by the step determinant. We quantify this clipping without sacrificing the spatial Gaussian normalization to the small affine coercivity constant.

## Sharper hol estimate by a convex spanning-tree interpolation

In the greedy hol cotree basis \(C\), the pivot columns are the identity. This basis is a fundamental integral-cycle basis of the complementary tree: every nonzero maximal minor is ±1, since changing the cotree replaces one fundamental integral basis by another with an integral inverse. Every physical current on a tree with the prescribed divergences is bounded in absolute value by \(\sum_v|\lambda_v|<E\), by summing the divergences on one side of a cut. A fixed tree source solution \(J^0\) has the same bound.

The minimizing cycle coordinate \(\ell=-(CTC^\mathsf{T})^{-1}CTJ^0\) is exactly the probability-weighted average of the tree-cotree interpolation coordinates \(\ell_I=-C_I^{-\mathsf{T}}J_I^0\). Here the weights are \((\det C_I)^2\prod_{i\in I}t_i\) normalized by their sum. One direct proof differentiates \(\log\det(CTC^\mathsf{T})\) with respect to adding \(J^0\) to one cycle row of C: the normal equations give \(-2\ell_i\); Cauchy–Binet and differentiation of each squared minor give the average of \(-2(\ell_I)_i\). A singular minor contributes zero to first order. In the greedy pivot coordinates each \((\ell_I)_i\) is a difference of two edge currents (the full tree current minus \(J^0\)), so has absolute value at most \(2E\).

Divide all weights by the product of the greedy largest-time cotree. Each resulting monomial in the square-root ratios has only nonnegative exponents, each at most \(2h\): at every ordering threshold the greedy basis uses the maximal possible number of suffix edges, so the prefix-count difference is nonnegative, and each step produces the square of the ratio. The greedy monomial is one. In the derivative of the normalized average use \(\partial\ell=\sum_I(\partial w_I)(\ell_I-\ell)/\sum_Iw_I\). On the closed cube this bounds every entry by
\[
H_E=8Eh\binom Eh .
\]
This replaces the very large Gram-inverse derivative estimate in the earlier rank-six chamber, and works uniformly at ratio-cube boundaries. The number/size of all hol wedge coefficients is bounded together by \(\binom{E-1}{h}h! H_E^h\).

## Sharper clipped Gaussian and explicit constant

For the greedy **real** integral minor, each connected square component is a rooted tree, or a detached unbalanced unicycle with trees attached. The inverse entries are at most one by following oriented edge paths (unbalanced cycles give half-integral coefficients). At zero pivot residual the affine site values are \(\pm1\) in the rooted component and zero on the detached unbalanced components. Thus \(|c_i|\le2\) and every nonzero \(c_i\) has magnitude at least 1; each real ratio coefficient and its single ratio derivative has magnitude at most 2. Use the slightly looser convenient coercivity
\[
Q_{\rm G}=\sum_i v_i^2\ge \beta(\|y\|^2+\sum_{i\in D}a_i^2),\qquad
\beta=(3+8n(E-1))^{-1}.
\]
Indeed \(Q_{\rm G}\) contains all pivot y squares and each selected amplitude is bounded using the corresponding \(v_i=P_i y+c_i a_i\), \(|P_i y|\le2\sqrt n\|y\|\). Denote \(B=\beta^{-1}\).

Crucially at fixed independent affine/ratio coordinates the allowed Gaussian pivot intervals depend on them, **not on y**. Split the Gaussian weight into \(e^{-Q_{\rm G}/4}e^{-Q_{\rm G}/4}e^{-Q_{\rm G}/2}\). Absorb the degree-E real coefficient growth into the first factor with bound \(2^E[1+(2E)^{E/2}]\) for \((1+\|y\|)^E e^{-\|y\|^2/4}\); the second retains \(e^{-\|a\|^2/(4B)}\). Complete the square in y in the last. Its precision matrix has spectrum in \([1,4En]\), since pivot coordinates are literal y and all rows are bounded by 2 componentwise. Thus Gaussian mass is at most \((2\pi)^{n/2}\); any one-coordinate marginal density of its normalized Gaussian is bounded by \(2\sqrt{En}\), independently of its affine center. The restricted total mass is therefore at most \((2\pi)^{n/2}\sqrt{24\sqrt{En}\,\delta a_p}\). This is why the estimate need not raise \(B\) to an additional large spatial Gaussian moment. Use the selected affine half-moment and the ratio factors \(r^{-1/2}\) as above. For the affine Gaussians \(\int_0^\infty e^{-a^2/(4B)}da<2\sqrt B\) and \(\int_0^\infty \sqrt a e^{-a^2/(4B)}da<(4B)^{3/4}\); take at most E-1 factors and one extra half-moment factor. Their proof is the Gamma integral and \(\Gamma(3/4)<2\).

For an entirely integer usable constant write \(c_2(N)=\lceil\sqrt N\rceil\), \(c_4=c_2\circ c_2\). One admissible choice is
\[
\begin{split}
\overline C_E={}&2^E E!\,2^h\,\binom{E-1}{h}h!H_E^h
[2c_2(n)(n+E)]^E\, 2^E[1+c_2(2E)^E]\,3^n c_2(24c_2(En))\\
&{}\times 2^{E-1}[2c_2(B)]^{E-1}c_4(4B)^3 .
\end{split}
\]
The first explicit factors count **all** image/ordering charts and the real conversion \(2^h\) (drop the harmless real \(\pi^{-n/2}<1\)). The real wedge expansion has at most \(n+E\) choices per row and coefficient \(2\sqrt n(1+\|y\|)\), giving the stated bound; it counts zero or surviving terms equally. The rest are the Gaussian, clipping, ratio and affine estimates already given; \(3^n\) bounds \((2\pi)^{n/2}\). The complement pivot change is unimodular, and no missing absolute Jacobian grows with the cutoff. In particular, one does not have to count ordered high-cluster flags in addition to the exact affine-coordinate expansions. These estimates apply to all surviving chart pieces, so taking limits in the original affine theorem proves the claimed supported chamber bound. Finally the atomic magnitude is greater than one because \(\pi>3\) and \(3^m\ge2m+1\). The indicated widths therefore ensure strict nonzero sign without any numerical quadrature.

[Exact integer constant replay](check_all_even_rank_nonparallel_positive_height_chambers.py). A separate big-integer calculation verifies the bounds at ranks 4 through 16.
