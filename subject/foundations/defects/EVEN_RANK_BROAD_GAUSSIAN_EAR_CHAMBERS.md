# Independent broad Gaussian ears in a controlled positive-height narrowing limit at every even rank

Use the higher-rank nonparallel all-D family and original orientation of the [homogeneous theorem](HIGHER_RANK_NONPARALLEL_HOMOGENEOUS_EXACT_FAMILY.md) and [positive-height chamber](ALL_EVEN_RANK_NONPARALLEL_POSITIVE_HEIGHT_CHAMBERS.md). There are \(p=2m\) ears to u, one z ear to w and central b,c,e. Keep the same hol sources. At any **positive** anchor A, narrow only the three sites u,w,z with the bounded even profile
\[
L_{\epsilon,A}(v)=\exp[-(v^2-A^2)^2/(4A^2\epsilon^2)] .
\]
At all \(p\) u-ear sites use arbitrary independent nonnegative bounded continuous even profiles \(G_i\) with \(G_i(A)>0\). Ordinary broad Gaussian examples are \(G_i(v)=\exp(-\beta_i v^2/A^2)\) with arbitrary fixed \(\beta_i\ge0\); their widths do not narrow as \(\epsilon\to0\). Write \(g_i=G_i(A)\) and \(\mathcal W_i=\int W_A(v)G_i(v)\,dv\), where
\[
W_A(v)=\frac1{4A}\min(1,A^2/v^2).
\]
If the broad profiles have supremum at most one, the full normalized jointly removed period has the controlled finite-width reduction
\[
\boxed{\quad
K=\mathcal K_{\rm broad}+O\!\left(4\overline C_E\sqrt{\epsilon/A}\right),\quad
\mathcal K_{\rm broad}=(-1)^m\frac{\pi^{m+1}}{3}
\sum_{\substack{S\subset\{1,\ldots,p\}\\ |S|\ \mathrm{even}}}
\frac{\prod_{i\in S}\mathcal W_i\prod_{i\notin S}g_i}{p-|S|+1} .
\quad}
\]
The O notation means an absolute inequality with the displayed integer budget \(4\overline C_E\) from the previous all-rank pivot theorem, not a uniform estimate in unbounded family-dependent profile norms. General bounded profiles are allowed with the product of their supremum norms multiplying this error bound. The formula is an **exact correction from finite broad widths**; the three sites u,w,z remain narrow, with explicit bound. It is not an evaluation with all E-spatial sources unlocalized.

For rank six (m=2), the four independent broad Gaussians have exact limit
\[
\mathcal K_{\rm broad}=\pi^3\left[
\frac{\prod_i g_i}{15}
+\frac19\sum_{i<j}\mathcal W_i\mathcal W_j\prod_{k\notin\{i,j\}}g_k
+\frac{\prod_i\mathcal W_i}{3}\right]>0.
\]
For broad constants all \(g_i=\mathcal W_i=1\) this is \(16\pi^3/15\), different from both the all-seven localized direct atom \(\pi^3/15\) and the full \(A=0\) homogeneous value \(64\pi^3/15\). For ordinary Gaussian \(G_i=e^{-\beta_i v^2/A^2}\) with \(\beta_i>0\),
\[
g_i=e^{-\beta_i},\qquad
\mathcal W_i=\tfrac12 e^{-\beta_i}+\frac{\sqrt\pi\,\operatorname{erf}\sqrt{\beta_i}}{4\sqrt{\beta_i}}-\frac{\sqrt{\pi\beta_i}}2\operatorname{erfc}\sqrt{\beta_i}.
\]
At β=0 the value is 1 by continuity. Independent broad widths are thus completely explicit at any rank. For nonnegative sources with \(g_i>0\), every contribution in the sum has the common sign \((-1)^m\); sufficiently small positive \(\epsilon\) certifies that sign without requiring any of the broad p profiles to be localized.

## Classification in the actual jointly exhausted chart limit

The affine-ratio theorem applies at fixed A and bounded profiles. In an allowed low prefix the real low equations are compatible with A>0; a component detached from the root is either unbalanced and fixed at zero, or balanced with a free spatial direction. If one of the three narrow sites lies in such a component, it is negligible by the Gaussian estimate below. If all three are anchored, any broad ear not anchored must be **isolated**: each of its two incident edges connects it to an anchored u or root. Thus the only potential proper components surviving the narrow limit isolate a subset S of the broad ears and have low incidence rank \(n-|S|\), where \(n=p+3\); on the root component all signed constraints are balanced in the direct rooted gauge. In the leading compact-scale form, at most \(|\mathcal S|-(n-|S|)\) low hol slots and that many low real slots remain. Hence \(|\mathcal S|-1\le2(|\mathcal S|-n+|S|)\) is necessary. Since omitting the two edges at each isolated ear bounds \(|\mathcal S|\le E-2|S|\), degree forces equality. Consequently the alleged low prefix **must consist of every edge except both edges at each isolated broad ear**. This is an exhaustive consequence of time-slot degree and graph structure, not selection of convenient separated terms out of the full lower chain.

For an eligible subset of size k, the low block is the same nonparallel graph with \(p-k\) u ears and rank \(p+2-k\) on the anchored vertex set. If k is odd, the low real relative-time degree is odd and the low heat Gaussian is centered and invariant under simultaneous negation of all its low fluctuation coordinates; its real time form reverses sign, since the \(E_{\rm low}\) real factors each negate while \(n_{\rm low}\) integrated spatial slots contribute parity \((-1)^{n_{\rm low}}\). Its centered leading integral therefore vanishes even at fixed outer times, independent of high profiles. Compact low-ratio truncation depends only on times, preserving this parity, and then affine exhaustion removes it. This justifies omitting odd subsets before any assumption about signs of their high returns.

## Exact surviving even groups, including the endpoint rank two

Let \(k=2j\). The isolated ears become independent rooted high return bubbles at A. Their original paired edge order is maintained. Moving the isolated two-edge blocks to the end crosses only even numbers of factors; spatial permutations are applied in both original directions, so cancel. Low/high direction regrouping crosses even degrees for k even. In the low graph the effective u source at fixed high splits is \(1-m+\sum_{i\in S}s_i\), and w remains \(-3/2\): each high a,d return drives \(J_d=s_i\) at its contracted u endpoint. Once the low ear split slots are filled, the remaining low hol row is **linear** in these effective terminal divergences. The weighted high split expectation for each even \(G_i\) is symmetric under \(s_i\leftrightarrow1-s_i\). Thus the exact independent time/split averages replace its \(s_i\) by \(1/2\), restoring the homogeneous low source \(1-(m-j)\). Midpoint is applied to a checked linear source dependence, not to a general real-weighted higher-order hol determinant.

The original rank-\(2(m-j)+2\) low direct channel is \( (-1)^{m-j}\pi^{m-j+1}/[3(p-k+1)]\) by the signed homogeneous theorem divided by its equal representative count. At \(p-k=0\) the low graph still consists of b,c,e and z path, and its rank-two direct value is \(+\pi/3\). This endpoint is independently covered by the same determinant/Beta calculation: take m=0, interpret \((-1)!!=1\), omit the 2m Wick term (zero), take P shape \(3/2\); the two beta pieces still sum to 4/3 and the direct representative count is four. The checker exercises this boundary case rather than extending a published m≥1 statement by notation alone.

For the high k rooted returns, in original paired time order their real convolution extraction has \(\binom{k}{2}\) crossing parity and their hol complementary incidence has the same crossing parity for even k (the d-columns are the individual hol cycle pivots). Moving their split coordinates first has \(\binom{k}{2}\) parity again. The real-convolution signs and reflected D slot factors otherwise cancel in even degree; the product sign is \((-1)^{k/2}\). An explicit check: the original incidence-plus-d-slot matrix sign is \((-1)^{k+k(k-1)/2}=(-1)^{k/2}\), the hol cycle minor is +, and real convolution and split-first reorder give two equal signs whose product is + for even k. Edge-major and direction-block crossings are even. Its weighted scalar is therefore \((-1)^j\pi^j\prod_{i\in S}\mathcal W_i\). This sign combines with the low direct sign to the same \((-1)^m\) for every even subset. The nonisolated broad sites contribute \(G_i(A)\). Thus the displayed complete broad sum follows, including S empty (the total collapse).

For completeness the single return's real time integration gives its splitwise Cauchy density
\[
\frac{2A\sqrt{s(1-s)}}{\pi[(v-(1-2s)A)^2+4A^2s(1-s)]}
\]
by multiplying \(F_T(2A)/\sqrt\pi\) by the normalized spatial bridge Gaussian and integrating \(T^{-2}e^{-D/T}\). Integrate s with \(x=1-2s\): the remaining semicircle integral \(A/(2\pi)\int_{-1}^1\sqrt{1-x^2}/(A^2+v^2-2Avx)\,dx\) is \(W_A(v)\). This single-return computation is independent of rank and of any rank-four full profile formula. Integrating against the ordinary Gaussian verifies the error-function expression, by integration by parts for the \(x^{-2}\) tail. Positive width parameters are arbitrary, not assumed small.

## Quantitative narrowing without compact profiles at u,w,z

Scale A to 1 and write \(\eta=\epsilon/A\). On a proper prefix not in the broad sum, some narrowed coordinate is detached. If its low component is unbalanced, its position is exactly zero in the limit and its profile is \(e^{-1/(4\eta^2)}\le\sqrt\eta\) for \(0<\eta\le1\). (An incompatible anchored signed constraint dies in the affine Gaussian already.) If balanced detached, that site's coordinate has a nonzero linear coefficient on at least one genuine **high** pivot Gaussian y coordinate. In the signed inverse minor an entry on that pivot is half-integral with modulus at least 1/2; thus its coefficient has modulus at least \(\sqrt{t_i}/2\). At fixed affine and ratio coordinates, complete the same Gaussian as in the previous sharpened chamber: its precision is bounded above by \(4En\,I\), so the marginal of this linear spatial functional has standard deviation at least \(\sqrt{t_i}/(4\sqrt{En})\). This bound is uniform in the affine center. The normalized narrow factor obeys
\[
L_{\epsilon,A}(v)\le \exp[-\operatorname{dist}(v,\{-A,A\})^2/(4\epsilon^2)],
\]
which has total v-integral at most \(4\sqrt\pi\,\epsilon\). Marginal integration is therefore bounded by \(\min(1,32\sqrt{En}\,\eta a_i)\), after harmless rounding of the Gaussian density factor. Taking the square root, \(a_i\le a_{\mathrm{first\ high}}\) reduces to the very same affine half-moment and retained ratio half-moments in \(\overline C_E\). The revised constant 32 instead of 24 and the exponentially killed case fit in the displayed factor 4. No second narrowed site or additional derivative of F is required. The selected non-atomic group proof applies to bounded profiles in the actual affine exhaustion, so the error is a limit statement for the original joint lower chain. This proves a strict positive-height chamber while keeping p Gaussian widths broad at every rank; it is not a renormalized physical contact claim.

[Exact orientation, Beta and return-weight replay](check_even_rank_broad_gaussian_ear_chambers.py). An independent evaluation of the carrier semicircle integral agrees for 30 additional anchor/profile argument pairs.
