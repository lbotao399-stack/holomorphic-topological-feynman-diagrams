# Affine greedy ratio charts: joint lower removal with an independent ear wave

This gives a direct, cutoff-uniform **joint lower-chain** argument, not a Ward-resonance extrapolation. In the repository's one-holomorphic/one-real normalized Schwinger setup assume zero fixed holomorphic positions, no antiholomorphic source, full-rank ordinary and signed real integrated incidence for the channels in question, and fixed homogeneous holomorphic divergences. In the real direction take one fixed anchor of height \(A\ge0\). The inserted projected real profiles may be any fixed bounded continuous functions, in particular any combination of projected plane waves. The form is of the expected relative degree \(E-1\); fixed differentials are zero. Then each signed inward lower facet admits a limit along arbitrary \(\varepsilon\downarrow0,L\uparrow\infty\), and so does the complete finite signed sum. For the verified nonparallel rank-four graph this includes an independent wave \(\cos(rz)\) at the third ear together with both junction cosines, at **every** fixed \(p,q,r\) and positive or zero anchor. At positive height the proof does not replace the resulting value by a two-junction kernel and does not claim differentiability in r.

## Two opposite greedy bases

Order the edge times in one sector of an inward facet: \(t_1=\varepsilon\le t_2\le\cdots\le t_E\le L\), with ties omitted (null sets). Let \(r_k=\sqrt{t_k/t_{k+1}}\), \(1\le k<E\), and \(\rho_i=\prod_{k<i}r_k\). Thus \(t_i=\varepsilon/\rho_i^2\). Each facet is the finite union over the possible such remaining orders, with the fixed orientation of its inward face. If \(\pi\) is the permutation from ordered slots to the original edge order, the inward normal is positive on the first ordered edge. Its orientation on \((t_2,\ldots,t_E)\) therefore has sign \(\operatorname{sgn}\pi\); the triangular ratio Jacobian has diagonal \(-2t_i/r_{i-1}\), giving total \(\operatorname{sgn}\pi\,(-1)^{E-1}\) in ascending dr order. The lower cutoff has already been imposed by \(t_1=\varepsilon\); the exact remaining domain is \(0<r_k<1,\ \varepsilon/\rho_E^2\le L\). There is no supplementary or artificial lower restriction.

Fix one real signed channel with residuals \(z_i=G_i X+A h_i\), where \(G\) is its signed integrated incidence and h its fixed anchor column. Choose greedily the **earliest/smallest-time** independent spatial rows \(B=\{p_1,\ldots,p_n\}\) in this order, then define real coordinates
\[
y_j=z_{p_j}/\sqrt{t_{p_j}},\qquad
X=G_B^{-1}\big(\operatorname{diag}(\sqrt{t_B})y-A h_B\big).
\]
Every row \(G_i\) is a fixed linear combination of pivots with \(p_j\le i\), by construction. Hence the real heat variables \(v_i=z_i/\sqrt{t_i}\) are
\[
v_i=P_i(r)\,y+c_i a_i,\qquad
a_i=A/\sqrt{t_i}=(A/\sqrt\varepsilon)\rho_i.
\]
Here \(P_i\) is a fixed matrix row of monomials \(\sqrt{t_{p_j}/t_i}=\prod_{p_j\le k<i} r_k\), and \(c_i=h_i-G_iG_B^{-1}h_B\) is independent of all times. In particular the pivot heat variables are exactly \(y_j\), with \(c_{p_j}=0\). The c's vanish simultaneously exactly when the affine constraints at unit nonzero anchor are compatible. The affine root column is the only new contribution relative to the zero-anchor polynomial chart.

On the holomorphic side start with an integral cycle basis C. Choose greedily **latest/largest-time** independent cycle columns, and put them in unit column form by a fixed invertible basis change. A column i is supported only in pivot rows with pivot index \(\ge i\). Divide row k of \(M=CTC^\mathsf T\) and of the current right side \(-CTJ^0\) by the pivot time \(t_{p_k^{\rm hol}}\). All resulting entries are polynomial in r because \(t_i/t_{p_k^{\rm hol}}\) is a ratio monomial whenever the entry is nonzero. The divided Gram determinant is bounded below by one: by Cauchy–Binet the product of the pivot edge times contributes with coefficient one to \(\det M\). Hence \(d\ell\) and its wedge have bounded smooth ratio coefficients on the whole closed cube. Here \(J^0\) is a fixed source solution, and \(\ell=-M^{-1}CTJ^0\) has degree zero under a common time scaling. This rederives the needed angular smoothness without imposing a bound on the largest time S.

The real original time coefficient is accounted for **before** the following change of variables: after extracting the top real spatial differential, the repository heat form equals \(2^{m_R}\) times the closed-surrogate pushforward \(\prod_i e^{-v_i^2}dv_i\), because exactly \(m_R\) real time slots remain. The fiberwise coordinate change \(X\mapsto y\) can then be performed on that closed surrogate, including all of its actual time-dependent differentials. Its orientation sign is fixed by \(\det G_B\); there is no additional volume factor beyond the pullback of the forms. Plane factors are simply evaluated at X, not differentiated. Thus cutoff-dependent spatial phases cause no increase in absolute size here.

## Exact exterior change in the affine terms

Expand the real exterior product using
\[
dv_i=P_i(r)dy+(dP_i(r))y+c_i\,da_i .
\]
After extracting dy and wedging the hol time form, each top-time term is a bounded smooth polynomial-in-y ratio coefficient times its Gaussian, its bounded profiles, and
\[
\bigwedge_{i\in D} da_i\wedge \bigwedge_{k\in K}dr_k,\qquad
|D|+|K|=E-1.
\]
A nonzero affine slot has \(c_i\ne0\); \(da_1=0\) since the minimum time is fixed. Order the selected affine indices \(D=(i_1<\cdots<i_d)\). Put J for the ratio indices not in K. If \(D\ne\varnothing\), the log Jacobian of \(a_D\) versus \(r_J\), keeping \(r_K\) fixed, is the integer step matrix
\[
\frac{\partial\log a_{i_\ell}}{\partial\log r_j}=\boldsymbol 1_{\{j<i_\ell\}}.
\]
Its determinant vanishes unless the ordered missing ratio positions \(J=(j_1<\cdots<j_d)\) put exactly one \(j_\ell\) in \([i_{\ell-1},i_\ell)\), with \(i_0=1\). This follows either by successive row differences or by counting the number of prefix columns in each step row. In the nonzero case its determinant is \(+1\) in the displayed orders and the form can be integrated in **ordinary coordinates** \(a_D,r_K\); there is no \(da/a\) loss. Explicitly,
\[
r_{j_\ell}=\frac{a_{i_\ell}}{a_{i_{\ell-1}}}
\left(\prod_{k\in K\cap[i_{\ell-1},i_\ell)}r_k\right)^{-1},
\qquad a_{i_0}=A/\sqrt\varepsilon .
\]
The upper cutoff becomes \(a_E\ge A/\sqrt L\) when \(A>0\). Extend each transformed integrand by zero when a reconstructed ratio lies outside \((0,1)\). In oriented integration \(da_D\wedge dr_K\) equals a positive ordinary Jacobian times \(dr_J\wedge dr_K\) when the sets are sorted. Its sign relative to ascending dr is \((-1)^{\#\{(j,k)\in J\times K:j>k\}}\), multiplied by the preceding facet/ratio signs and the fixed real spatial sign \(\operatorname{sgn}\det G_B\). A zero step determinant makes the exterior term identically zero, not a negligible cutoff limit. The transformed domain is **exactly** the Heaviside indicator \(0<r_{j_\ell}(\varepsilon,a_D,r_K)<1\) for every reconstructed ratio, \(0<r_K<1,\ a_D>0,\ a_E\ge A/\sqrt L\); here \(a_1=A/\sqrt\varepsilon\) is fixed, not integrated. Equalities of reconstructed ratios to one for later rows are codimension-one conditions in the independent positive affine coordinates (or absent), so are null; ordering ties in the original box are null already. Thus there is no ghost cutoff or measure assigned to determinant-degenerate sectors.

This is the key domination: the pivot variables \(v_{p_j}=y_j\), and for \(i\in D\), the nonzero fixed c's and bounded \(P_i(r)\) give
\[
\sum_i v_i^2\ge c\big(\|y\|^2+\sum_{i\in D}a_i^2\big)
\]
uniformly on the chart. To prove it, use \(|a_i|^2\le C(|v_i|^2+\|y\|^2)\) for the finitely many selected nonzero c's, plus the pivot terms. Thus, after the actual exterior change, the absolute term is bounded by a fixed polynomial in y times this Gaussian in y and \(a_D\), on \(r_K\in[0,1]\), \(a_D>0\). This is integrable independent of both cutoffs and includes the real profile product. Nonselected potentially divergent affine variables need no separate bound: their own Gaussian factors only reduce the absolute value. For \(D=\varnothing\), the corresponding envelope is just the pivot Gaussian times a polynomial on the full closed ratio cube.

## Pointwise limits and actual total-sector exhaustion

For \(A>0,D\ne\varnothing\), at fixed positive \(a_D,r_K\), the first reconstructed ratio \(r_{j_1}\to0\) and all later reconstructed ratios are independent of \(\varepsilon\). The upper constraint eventually holds because \(E>j_1\) and \(a_E\) is then finite positive independent of \(\varepsilon\). The region tests for other reconstructed ratios are unchanged, apart from null boundaries. All \(a_i\) for \(i\le j_1\) become infinite. If any such row has \(c_i\ne0\), the integrand tends to zero by its Gaussian at fixed y. Otherwise its low affine constraints are compatible. For \(i>j_1\), the \(a_i\) are finite positive limits independent of \(\varepsilon\); the corresponding times are \(A^2/a_i^2\). The profiles have pointwise limits because \(\sqrt{t_{p_j}}\to0\) on the first group and to \(A/a_{p_j}\) on the second. This gives a termwise DCT proof independent of the relation between L and \(\varepsilon\).

For \(D=\varnothing\), all times tend to zero at fixed positive ratios. The term vanishes unless all c's are zero, in which case the limiting X is the fully collapsed affine real solution and all profiles evaluate there. At \(A=0\) the affine da terms are absent identically, all c-affine contributions drop out even in frustrated channels, and the same bounded angular cube gives joint removal with all profiles evaluated at zero. This includes arbitrary fixed independent ear waves.

For \(A>0\), this proof establishes more than existence: after compact exhaustion in the **transformed variables** every nonzero limiting term has either total collapse, or precisely one low prefix \(S=\{1,\ldots,j_1\}\) at scale \(\varepsilon\) with ratios bounded on the exhaustion and all remaining times bounded away from both zero and infinity. The integrable dominating envelopes make omitted shape/affine/spatial mass arbitrarily small uniformly, so there is no extra mass from nested comparable-order failures or arbitrarily large spectator times. To assign sector periods, group by this prefix in each ordered chart and send the compact exhaustion bounds to infinity. A localized test of the original variables converges to its appropriate limit inside each of these charts; consequently the earlier one-cluster rank/parity classification and oriented local contraction proofs apply to the groups. This is a genuine total-sector argument for fixed real profiles, not an assumption that separated periods already exhaust the chain. For the nine-edge graph the only possible groups are the nine singletons, four anchored balanced five-edge clusters, and total collapse. The previously unevaluated six ear segment models still need computing if one wants a closed explicit sector sum, but not to establish joint cutoff removal with a new ear waveform.

## Controlled independent ear-frequency dependence

For the positive-height graph, fixed projected \(\cos(pu)\cos(qw)\cos(rz)\) is covered exactly, including simultaneous resonance intersections in all three frequencies. The expansion of the weighted ear pair at the Ward level changes when r is introduced (one cannot use the old split-independent midpoint argument); the affine chart proof avoids all tangential phase denominators. The resulting amplitude is Hölder in any of the fixed real frequencies with exponent every \(0<\theta<1\). In a nonempty D term let \(i_d\) be the last affine slot. All positive-limit \(a_i\) satisfy the simple moment bound
\[
a_i^{-\theta}\le a_{i_d}^{-\theta}\prod_{k\ge i_d} r_k^{-\theta}.
\]
For \(i\le i_d\) use monotone ordering of a; for later i use the exact product, and every later ratio lies in K. The right side has finite moment under the Gaussian affine and bounded ordinary ratio envelope because \(\theta<1\). The limiting real coordinates, divided by A, are bounded linear combinations of constants and \(y_j/a_{p_j}\). Thus the estimate \(|e^{iv}-e^{iw}|\le C_\theta |v-w|^\theta\) gives
\[
|K(A;\boldsymbol p+\Delta)-K(A;\boldsymbol p)|
\le C_\theta (A\|\Delta\|)^\theta
\]
for the fixed finite graph and hol data. Empty D terms are evaluated at the fixed collapsed affine coordinates and obey the same bound. This is controlled low-frequency variation of the independent ear, not a derivative assertion or a second-moment/Taylor interchange. At A=0 the amplitude is independent of all even plane frequencies (and vanishes if any required real source projection evaluates to zero). No physical counterterm or generic priority is asserted.
