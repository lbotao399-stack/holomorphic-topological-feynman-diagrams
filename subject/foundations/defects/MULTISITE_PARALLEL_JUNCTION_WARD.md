# Multisite parallel-junction Ward recurrence and an explicit three-loop witness

This extends the rank-two two-site Schwinger result and the one-site all-rank parallel-junction formulas to arbitrarily many independently sourced branch interiors. The one normalized real and one holomorphic direction, graph, time ordering, and fixed-position conventions are those of PARITY_PARALLEL_JUNCTION_WARD.md. The result concerns the fully removed normalized Schwinger chain; it does not supply a physical contact subtraction.

The graph is \(K_{2,m}\) plus the central edge between the fixed root and the free junction, \(m\ge2\). There are m long length-two branches, each with its own integrated interior. Let \(u\) be the junction, give it a Schwartz profile g, and put independent Schwartz profiles \(f_i(x_i)\) at the interiors of the first \(k\) long branches, \(1\le k\le m\). The remaining interiors have no real source. Each profile has the repository parity for its oriented real BCs; in particular the two BC signs of each unsourced branch must agree. Holomorphic divergences are \((\lambda_0,\lambda_1,\ldots,\lambda_m)\), no antiholomorphic source, fixed root holomorphic position zero and real height A. All statements below hold for finite Schwartz profiles; no arbitrary multiple unwindowed plane-wave limit is inferred.

The theorem gives a compact \((m+k)\)-simplex angular Ward formula after integrating the common time scale, and both cutoffs can be removed jointly, with error
\[
 O_{A,\alpha,\mathrm{profiles},\lambda,m,k}
 (\varepsilon^\alpha+L^{-\alpha}+L^{-1/2}),\quad 0<\alpha<1/2.
\]
There is a genuinely nonzero explicit three-site/three-loop example below, not just a statement about local form density.

## Exact effective form and slot recurrence

Take original edge order (central, pairs of long edges ordered by branch) and integrated coordinate order (junction, branch interiors in branch order), with holomorphic direction first. As in the one-site notes orient the central edge backward physically, but do the representative calculation with that direct edge forward; it reverses the sign of one slot in each direction, leaving the total unchanged. Use switching representatives with central and first edges direct. The remaining long-path signs are denoted \(\sigma_i\). The representative image weight is the product of the BC signs on the second edges whose image sign is negative, since the prescribed profile parity cancels the switching character in each orbit.

Keep both times \(a_i,d_i\) of a sourced branch, with \(X_i=a_i+d_i\), and convolve only unsourced interiors. For these keep \(X_i=Y_i\) and their original split \(s_i\). Put b for the central time. The real signed closed surrogate forms in **effective base-time order** are
\[
 P_b(A-u),\quad
 (P_{a_i}(A-x_i),P_{d_i}(x_i-\sigma_i u))_{i\le k},\quad
 (P_{Y_i}(A-\sigma_i u))_{i>k},
 \qquad P_T(z)=e^{-z^2/T}d(z/\sqrt T).
\]
Let \(\mathcal A\) be their ordered exterior product. Convolution of an unsourced branch with its interior differential extracted first gives \(-\sqrt\pi P_{Y_i}\). Extracting all unsourced differentials, then restoring the original integrated order, gives the real normalization
\[
\nu=2^m(-1)^{\sum_{i=k+1}^m i}\pi^{-(k+1)/2}.
\]
Indeed moving the interior differential of branch \(i>k\) across the earlier effective factors gives \((-1)^{k+i}\); an additional block swap with the \(k+1\) retained coordinates and the convolution signs leave the displayed exponent. The factor \(2^m\) converts the surrogate time coefficient to the repository's coefficient: exactly m real dt slots survive the spatial pushforward and fixed differentials are zero.

Write \({\bf x}=(u,x_1,\ldots,x_k)\), and decompose
\(\mathcal A=d{\bf x}\wedge\beta+\sum_{j=0}^k d{\bf x}_{\widehat j}\wedge\gamma_j+\cdots\), where \(\gamma_j\) has m+1 pure base time slots and the displayed spatial blocks use increasing order. The real pushforward is \(R=\nu\int g\prod_i f_i\,\beta\,d{\bf x}\). Closedness of \(\mathcal A\), followed by integration by parts in \({\bf x}\), gives the exact real Ward derivative
\[
dR=\nu\sum_{j=0}^{k}(-1)^{k+j+1}
\int c'_j(x_j)\prod_{\ell\ne j}c_\ell(x_\ell)\,\gamma_j\,d{\bf x},
\quad c_0=g,\quad c_i=f_i.
\]
For direct evaluation, the coefficient of \(\gamma_j\) on a sorted set I of m+1 time slots is
\((-1/2)^{m+1}\det[G_{\widehat j}\mid E_I]\) times \(D_T(z)=T^{-1/2}e^{-z^2/T}\) on each of the complementary k slots and \(F_T(z)=zT^{-3/2}e^{-z^2/T}\) on the slots in I. Here G is the effective signed spatial incidence and \(E_I\) the listed coordinate columns. This formula states all Ward signs without a choice of basis for residual currents.

The holomorphic Gram matrix is \(M=\operatorname{diag}(X_i)+b\,{\bf1}{\bf1}^{T}\). In the all-forward long-path basis,
\[
(M\ell)_i=\lambda_i t_{\mathrm{first},i}-\lambda_0b,\qquad
h_*=\lambda_0+\sum_i\ell_i .
\]
Write \(v_i=d(M\ell)_i-(dM\,\ell)_i\). For a sourced branch this is \((\lambda_i-\ell_i)da_i-\ell_i dd_i-h_*db\); for an unsourced branch it is \(\lambda_iY_i\,ds_i+(\lambda_i s_i-\ell_i)dY_i-h_*db\). The holomorphic wedge \(H=d\ell_1\wedge\cdots\wedge d\ell_m\) is \(\bigwedge_i v_i/\det M\). In the bulk all unsourced split slots must be filled by H, leaving exactly
\[
\frac{\prod_{i>k}\lambda_iY_i}{\det M}
 \left(\bigwedge_{i\le k}v_i\right)\wedge
 \left(\bigwedge_{i>k}ds_i\right).
\]
In contrast with a single sourced path, the remaining coefficient can be a polynomial of degree greater than one in the discarded split variables; use exact integration over their full unit cubes in the removed limit, not midpoint substitution.

For the overall exterior convention, multiply \(H\wedge R\) by the fixed reordering sign \((-1)^m\) and holomorphic complementary incidence sign \((-1)^{m(m-1)/2+m+1}\), and use the original edge-time orientation. The complete inward lower chain is the outward upper chain minus the integral of the corresponding \(H\wedge dR\), by finite-box Stokes. This specifies signs also when evaluating the simplex formula. The two signs from reversing the direct central edge cancel between the holomorphic and real factors.

## Time bounds and the compact simplex formula

A nonzero holomorphic base minor selects one time slot from each sourced branch, or selects b and one time slot from each sourced branch except a single branch j. All these selected slots are the k **spatial** real slots of \(\gamma\); every unsourced Y slot is a real time slot. Indeed each sourced row \(v_i\) is supported only on its own pair and the common b. The determinant bound for the holomorphic factor is
\[
\frac{\prod_{i>k} X_i}{\det M}\le
\frac1{\prod_{i\le k}X_i\,(1+b\sum_{i\le k}1/X_i)}.
\]
Holomorphic current coordinates are bounded by the unit-flow estimate in the source-only network, so the remaining slot coefficients are bounded by a constant times the relevant powers of the holomorphic divergences. If b is not selected use \(1/X_i\) in each sourced pair. If b is selected with branch j missing, use \(1/(X_j+b)\) on its two time slots and the spatial b slot, and \(1/X_i\) on each other pair. Each such group has exactly one spatial heat slot. A Laplace integral for its reciprocal total time, followed by its elementary heat transforms, bounds the group by \(C/R_i\), where \(R_i=|A-x_i|+|x_i-\sigma_i u|\). The ungrouped time slots integrate absolutely. In particular the absolute spatial bulk majorant is a constant times
\[
\sum_j |c'_j(x_j)|\prod_{\ell\ne j}|c_\ell(x_\ell)|\prod_{i\le k} R_i^{-1}.
\]
Indeed the time transform of a spatial slot contributes \(\sqrt\pi\,\xi^{-1/2}e^{-2|z|\sqrt\xi}\) and that of each absolute time slot is bounded by \(\sqrt\pi e^{-2|z|\sqrt\xi}\). Near coincidence integrate each x independently, using \(R_i\ge\tfrac12(|A-x_i|+|A-\sigma_i u|)\), producing only logarithmic factors in u. The majorant is locally integrable and Schwartz profiles control infinity. Cutoff deletion costs \(O(\varepsilon^\alpha+L^{-\alpha})\) in this bulk estimate: small-time weights \(T^{-\alpha}\) cost one \(|z|^{-2\alpha}\), integrable against the same group product and the remaining logarithms for \(\alpha<1/2\); large-time weights \(T^\alpha\) in a group change its Laplace power from \(\xi^{-1/2}\) to \(\xi^{-1/2-\alpha}\), also integrable in this range. Ungrouped large-time \(F_T\) moments grow at most like \(|z|^{2\alpha}\). Split-width cutoffs obey the same estimates.

The upper flux is \(O(L^{-1/2})\) for these localized profiles. After rescaling all times by L, the fixed upper edge has time one; at least its group denominator is harmless. If an unsourced branch total is upper, its row supplies an extra base slot, either that branch's total or b. In the former case use its now bounded \(1/Y_i\) and the same sourced grouping; in the latter case b is an extra spatial slot with bounded \(\int_0^1 T^{-1/2}dT\), while each sourced branch has its own spatial slot. These cases exhaust nonzero holomorphic minors because the extra row involves only its branch total and b. The real spatial-time majorant is therefore bounded by \(C\prod_i(1+1/R_i)\) in the scaled coordinates. The profiles become \(c_j(\sqrt L x_j)\), and \(k+1\) integrated spatial measures versus at most k inverse-distance factors give \(L^{-1/2}\), uniformly in the lower cutoff. Thus the fully removed lower chain equals minus the absolutely integrable Ward bulk.

Finally write \({\bf T}=\rho{\bf t}\) for all \(m+k+1\) effective base times, with \({\bf t}\) on their unit simplex. The holomorphic coefficient has degree \(-k\) in \(\rho\), the k spatial and m+1 time slots have total degree \(-k/2-3(m+1)/2\), and the measure contributes \(\rho^{m+k}d\rho\). With \(\mathcal E=\sum_e z_e^2/t_e\), the common scale integral is exactly
\[
\int_0^\infty \rho^{-(m+k+3)/2}e^{-\mathcal E/\rho}d\rho
=\Gamma((m+k+1)/2)\,\mathcal E^{-(m+k+1)/2}.
\]
Equivalently evaluate all shape coefficients at \({\bf t}\) and multiply by this scale factor in place of the Gaussian exponent. The unsourced splits are simple polynomial cube integrations. This is an exact finite-dimensional recurrence/formula; compactness of its time domain does not imply nonsingular angular density at every point.

## Quantitative profile removal and a three-site/three-loop witness

Assume now the sourced long branches are Neumann and their profiles are even. Retain the same fully removed formula, and take the even broad profiles \(f_{i,W_i}=e^{-x_i^2/W_i^2}\cos(j_i x_i/W_i^2)\) with fixed bounded \(j_i\). They tend to one, but naive replacement using the reciprocal majorant alone would not be justified. In the g-derivative Ward term each branch supplies its one spatial interior slot; in an \(f_j'\) term, all branches other than j do the same, since any two spatial slots on one branch would make the already-selected holomorphic minor vanish. In each such **undifferentiated** branch the sum of its Neumann signs and the even x projection give either the first-edge centered F sum or the first-edge centered D difference. This follows directly from the second-edge residual \(x_i-\sigma_i u\): its signed sum is even in \(x_i\) for a spatial slot and odd for a time slot. The derivative of the first heat factor and the mean-value theorem give a gain \(\min(1,A/|x_i|)\) after Gaussian weakening. The differentiated branch need not gain this factor, but \(|f'_{j,W_j}|\) supplies one inverse x power uniformly in \(W_j\). This argument uses the Ward slot rule, not a factorization of the holomorphic determinant.

Away from bounded x the integrated reciprocal is \(O(1/|x|)\), so an undifferentiated branch now has \(1/x^2\) decay. Since \(|f_{i,W_i}-1|\le2\min(1,x_i^2/W_i^2)\), its difference integral is \(O(W_i^{-1})\); similarly \(\int_{\mathrm{far}} |f'_{i,W_i}|/|x_i|=O(W_i^{-1})\). On bounded x, the factors are \(O(W_i^{-2})\) with the same integrable log-in-u bounds. Telescope the product in the g' term and estimate the \(f'_j\) terms directly. This proves **absolute** Ward profile removal for the folded kernel, with error \(O(\sum_i W_i^{-1})\). At constant profiles the fixed-time convolution, or equivalently the absolutely convergent Ward limit after this projection, is the one-site kernel; no interchanging an uncontrolled cutoff limit with a profile limit is required.

For a completely specified three-site/three-loop witness take \(m=3,k=2\), central Dirichlet, all long branches Neumann, \(A=1\), \((\lambda_0,\lambda_1,\lambda_2,\lambda_3)=(0,1,1,1)\), and
\[
g(u)=i\sin(\pi u/2)e^{-u^2},\quad
f_1(x)=e^{-x^2/W^2}\cos(x/W^2),\quad
f_2(x)=e^{-x^2/W^2}\cos(2x/W^2),\quad W=10^{28}.
\]
The one-site source-profile evaluation for these mixed BCs is exactly \(2i\pi^{3/2}/e\). For explicit conservative constants in the removal estimate, there are at most 8 images, 8 nonzero base minors, 3 derivative slots, hol minors ≤36, and spatial incidence minors ≤2. In the even projection of an undifferentiated branch use at most 16 ancillary terms for the whole wave packet test and a bound of 100 per source branch for its gain and heat comparison \(e^{-z^2/(32T)}\). For example on \(|x|\ge2\) the D difference relative to its softened spatial factor is ≤\(24/|x|\) and the F sum is ≤\(100/|x|\) by the mean-value derivative estimates; on the compact region use the separate two heat factors. The six time slots with at most two reciprocal-total groups thus cost at most \((\sqrt{32\pi})^6\cdot32/(R_1R_2)\). On any reflected distances use \(R_i\ge\tfrac12(|x_i\mp1|+|u\mp1|)\); writing \(L(u)=1+\sum_{\pm}\log_+(1/|u\pm1|)\), each base branch integral is bounded by \(8L(u)\), and each variance or derivative integral by \(40L(u)/W\). This follows from the reciprocal bound on \(|x|\le2\) and the \(1/x^2\) or \(|f_W'|/|x|\) integrals outside. Finally \(\int(|g|+|g'|)L(u)^2du<200\) by the Gaussian bound and the integral of \(\log^2(1/|u\pm1|)\) on its unit support. These constants, with the net Ward scalar normalization (including the four time coefficients of the real Ward form) bounded by one, give an error \(<10^{26}/W\) (the companion multiplies a conservative envelope). Hence this finite-width three-site kernel is **nonzero**, with error below 0.01 from the imaginary target. Both even modulations are nonzero and distinct. The wide envelopes are for a transparent rigorous enclosure, not an efficient experimental prescription or a theorem for unwindowed three-site momenta.

## Replay

[The companion checker](check_multisite_parallel_junction_ward.py) checks all 240 ordered four-time Ward coefficient identities in the rank-three effective graph by exact complex Gaussian differentiation over eight image patterns and two rational time choices, checks admissible holomorphic slot counts, and multiplies the explicit witness error envelope. This independently fixes the source derivative signs and does not use numerical extrapolation of a six-time integral.
