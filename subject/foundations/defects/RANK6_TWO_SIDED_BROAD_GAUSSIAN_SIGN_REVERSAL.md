# Two-sided nonparallel rank six: actual broad-width sign reversal at positive height

This graph is genuinely different from the one-sided \(p=4,q=1\) broad-ear family. Use **two** length-two paths \(r\to x_i\to u\), \(i=1,2\), and **three** paths \(r\to z_j\to w\), \(j=1,2,3\), with the same central b:r→u,c:r→w,e:u→w. Edge order is b, both x pairs, c,e, all three z pairs (paired within each side); real/hol spatial order is u,w,x ears,z ears. All edges have D signs, all compatible profiles are even, and all ear hol sources are 1. At the two junctions put \(\lambda_u=0,\lambda_w=-1/2\), so the full split midpoint effective terminal sources are **(1,1)**, not the (1,−1) of the earlier homogeneous family. The root is at holomorphic origin and real height \(A>0\). The graph has 13 edges, 7 free vertices and rank six.

Choose one broad ear x1 and one broad ear z1; their ordinary centered even Gaussian profiles are \(G_i(v)=e^{-\beta_i(v/A)^2}\). All remaining five sites, including both junctions, have the narrow double-peak profile of [the broad-ear limit](EVEN_RANK_BROAD_GAUSSIAN_EAR_CHAMBERS.md), with common \(\epsilon>0\). Put \(g_i=e^{-\beta_i}\), \(W_i=\int W_A(v)G_i(v)dv\) with its earlier explicit erf/erfc formula. Then the actual jointly removed signed amplitude obeys
\[
\boxed{\quad K=\pi^3\left[\frac{g_xg_z}{35}-\frac{W_xW_z}{45}\right]
+O\!\left(4\overline C_{13}\sqrt{\epsilon/A}\right).\quad}
\]
The two displayed contributions have **opposite signs on this one fixed graph with fixed hol sources**. In particular, at every positive A and e.g. the explicit finite \(\epsilon/A=10^{-272}\), choosing \((\beta_x,\beta_z)=(1/10,1/10)\) makes the full period strictly positive, whereas \((2,2)\) makes it strictly negative. No wave near a node or physical local contact identification is involved.

## Directed Gaussian block calculation for the two needed direct channels

For arbitrary \(p',q'\) surviving ear counts with \(p'+q'=2m'+1\) odd, keep the corresponding sub-order b,x pairs,c,e,z pairs for its anchored direct channel. After the low homogeneous radial projection to e=1 and the two side split averages, set \(P_c=1/b+\sum_i1/X_i,\ Q_c=1/c+\sum_j1/Z_j,\ D=P_c+Q_c+P_cQ_c\). For midpoint terminal hol sources \(L_u,L_w\), the remaining h row has coefficients
\[
h_b=\frac{(Q_c+1)L_u+L_w}{bD},\qquad
h_c=-\frac{L_u+(P_c+1)L_w}{cD}.
\]
The hol prefactor after filling the split slots is \(1/(bcD)\). On the direct signed channel the Gaussian precision is the symmetric matrix with diagonal \(P_c+1,Q_c+1\), off-diagonal -1, determinant D. The two relevant polynomials are \(u^{p'}w^{q'+1}\) and \(u^{p'+1}w^{q'}\); either the first is even-even and the second odd-odd, or vice versa (both evaluate by the same covariance, with no e-image averaging). If \(M_{r,s}\) is the Wick numerator for the indicated monomial with covariance numerators \(Q_c+1,P_c+1,1\), the Gaussian integral is \(\pi M_{r,s}/[2^{m'+1}D^{m'+3/2}]\). Direct path convolutions give \(P_T(-v)=-P_T(v)\), with that minus canceled by the Gaussian spatial-convolution minus.

The original signed orientations are as follows. The e slot is index \(2p'+2\) and its e=1 slice sign is positive. The cycle minor of the chosen second-edge slots and e has sign \((-1)^{q'}\) (move e past the q' z-cycle columns). The corresponding incidence-plus-time matrix divided by that minor has sign \((-1)^{m'+1}\): its non-time rows are b, first x slots, c and first z slots; moving second x slots, e and second z slots past later such rows crosses \(p'(p'-1)/2+p'(q'+1)+q'+q'(q'-1)/2\) positions, and the remaining spatial arrival minor has sign \((-1)^{p'+q'+2+p'}\). Restoring real interior coordinates and moving split slots first together contributes \((-1)^{q'}\), since those two crossing sums differ by exactly q' (the e slot precedes every z path in the first and is absent in the sliced second). In the h_b real spatial b,e extraction and h_c real spatial c,e extraction the determinant/time sign is \((-1)^{p'}\) in either case: for h_b the b/e spatial permutation brings e across \(p'+1\) slots, and for h_c the h_c time coordinate passes the same number. The p'+q' time factors at the ear slots give their common minus, while b or c has a positive forward-anchor time factor. Thus the net channel orientation sign is \((-1)^{m'+1+p'+q'}=(-1)^{m'}\). Even direction-block crossings add no sign. All 2-valued normalized real time-slot factors cancel their surrogate halves; unlike the homogeneous image-summed theorem there is **no** \(2^{p'+q'+1}\) from representative summation.

Consequently the remaining signed beta integral is
\[
\frac{(-1)^{m'}}{2^{m'+1}}
 B_P B_Q\int\!\frac{P_c^{p'/2+1/2} Q_c^{q'/2+1/2}}{D^{m'+7/2}}\,
\big[((Q_c+1)L_u+L_w)M_{p',q'+1}-(L_u+(P_c+1)L_w)M_{p'+1,q'}\big]\,dP_c\,dQ_c ,
\]
with \(B_P=\Gamma(3/2)\Gamma(1/2)^{p'}/\Gamma(p'/2+3/2)\) and likewise \(B_Q\) with q'. These beta factors group b,x-ear conductances and c,z-ear conductances. There is no additional Gaussian pi because the two retained Gaussian variables' integral cancels the real normalization residue \(\pi^{-1}\).

For \(L_u=L_w=1\) the integrand numerator polynomials for (2,3) and (1,2) are, respectively,
\[
3P_c^2 Q_c^2-3P_c^2+6P_cQ_c^2+3P_cQ_c+3P_c+3Q_c^2+3Q_c,\qquad
-P_c^2Q_c-P_c^2+P_c+Q_c .
\]
To check them, a monomial \(P_c^iQ_c^j\) integrates to
\(B(q'/2+3/2+j,p'/2+3/2-j)B(i+j,q'/2+3/2-i)\); the constant cancels identically and all other displayed monomials are integrable separately. The evaluated direct periods are \(+\pi^3/35\) and \(+\pi^2/45\), respectively. The lower (1,2) direct channel is *not* an A=0 full image-summed application, and does not use the p-even/q-odd Wick signs of the old one-sided family.

## All positive-height groups, not a selected-corner conjecture

The actual original affine exhaustion with the five narrowing sites applies as in the broad-ear result. If any narrow site is in a detached low component, its Gaussian profile is bounded by the same exponentially small zero-site estimate or by projecting one high pivot and using its Gaussian marginal concentration. This yields \(O(4\overline C_{13}\sqrt{\epsilon/A})\) with identical \(E,n,h\); the source sum is still below E. The argument depends on graph incidence estimates and the bounded profile envelope, not on which junction owns more ears. If all five narrow sites are anchored, detached broad sites can only be isolated x1 and/or z1. Rank counting forces every other edge present: with k isolated ears the low rank is \(7-k\) and necessity \(2(|\mathcal S|-(7-k))\ge|\mathcal S|-1\) forces \(|\mathcal S|=13-2k\). Thus the only possible exactly retained groups are total collapse and the three subsets of the two broad ears. A single isolated broad ear leaves odd low real degree and its centered direct image Gaussian pushforward vanishes; this is an exact parity zero chartwise at fixed high times.

With both isolated, the low graph is the (1,2) graph just evaluated. The outer x return modifies only the effective low u source and the outer z return modifies only the w source. Each broad Gaussian is even, so each weighted return split is symmetric, and the linear low terminal-source dependence averages its split to 1/2 exactly. This restores midpoint \((1,1)\) on the low graph. The two return blocks are both D and carry the original paired-order \(-\pi W_x W_z\). Moving complete pairs across the original edge list is even, spatial swaps occur in both directions, and low/high relative degrees here are even; hence no hidden sign accompanies the two-component split. Their product with \(+\pi^2/45\) is negative. The total-collapse term is the balanced direct \(+\pi^3/35\) weighted by \(g_x g_z\). This proves the full formula, not just the signs of two local models.

## Quantitative width contrast

For the ordinary Gaussian \(g=e^{-\beta}\) the normalized return ratio is
\[
W/g = \tfrac12\int_0^\infty\min(1,v^{-2})e^{\beta(1-v^2)}dv .
\]
At \(\beta=1/10\), \((W/g)^2\le e^{1/5}<5/4<9/7\), yielding positive limit at least \(\pi^3e^{-1/5}(1/35-1/36)\). Here \(e^x<1/(1-x)\) for \(0<x<1\). At \(\beta=2\), \(W/g\ge\frac12\int_0^1[1+2(1-v^2)]dv=7/6\), whose square exceeds \(9/7\), giving negative limit with magnitude at least \(\pi^3e^{-4}(49/1620-1/35)\). With \(\pi>3,\mathrm e<3\) both margins exceed \(4\cdot10^{-5}\), which dominates the rigorous finite error at \(\epsilon/A=10^{-272}\), since \(\overline C_{13}<10^{131}\). The narrow width is conservative, while the **broad widths are ordinary finite Gaussian choices, unshrunk**. This proves a topology-specific sign change as broad source widths vary, not a restatement of the one-sided fixed-sign family or a physical counterterm interpretation.

[Exact Wick, Beta, and margin checks](check_rank6_two_sided_broad_gaussian_sign_reversal.py).
