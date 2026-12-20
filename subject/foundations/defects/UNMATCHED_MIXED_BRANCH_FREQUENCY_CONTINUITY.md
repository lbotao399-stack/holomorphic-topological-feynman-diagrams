# Unlike-edge branches: the apparent odd \(1/x\) term cancels

Use the normalized parallel-junction Schwinger family \(K_{2,m}\) plus central edge, the source order and phases of MULTISITE_MIXED_SOURCED_WARD.md, fixed \(A>0\) and fixed finite holomorphic divergences. Let each remaining sourced long branch have *arbitrary* first/second BC signs; a matched pair has an even cosine, an unmatched pair has an odd projected sine. Unsourced pairs must match. For any fixed \(m\ge k\ge2\), the fully removed amplitude is continuous throughout \(|p|>\sum_{i=1}^k|q_i|\), including every simultaneous branch-zero subset. If any unmatched branch momentum goes to zero in this region, the limit is zero, as its exact odd projection becomes zero. Otherwise the limiting value is the exact convolution/reclassification of the even zero-frequency pairs. No claim is made on the cone boundary or at fixed \(p=0\).

The case of first-edge Neumann uses the previously proved gain, for either second-edge sign. The new case is first-edge Dirichlet/second-edge Neumann (D/N), with the odd profile. Simply using its unsigned time-integrated bound \(1/|x|\) in the far tail would allow a putative finite odd sine limit. The two real spatial slots cancel this leading term exactly, as follows.

## Slot pairing and estimate

Let \(a,d\) be the first and second times of the target undifferentiated D/N branch i, \(X_i=a+d\), and let its residuals be \(z_a=A-x,\ z_d=x-\sigma u\) in one fixed representative. Set \(h_a=\lambda_i-\ell_i,\ h_d=-\ell_i\) and \(h_*=\lambda_0+\sum_l\ell_l\). The network equation gives
\[
a h_a+d h_d=b h_*,\qquad |h_*|+|h_a|+|h_d|\le C,\qquad |b h_*|\le C\min(b,X_i).
\]
No new determinant identities are required. In the real Ward term, because the derivative is not on \(x\), the \(dx\) has to come from this pair, and both spatial slots in this pair are forbidden by the holomorphic support. After fixing all other slots, moving the spatial \(dx\) to the common place and wedging the complementary time factors gives, up to a single common sign and factor \(1/2\), the pair combination
\[
D_a(z_a)D_d(z_d)\left(h_a\,\frac{z_d}{d}-h_d\,\frac{z_a}{a}\right).
\]
For example \(P_a P_d\) has the \(dx\)-first coefficient \(\frac12D_aD_d(d d\,z_d/d+d a\,z_a/a)\), since \(\partial_x z_a=-1,\partial_x z_d=1\); taking its exterior product with \(h_a da+h_d dd\) gives exactly the displayed opposite signs. If b is spatial, the holomorphic row of the omitted branch j supplies b with coefficient \(-h_*\); the other chosen branch slots are unchanged and this common factor does not depend on which of \(a,d\) is selected. The omitted branch must be j, the branch whose source is differentiated: if its \(dx_j\) were needed, no chosen spatial slot could supply it. This remains true at any m and k. The cancellation is **before** the finite image sum, so no parity relation between other branches is needed.

In the far region \(|x|>4U\), \(U=2+A+|u|\), both \(|z_a|,|z_d|\) lie between \(|x|/2\) and \(2|x|\). Multiplying the bracket by \(ad\) gives exactly
\[
x\,b h_*-\sigma u\,a h_a-A d h_d.
\]
The last two terms relative to the ordinary absolute grouped heat envelope carry the gain \(CU/|x|\). For the first term choose the larger of \(a,d\) for the spatial heat slot: \(D_aD_d\,|x|X_i/(ad)\) is bounded by \(C(D_a|F_d|+|F_a|D_d)\). It therefore suffices to insert \(\min(1,b/X_i)\) in the usual two-slot spatial/time grouping. These estimates also hold with arbitrary mixed **other-branch** spatial derivatives, with weakened Gaussians and their own inverse-residual costs. In particular they are independent of image weights and compatible with other-branch integrations by parts.

### Case 1: b is a time slot

Use the original \(X_i^{-1}\) group denominator for target branch i and use
\[
\int_0^\infty |F_b(A-u)|\min(1,b/X_i)\,db\ \le C\min(1,|A-u|/\sqrt{X_i}).
\]
This follows by integrating below and above \(X_i\) with \(e^{-z^2/b}\le1\) and also by the unweighted time integral. Thus, for \(0<\theta<1/2\), the effective group gains a factor bounded by \(CU^\theta X_i^{-\theta/2}\). The Laplace reciprocal integration over \(a,d\) now gives \(CU^\theta R_i^{-1-\theta}\) in place of \(C/R_i\). Indeed \(\int_0^\infty \xi^{(\theta-1)/2}e^{-cR_i\sqrt{\xi}}d\xi=C_\theta R_i^{-1-\theta}\).

### Case 2: b is a spatial slot

There is necessarily a different, differentiated, missing branch j. Reserve the two relevant terms of the determinant bound so that the time denominator involving i,j,b is \(X_iX_j+b(X_i+X_j)\), and use the previous one-branch denominators for the rest. Ignore the b Gaussian. For the piece requiring a gain, integrate b using
\[
\int_0^\infty\frac{b^{-1/2}\min(1,b/X_i)}{X_iX_j+b(X_i+X_j)}\,db
\le \frac{4}{(X_i+X_j)\sqrt{X_i}},
\]
by splitting at \(X_i\) and using only the linear term in the denominator. The unweighted integral equals \(\pi/\sqrt{X_iX_j(X_i+X_j)}\). Interpolation between the two bounds, followed by \(X_i+X_j\ge X_i\), gives
\[
C_\theta X_i^{-1-\theta/2}X_j^{-1/2+\theta/2}.
\]
Target i has one spatial and one time slot. Missing j has two time slots because its interior differential was removed by the Ward derivative, and b already supplied the spatial slot that restores the group count. The separate Laplace transforms produce \(C_\theta R_i^{-1-\theta}R_j^{-1+\theta}\). In particular one wins a strictly integrable x tail, at a cost only to the **differentiated** other branch.

For bounded u, integrating this weakened j weight against its differentiated source is uniformly bounded as \(q_j\to0\). The factor \(|q_j|\) is supplied by the derivative. On \(|x_j|\le 2(8U+1/|q_j|)\), the bounded region has at worst the previous local logarithm and the long interval gives \(C|q_j|^{1-\theta}\). Outside, both residuals are large; two integrations by parts cost \(C|q_j|^{-1}(8U+1/|q_j|)^{-2+\theta}\le C|q_j|^{1-\theta}\). The same differentiated term is identically absent at \(q_j=0\). This estimate does not divide by \(q_j\) without its own tail distance. The error term \(CU/|x|\) in the slot algebra uses the unmodified groups. Consequently every undifferentiated D/N branch tending to zero gives a compact-u difference bounded by a constant times \(|q_i|^\theta\): on \(|x|>4U\) integrate \(\min(1,|q_i x|)|x|^{-1-\theta}\); on the bounded x interval its sine is \(O(U|q_i|)\) and only the usual local logarithms are lost. If the derivative is on i itself, the bare \(|q_i|\) and the far-oscillatory cutoff bound already give \(O(|q_i|(1+\log(1/|q_i|)))\). N/D is simpler by the first-edge centered gain and the same sine estimate.

## Uniform common u tail and simultaneous zeros

There is a useful preliminary bounded estimate even without the slot cancellation. For an undifferentiated D/N branch, integrate \(|\sin(qx)|/R_i\) up to \(T=8U+1/|q|\). On \(|x|\le 8U\) the reciprocal is \(O(1)\) after integration for large u, or logarithmic on compact u. Between \(8U\) and T use \(|\sin(qx)|\le|q x|\), which costs O(1) uniformly. Outside the smooth mask at T use two integrations against its own phase; they cost \(C/(q^2 T^2)\le C\). For differentiated D/N, use exactly the differentiated-D estimate from MATCHED_MIXED_BRANCH_FREQUENCY_CONTINUITY.md (derivative parity does not change the large-distance bound). These uniform estimates only claim size, not yet convergence of an odd source at zero. Crucially both the far-x phase cutoff and its \(x\)-IBPs lie outside the moving-center regions.

Now repeat the constant tangents of MATCHED_MIXED_BRANCH_FREQUENCY_CONTINUITY.md with these two provisional bounds and the previously established other-branch bounds. Two integrations in the protected u direction gain \(U^{-2}\), uniformly when the phase derivative is bounded below by \(|p|-\sum |q_i|\). A near-center tangent does not hit small residuals. On every outer-x phase cutoff chart it is just \(\partial_u\) in that branch, so the repeated \(x\)-IBPs preserve the gained \(U^{-2}\) and act on their own weakened Gaussian factors; \(u\)-derivatives of the \(T=8U+1/|q|\) masks also cost \(U^{-1}\) per derivative. Thus the tail is \(O(M^{-1})\) uniformly on compact subsets of the strict cone, even as any subset of branch frequencies tend to zero. Work on finite time boxes before integrating by parts; the same estimates are independent of the boxes.

On compact u, all other undifferentiated odd branches can use the provisional bounded oscillatory estimates above, even if they too tend to zero, since we only need one vanishing factor if a target odd branch is heading to zero. Any other-branch IBP acts on its heat factors and does not spoil the target pairing. In case 2 keep the weakened j bound already proved. If all the vanishing branch frequencies are even, telescope their cosine changes as before; the provisional uniform odd bounds apply to the unchanged factors. Local logarithms in u remain integrable after taking products. Therefore the amplitude has the asserted continuous limit also along simultaneous zero-branch approaches. Upper flux vanishes as before for the nonzero full vector; no independent assignment to zero-frequency distributions has been made.

The companion verifies the complementary time-slot sign with exact multilinear algebra and the scalar denominator estimates and power transfer. This is a continuity theorem for the original normalized chain in this graph family, not a claim about a physical counterterm, a derivative in frequency, or any resonance on the boundary of the strict cone.
