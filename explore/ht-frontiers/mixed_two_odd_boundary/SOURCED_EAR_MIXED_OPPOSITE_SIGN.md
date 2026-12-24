# Strict opposite-image sign in the native mixed sourced-ear channel

Use the sourced non-articulated two-ear graph and physical parity of SIMPLE_SOURCED_EARS_TWO_LABEL_EXACT_WITNESS.md. This note proves the strict sign of both opposite-image terms in the remaining native mixed core. Their sum is opposite to the no-ear native mixed sign. Together with SOURCED_EAR_MIXED_SAME_SIGN_BOUNDS.md this separately characterizes three types of subchannels, but no sign is claimed for their aggregate or for either individual full physical core label.

## Fixed old conductances: covariance signs

Use the native lone reflected 01 core representative with ordinary active source pair 0,2. The centered signed real Gaussian (before effective ear weights) splits into independent common coordinate S=x0+x1 with variance 1/(2a), and all differences of the ordinary network with 01 deleted. This follows by writing x0=(S−Δ)/2, Δ=x1−x0, and observing the real exponent aS² plus the direct deleted-network difference energy. Let x=x0, d=x2−x0, and r=x2+x0=S+d−Δ. If R_ij denotes the effective resistance in the deleted ordinary network, then
[
 \operatorname{Cov}(\Delta,d)=(R_{01}+R_{02}-R_{12})/4>0,
 \quad \operatorname{Var}d-\operatorname{Cov}(\Delta,d)
   =(R_{02}+R_{12}-R_{01})/4>0.
]
Also VarΔ−Cov(Δ,d)>0 by the third such inequality. Strictness here follows from the ordinary unit-voltage maximum principle (every third vertex is strictly intermediate since all five deleted graph edges have positive conductances and none of these three nodes is a separating terminal). Equivalently write the covariances via the inverse reduced ordinary Laplacian and the associated harmonic potential. Consequently
[
 \operatorname{Cov}(d,r)>0,\quad
 \operatorname{Cov}(x,d)<0,\quad
 \operatorname{Cov}(x,r)=\tfrac12[\operatorname{Var}S+\operatorname{Var}\Delta-\operatorname{Cov}(\Delta,d)]>0 .
]

The conditional old determinant on active endpoint x0,x2 is a positive scalar times (1-\kappa x^2), with κ>0 as previously derived, before restoring its common orientation sign. In particular (m=\kappa\operatorname{Var}x<1), since the unmarked mixed Gaussian contraction is strictly positive. This can also be checked directly: (m=ec(1+a/C)/K), where C=deleted effective conductance between reflected endpoints 0,1, (K=P+ec+aE), (P=dE+ef), (E=c+e+f). Then (K(1-m)=P+a(E-ec/C)>0), by (CE-ec=P(1-P/J)), (J=(b+d)(c+e)+f(b+c+d+e)) and 0<P<J.

## Strict opposite-image sign by Gaussian differentiation

At auxiliary Laplace time λ>0 the two opposite image real factors, after integrating the effective ear conductances, yield −2 f_λ(d)f_λ(r), (f_\lambda(z)=z/\sqrt{\lambda+z^2}); factor 2 is the two orders. The Gaussian Stein identity for the joint centered triple (x,d,r) gives
[
 \begin{split}
 \mathbb E[(1-\kappa x^2) f_\lambda(d) f_\lambda(r)]
 ={}&(1-m)\mathbb E[f_\lambda(d) f_\lambda(r)]\\
 &-\kappa C_{xd}^2\mathbb E[f_\lambda''(d) f_\lambda(r)]
 -2\kappa C_{xd}C_{xr}\mathbb E[f_\lambda'(d) f_\lambda'(r)]
 -\kappa C_{xr}^2\mathbb E[f_\lambda(d)f_\lambda''(r)] ,
 \end{split}
]
with C the covariances listed above. The first expectation is strictly positive: for positive correlation, conditioning on d gives an odd conditional mean of the increasing odd function f(r), with the sign of d. The two second-derivative expectations are nonpositive because f''(z) has sign opposite to z. The first-derivative expectation is strictly positive and its covariance prefactor C_xd C_xr is strictly negative. Thus the right-hand side is strictly positive at every positive old conductance and λ. Multiplication by the opposite-image factor −2 gives a strictly negative contribution in the positive-unmarked convention, jointly throughout the remaining positive time parameters. All measures in the auxiliary Laplace representation are positive, and the original absolute convergence justifies its use; the pointwise signed identity is not an assumption of convergence for each separate derivative expansion.

## A separate explicit magnitude bound

One may omit this coarse magnitude bound in a sign-only statement. The total two opposite images have absolute weight at most 2 because |f_λ|≤1. With source multiplier 9/32, the integral of the unsigned envelope (1+\kappa x^2) before source multiplication is exactly
[
 A_+=1/36 + \mathbf E_\nu[ec/J]/6,
]
where ν is the positive normalized deleted-law measure of the unweighted native K4 coefficient. To see the correction, the mixed unmarked a shape is (a K(1-m) da/(1+a/C)^4), times factors fixed in the deleted network. The m-portion inserts (a ec(1+a/C)da/(1+a/C)^4). Using the deleted-law normalization and the explicit two degree-one beta moments gives (I_m=\mathbf E_\nu[(P/J)(ec/J)]/6=\mathbf E_\nu[ec/J]/12): the second equality uses swapping deleted endpoints 0 and 1, so P/J→1−P/J and ec/J is fixed. Thus A_+ is unmarked 1/36 plus twice I_m.

Branch exchange also gives (mathbf E_\nu[ec/J]=\mathbf E_\nu[bd/J]). With normalized deleted coordinates B=b+d,D=c+e,B+D=1, b=Bx,c=Dy, X=x(1−x), Y=y(1−y), C0=BX+DY, M=(Bx+Dy)(1−Bx−Dy), one has ( (ec+bd)/J \le (D²Y+B²X)/(BD)) and (D²Y+B²X\le C0\). The normalized f-integrated ν density then gives the upper bound ( (2\pi)^{-1}\int \sqrt{XY}/M^{3/2}, dB dx dy) for the single expectation. Use M≥BX+DY and evaluate the B integral as (2/[\sqrt X\sqrt Y(\sqrt X+\sqrt Y)]). Finally (1/(\sqrt X+\sqrt Y)\le(1/\sqrt X+1/\sqrt Y)/4) gives (mathbf E_\nu[ec/J]\le1/2), hence A_+≤1/9. The opposite pair absolute magnitude is thus ≤1/16 including both images and the explicit source scale. This bound alone is too weak to sign the total mixed term relative to the 5/336 E witness at present.

## A fixed-core physical boundary-label contrast

For either of the two explicit core labels L_α of SIMPLE_SOURCED_EARS_TWO_LABEL_EXACT_WITNESS.md, keep its six labels and the all-N exterior labels unchanged. Change only the two ears, from both N,N to both D,D. Both are admissible physical assignments: a standalone ear has incident-product +1 and the two new D labels incident on each terminal change its product by (-1)^2=+1. In direct-front tree gauge each D back contributes − on a reflected back, so the two opposite-image pieces alone reverse sign. The active reference has zero opposite-image moment by independent S and Δ parity; the passive-swap core cancellations hold for either ear boundary choice. Therefore the exactly normalized physical difference at fixed core label is (4\alpha J_{12,\rm opp}) times the common exterior profile factor, where (J_{12,\rm opp}) denotes the signed sum of the two opposite-image mixed contributions (including sourced-ear multiplier). It is strictly nonzero for **either** specified core label and any outer profile having nonzero exterior factor. This proves a comparison between two actual physical assignments for each fixed core label, not a noncancellation in one of the original all-N absolute responses.

For an explicit conservative bound set a=1 and restrict the deleted five conductances to [1,2] and auxiliary λ∈[1,2]. There κ≥8/30>1/4. In the ordinary deletion, inject at site2 with 0 grounded. Its ordinary voltage V2≥1/(b+d+f)≥1/6, while V1=(dV2+eV3)/(d+e)≥V2/3≥1/18. Hence |C_xd|≥1/72. Also C_xr≥VarS/2=1/4. Variances of d and r are at most 1/2 and 1, using the direct deleted links 02 and 12 for resistance bounds. Thus probability both |d|,|r|≤2 is ≥5/8 by Chebyshev and the union bound. On that event each f′_λ≥6^(−3/2)>1/15, giving E[f′(d)f′(r)]≥1/360. The positive Stein moment is therefore at least 1/207360 from its cross term alone.

On this box the bare original Gaussian time density before its endpoint bracket is ≥10^(-15): the expression is a^(1/2) P K∏g_i^(3/2)/(2π sqrt(τ_del) τ_o^4), with P,K≥1 and both reduced determinants ≤1000 by symmetric row bounds. The Laplace scale G is the ordinary old effective conductance of active terminals 0,2, so 1≤G≤6; its weight G⁴ λ³ exp(−λG)/6 exceeds 1/(2·10^6) on the selected λ box. The five log intervals have total volume ≥1/32, the sourced-ear multiplier is 9/32 and the opposite pair factor is 2. These rational factors show (|J_{12,\rm opp}|>10^{-30}). At g=tent_A the exterior magnitude is (1−log 2)/2>1/8; multiplying by 4 proves a finite-width physical difference of magnitude >10^(-31) for either fixed core label. This bound is deliberately conservative; all omitted times have the same sign for this difference by the Stein argument.