# A selected-edge evaluation of crossed multitheta master jets

Graph edge order \(04,05,14,15,23,24,25,34,35\), root 5, in the anti-\(d'\)-then-holomorphic-volume convention of [the four-loop reduction](four_loop_quadratic_contact_reduction.md). The new closed result is
\[
[\lambda_0\lambda_1\lambda_4^2]A_G=2/21 .
\]
The other two ordinary master coefficients reduce to explicit compact rational-function Dirichlet expectations below; no closed period class is claimed for them. The [elementary follow-up](crossed_multitheta_elementary_periods.md) evaluates both of those expectations exactly as well: only the two prism jets are now open.

## Geometry, orientation, and normalizations

Select heat mark 23 and send every other heat time to zero first as in the selected-edge theorem. Set \(\delta=z_2-z_3\), \(q=z_2\), \(s=z_2-z_4\), keeping real coordinates in the same linear transformations; write \(d=q-s=z_4\) and \(l=q+s-\delta\). The paths through the two free sites 0 and 1 give their first holomorphic moments, each \(-4\pi u_d/|d|\), after pairing with \(z_0,z_1\). The remaining core in the \((\delta,q,s)\) variables is the two full alternating branches
\[
B_\delta(q)=R_0(|q|)R_0(|q-\delta|)(u_q\bar z_\delta-u_\delta\bar z_q),
\quad B_\delta(s)\ \text{similarly}.
\]
The heat factor is \(G_a(\delta)\). For orientation, the paths at sites 0,1 require one edge swap each; the core order \(25,35,24,34\) relative to \(24,25,34,35\) has odd sign; the marked index 4 has even Leibniz sign. The complex/real determinants of the relative-coordinate change cancel. Combining the heat sign and \((-2i)^5\) from the holomorphic/anti real volume grouping with four wedge constants \((\pi/8)^4\) yields \(-i\pi^{11/2}/128\). Together with the two ear factors, the remaining normalized calculation is
\[
-\frac{i\pi^{15/2}}8\int G_a(\delta)B_\delta(q)B_\delta(s)\,
\frac{u_d^2}{|d|^2}\,T(q,s,\delta)\,d\delta\,dq\,ds,
\]
where \(T\) is the remaining holomorphic quadratic test. Here and below quadratic expressions of site variables in tests mean their holomorphic coordinates.

## Controlled cutoff removal

Exact ear moments without a test bump can be used in the local limit. With a radial compact bump on each ear equal to 1 near zero, its first moment is \(L^\chi_d=L^\infty_d+O(|d|)\) for small \(d\); the difference is a smooth tail integral with bounded first derivative, since both denominators stay away from their singularities on the tail. The squared-moment difference is even in \(d\), of size \(O(|d|)\) with bounded derivative, using the degree-zero first moment \(L^\infty_d\). Choose compact bumps in \(q,s\) supported sufficiently near zero that these bounds apply throughout to \(d=q-s\).

Rescale \(q,s\) by \(r=|\delta|\) with \(\delta/r\) on the unit sphere. The core integrand including a homogeneous quadratic test has degree zero after the six-dimensional \((q,s)\) volume; the heat average in \(\delta\) is normalized. The only potential absolute tail problem is where one rescaled side variable, say \(Q=q/r\), is much larger than \(|S|=|s|/r\) and 1. There \(B_{\delta/r}(Q)=|Q|^{-6}J(\delta/r,Q)+O(|Q|^{-6})\) and the leading term is odd in \(Q\). For the leading quadratic test at \(Q\) times the even factor \(u_Q^2/|Q|^2\), subtract that leading odd integrand over the symmetric region \(|Q|>2(1+|S|)\); it integrates to zero against the radial \(q\) bump, or radial Gaussian used below. The same parity subtraction applies to the ear-error factor, whose frozen leading dependence at \(d=q\) is even. After subtraction the tail is bounded by \(C(1+|S|)|B_{\delta/r}(S)|\,|Q|^{-4}\); the estimate uses the first derivative of the degree-two multiplier, bounded by \(C|Q|\), and the ear-error derivative just noted. The weighted \(S\) norm is finite. When both large variables are comparable the absolute joint tail is integrable by the two inverse fifth-power bounds and the quadratic test. Thus the retained tails are uniformly small outside a large rescaled ball, uniformly in the unit direction of \(\delta\), and the bumps and ear errors can be removed there by dominated convergence. A quadratic \(\delta^2\) test has simpler absolutely integrable tails. Within bounded rescaled domains all internal endpoint singularities are integrable because the alternating factor vanishes there. This also justifies replacing the remaining compact bumps by a Gaussian regulator tending to 1 in \((\delta,q,s)\) separately; its radial symmetry preserves the odd tail cancellation. The core integrals below refer to this cutoff-independent, angularly paired value, not to an unjustified absolute integral at infinity.

## Coulomb rank-one Schwinger reduction

Represent \(1/|d|^2=\int_0^\infty e^{-w |d|^2}dw\), with the real \(u_d^2\) in the numerator. At finite Gaussian cutoff the integral is absolutely justified before Wick evaluation; \(u_d^2/|d|^2\le1\). For the four branch radial factors use their usual \(s^{1/2}ds\) representations, and scale Schwinger variables by \(4a\). At \(w=0\), condition \(q,s\) on \(\delta=e\); their real conditional residual variances are \(a_1,a_2\), their means \(\alpha e,\beta e\), and the central variance is \(v\). The scalar variance of \(d\) is
\(\chi=a_1+a_2+(\alpha-\beta)^2 v\).
Including \(w\) updates each scalar covariance by
\[
C=C_0-(1-\rho)ww^\top/\chi,\quad
w=C_0d,\quad \rho=(1+2w_{\rm sch}\chi)^{-1}.
\]
Here \(w_{\rm sch}\) is the Schwinger integration variable, distinguished from the covariance column \(w\). The Gaussian determinant acquires \(\rho^{3/2}\), and \(dw_{\rm sch}=-d\rho/(2\chi\rho^2)\).

For \(T=z_d^2\), the complex Wick contractions leave \(8E[u_d^2AB]\), with \(A=u_q C_{ed}-u_e C_{qd}\) and \(B=u_s C_{ed}-u_e C_{sd}\). Both are uncorrelated with \(u_d\). At \(w=0\) they equal \(v(\alpha-\beta)\xi_q-a_1u_e\) and \(v(\alpha-\beta)\xi_s+a_2u_e\), so \(E[AB]=-a_1a_2v\). Under the update each of \(A,B\) is multiplied by \(\rho\), still orthogonal to \(u_d\); the Wick value is \(-8\rho^3\chi a_1a_2v\). Integrating with the determinant and \(dw_{\rm sch}\) yields \(-8a_1a_2v/7\).

For completeness the other two useful quadratic modes are \(T=z_\delta^2\) and \(T=z_l^2\). Write
\[
\Delta=\alpha-\beta,\quad \sigma=\alpha+\beta-1,\quad
D=\chi/v,\quad Z=(a_1+a_2)/v+\sigma^2,\quad W=(a_1-a_2)/v+\sigma\Delta .
\]
The \(w_{\rm sch}\)-integrated Wick moments divided by \(a_1 a_2v\) are
\[
f_\delta=-\frac{32}{15D}-\frac{64\Delta^2}{105D^2},\qquad
f_l=\frac{8Z}{3D}-\frac{64W^2}{105D^2}-\frac{24(2\alpha-1)(2\beta-1)}{5D}.
\]
One verification for either mode \(k\) is to write \(A_k=u_q C_{ek}-u_e C_{qk}\), \(B_k=u_s C_{ek}-u_e C_{sk}\). The complex pairing gives \(8E[u_d^2A_kB_k]\). In residual variables perpendicular to \(d\), write these linear functionals as \(U+\rho V_q+c_q u_d\), \(U+\rho V_s+c_s u_d\). Integration in \(\rho\) then gives
\(4[(2/3)\operatorname{Var}U+(2/5)(\operatorname{Cov}(U,V_q+V_s)+3\chi c_qc_s)+(2/7)\operatorname{Cov}(V_q,V_s)]\).
If \(w_k=C_{0,dk}\), the respective covariances are
\[
(a_1a_2v/\chi)C^\perp_{kk},\quad
2a_1a_2v\,w_k^2/\chi^2,\quad -a_1a_2v\,w_k^2/\chi^2 .
\]
The third term in the middle bracket uses \(\chi c_q c_s=-a_1a_2v\cdot v/\chi\) for \(k=e\); for \(k=l\) it is \(-a_1a_2v\cdot v(2\alpha-1)(2\beta-1)/\chi\). Since \(C^\perp_{kk}=C_{0,kk}-w_k^2/\chi\), these are the displayed two functions; the finite rational covariance checks in the replay independently evaluate the quadratic Wick expressions directly.

## Dirichlet evaluation and reduction of all three master jets

After integrating \(w_{\rm sch}\), each remaining scalar measure component includes \(a_1a_2v\). It yields the usual conductance density \(dp\,dq/[\sqrt{pq}(1+p+q)^{5/2}]\) with independent uniform auxiliary fractions \(\alpha,\beta\). Total mass is \(2\pi/3\). With \(h_1=p/(1+p+q),h_2=q/(1+p+q)\), the law of \((h_0,h_1,h_2)\) is \(\mathrm{Dirichlet}(3/2,1/2,1/2)\), and \(a_1/v=\alpha(1-\alpha)/h_1,\ a_2/v=\beta(1-\beta)/h_2\). At rescaled finite Gaussian regulator the \(\alpha,\beta\) mean ratios and variances differ slightly but converge to these. The remaining integrals are dominated: \(v/\chi\le 1/[\mu(1/S_1+1/S_2)]\), bounded after substituting the original zero-regulator \(p,\alpha,q,\beta\) by a constant times \(1+\min(1/[\alpha(1-\alpha)],1/[\beta(1-\beta)])\). This is integrable on the two auxiliary intervals. Moreover \(Z/D\le1+v/\chi\) and \(W^2/D^2\le Z/D\). The usual rescaled zero-regulator Schur density dominates the base weight. Thus the finite Gaussian calculation can be used in the cutoff-removal limit described above.

Combining the constants in the first equation with \((2/\sqrt\pi)^4\), Gaussian volume, \(a_1a_2v\) and the mass \(2\pi/3\), the normalized Taylor pairing for any of these modes is \(-E[f]/6\). For \(d^2\) use the constant \(f_d=-8/7\), giving \(D_d=4/21\) as a Taylor pairing, hence \(2/21\) for \(\lambda_0\lambda_1\lambda_4^2\) as a source coefficient. Set \(D_\delta=-E[f_\delta]/6>0\) and \(D_l=-E[f_l]/6\). Symmetry exchanging \(q,s\) flips \(d\), and swapping the marked sites sends \(q,s,\delta\) to \(q-\delta,s-\delta,-\delta\), flipping \(\delta\) and leaving \(l,d\) fixed. Thus the off-diagonal terms in \(q=(l+d+\delta)/2\) and \(q-\delta=(l+d-\delta)/2\) vanish in the pairing. The two remaining master source coefficients are therefore
\[
[\lambda_0\lambda_1\lambda_2^2]A_G=(D_l+D_d+D_\delta)/8,\qquad
[\lambda_0\lambda_1\lambda_2\lambda_3]A_G=(D_l+D_d-D_\delta)/4 .
\]
In particular twice the first minus the second is \(D_\delta/2>0\), with a manifestly positive exact integral. Product Gauss quadrature with corner Duffy transformations gives indicative values \(-0.00883294\) and \(-0.07867419\), respectively; these are numerical, not certified rational/period reductions.
