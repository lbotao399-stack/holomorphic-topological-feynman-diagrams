# A profile-dependent divergent real central mark on the mixed three-loop graph

Take the mixed \(H=T=1\) graph with one central path of length one and three side paths of length two. Use [the two-loop diamond conventions](real_theta_central_contact.md), adding a third side vertex \(w\) and ordered propagators \(P(w)P(x-w)\) on the right. The central derivative \(\partial_{u_x}d'P_a(x)\) yields the scalar density
\[
-\frac{\pi^{9/2}}{32}\partial_{u_x}G_a(x) B_1(x;y)B_2(x;z)B_3(x;w).
\]
Here \(B_i\) are precisely the alternating branch factors defined for the diamond, with their two cutoffs \(t_{i,1},t_{i,2}\). The coefficient follows from \((-2i)^4=16\), the heat factor \(-\pi^{3/2}\), and the three wedge factors \((\pi/8)^3\).

For an arbitrary Schwartz test, let \(c\) be the coefficient of \(z_y z_z z_w\) in its third Taylor jet at complete coincidence. With \(\rho_{i,k}=t_{i,k}/a\), define
\[
I(\rho)=\int_{(0,\infty)^3}
\frac{\prod_{i=1}^3 [1-(\rho_{i,1}+\rho_{i,2})p_i]_+}
{\sqrt{p_1p_2p_3}(1+p_1+p_2+p_3)^{7/2}}\;d^3p.
\]
The evaluated density is \(-3\pi^6 I(\rho)c/(2\sqrt a)+O(1)\) as \(a\downarrow0\), uniformly in all six side times. In particular if all side cutoffs are \(o(a)\), the leading coefficient on the Gaussian monomial test \(c=1\) is \(-4\pi^7/(5\sqrt a)\). At equal cutoffs the ratio to this leading coefficient is 0.2303842074888599443996063. Strict profile dependence also follows by restricting the positive side-first integrand to \(p_i<1/2\) and multiplying by three factors \(1-2p_i<1\).

To show only this coefficient can diverge, use the uniform branch-jet bounds from the diamond proof. Each branch functional equals its linear Taylor moment, bounded uniformly in \(x\) and the times, plus \(O(|x|)\) on a Schwartz test. Tensor all three branch functionals and evaluate the test at \(x=0\), at cost \(O(|x|)\) in the integrand. Thus a possible divergent term requires one linear Taylor jet in each side vertex. Joint complex rotation forces each of these jets to be its holomorphic coordinate, since the product of alternating factors has weight \(-3\). The \(O(|x|)\) error is bounded after integrating against \(\partial_{u_x}G_a\). It remains to evaluate the divergent coefficient on \(z_y z_z z_w e^{-|x|^2-|y|^2-|z|^2-|w|^2}\).

Conditioning on \(x\) in the Schwinger Gaussian, the only nonzero Wick choice is \(-u_x\bar z_{\mathrm{residual}}\) in all three branches: any real residual has no matching additional real variable on that branch. The three complex residual pairings are \(2S_i\), and \(E[u_x^4]=3V_x^2\), so the normalized Wick expectation is \(-24 V_x^2 S_1 S_2 S_3\). The Gaussian volume is \(\pi^6(\mu A_1 A_2 A_3)^{-3/2}\), with \(A_i=1+u_{i,1}+u_{i,2}\) and \(\mu=1+(4a)^{-1}+\sum_i(u_{i,2}-u_{i,2}^2/A_i)\). Substitute \(V_x=1/(2\mu)\), \(S_i=1/(2A_i)\), the six Schwinger factors \((2/\sqrt\pi)^6\), and \(\partial_{u_x}G_a=-(2/(4a))u_xG_a\). Rescaling Schwinger variables by \(A=4a\) leaves overall \(-3\pi^6/\sqrt A\). As in the diamond proof, replacing \(A\) by zero in the rescaled scalar weight causes \(O(\sqrt A)\) integrand error after integration, uniformly in its ratio-dependent domain. For each branch the rescaled sum of the two positive variables is at least \(4p_i\). Replacing its denominator by the zero-\(A\) version has relative error bounded by \(C\min(A/p_i,1)\). The change in the rescaled Schur denominator is at most \(4A\). In the \(p_i\) variables, integrating the relative errors against \(p_i^{-1/2}\) and splitting at \(p_i=A\) gives \(O(\sqrt A)\), since the other variables retain the convergent Schur weight. This is an \(O(1)\) error in the original pairing.

On each branch use \(p_i=U_{i,1}U_{i,2}/(U_{i,1}+U_{i,2})\) and \(r_i=U_{i,1}/(U_{i,1}+U_{i,2})\). The interval for \(r_i\) has length \([1-(\rho_{i,1}+\rho_{i,2})p_i]_+\), and the zero-\(A\) weight is the displayed one. The side-first integral is \(\Gamma(1/2)^3\Gamma(2)/\Gamma(7/2)=8\pi/15\). The equal-cut integral is independently checked by a Laplace transform quadrature and direct cube quadrature after \(p_i=x_i^2\).

This is the leading local divergence of one ordered, differentiated mark only. It does not assert that the remainder after removing the divergence converges, nor that the divergence survives the sum over marks or assignment of the physical operator.

Run `python subject/foundations/bv/marked/verify_real_theta_three_loop_contact.py` to compare the independent Laplace-transform and direct-cube integrals.
