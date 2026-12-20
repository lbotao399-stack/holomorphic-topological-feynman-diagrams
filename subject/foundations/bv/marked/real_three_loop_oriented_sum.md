# A proper-face logarithm survives the oriented sum for a fixed central real derivative

Use the mixed \(H=T=1\), three-loop graph from [the central-mark calculation](real_theta_three_loop_contact.md): a central edge \(x\), with two-edge side paths through \(y,z,w\). Set all seven heat cutoffs to \(a>0\). With the same vertex orientation and propagators, define the degree-eleven primitive
\[
\Omega_a=dz_x dz_y dz_z dz_w\,\partial_{u_x}P_a(x)
P_a(y)P_a(x-y)P_a(z)P_a(x-z)P_a(w)P_a(x-w).
\]
Consider \(d'\Omega_a\), with signs from the exterior Leibniz rule. This is the entire sum of marks for a derivative on the fixed original central edge, not a sum of derivatives on the marked edge itself. Let \(\chi\) be a compact radial cutoff equal to 1 near zero and \(f(w)\) a smooth compactly supported function away from \(w=0\). For
\(\varphi=z_y z_z \chi(x)\chi(y)\chi(z) f(w)\), one has
\[
\langle d'\Omega_a,\varphi\rangle
=
\frac{2\pi^{13/2}}{15}\log(1/\sqrt a)
\int_{\mathbb R^3} f(w)\frac{\bar z_w}{|w|^6}\,dw
+O(1).
\]
Choose \(f(w)=z_w\) times a nonnegative nonzero compact radial bump supported away from zero to witness nonvanishing. The test vanishes on a neighborhood of the full coincidence diagonal. Thus the oriented sum itself has a genuine logarithm on a proper coincidence face under this fixed geometric derivative and equal heat cutoffs. This does not establish the outcome of adding physical BV coefficients, other graphs, or a proper-face subtraction.

## Projection and uniform bounds

By integration by parts the pairing is \(\int\Omega_a\,d'\varphi\), since \(\Omega_a\) has odd degree. When \(d'\) hits \(\chi(x)\), \(x\) remains separated from zero. In each side branch at most one propagator can then be close to its singular point at a time; \(|P_a(b)|\le C|b|^{-2}\) is locally integrable uniformly. When \(d'\) hits \(\chi(y)\), separate a small neighborhood of \(x=0\) from its complement. Near zero \(y\) is in an annulus, \(w\) is separated from zero, and the entire \(w\) path must supply its two differential legs at \(w\); its wedge is \(O(|x|)\). The untouched \(z\) branch supplies both legs at \(z\); its integral against \(z_z\chi(z)\) is bounded uniformly in \(x,a\). Hence the only remaining central singularity has bound \(O(|x|^{-2})\) after multiplying by the \(w\) wedge, which is integrable. The \(\chi(z)\) term is symmetric. Thus all these terms are \(O(1)\). The same separated-\(x\) bound applies in the \(d'f\) term away from \(x=0\).

It remains to analyze \(d'f\) and small \(x\). The \(y,z\) branch wedges give \(2c^2 B_i\,d\bar z_i du_i\) at their respective vertices, where \(c=\sqrt\pi/4\). Both use the first moment \(L_a(x)=\int B_i(x;y)z_y\chi(y)\,dy\). The radial-cutoff error compared with the same moment without \(\chi\) is \(O(|x|)\), since on its support \(|x|\) is small and \(|B_i|\le C|x||y|^{-5}\); the omitted tail times \(z_y\) is integrable. Put \(r=|x|\). Without \(\chi\), rotational covariance and the alternating factor give the moment \(-2u_x\) times the scalar perpendicular second moment
\[
2\sqrt\pi\int_0^{1/(8a)}p^{-1/2}(1-8ap)e^{-p r^2}\,dp.
\]
To see this, Schwinger-parametrize the two \(R_a\) factors, complete the square in \(y\), and use the residual perpendicular variance \(1/[2(s+t)]\). The change \(p=st/(s+t)\) leaves the auxiliary interval length \(1-8ap\). At \(a=0\) this perpendicular second moment is \(2\pi/r\). For \(r\ge\sqrt a\), its difference from this limit is bounded by \(C a/r^3\), replacing the relative loss \(\min(8ap,1)\) by \(8ap\). For \(r\le\sqrt a\) the finite-cutoff moment is \(O(a^{-1/2})\). It follows that \(L_a(x)=-4\pi u_x/r+O(a/r^2+r)\) on the outer annulus, and \(L_a=O(r/\sqrt a)\) in the inner ball.

At \(x=0\), the mixed \(x,w\) projection of the \(w\) path is
\(c^2|w|^{-6} F_x(w)\wedge F_w\), where \(F_v=u_w d\bar z_v-2\bar z_w du_v\); the errors are \(O(r)+O(a)\) uniformly on the given support of \(f\). Errors in the annulus cause \(O(1)\) pairing, as do replacing \(L_a\) by its uncut leading term and \(\partial_{u_x}P_a\) by its uncut form. For the latter use \(|\partial_{u_x}(P_a-P_0)|\le C a/r^5\) for \(r\ge\sqrt a\) from the incomplete-gamma representation. Indeed \(r^{-3}(a/r^2+r)\) is integrable there with bounded integral. In the inner ball, \(|\partial_{u_x}P_a|\le C a^{-3/2}\) times bounded branch first moments, giving \(O(1)\).

## Exact angular coefficient and orientation

At time zero \(\partial_{u_x}P_0=c[(r^{-3}-3u_x^2r^{-5})d\bar z_x+6\bar z_x u_xr^{-5}du_x]\). Wedge with \(F_x(w)\) and multiply by \(L_0(x)^2=16\pi^2 u_x^2/r^2\). The term with \(\bar z_x u_x\) integrates to zero by complex rotation. For the remaining term, the normalized spherical average of \((u_x/r)^2[1-3(u_x/r)^2]\) is \(1/3-3/5=-4/15\). The radial integration is \(\log(1/\sqrt a)+O(1)\). Ordering the holomorphic and antiholomorphic volume forms gives \((-2i)^4=16\), without a sign from moving the two side \(2\)-forms. Combining \(16\), the wedge constants \((2c^2)^2 c^2 c\), the \(16\pi^2\) from the two first moments, the \(4\pi\) spherical area, and the \(-2\bar z_w\) wedge factor gives the stated coefficient.

In the \(w\) integral the remaining differential factor is
\[
(F_w\wedge d'f)/(d\bar z_w\,du_w)=u_w\,\partial_{u_w} f+2\bar z_w\,\partial_{\bar z_w}f .
\]
Integration by parts against \(g=\bar z_w/|w|^6\) yields \(+\int f g\): the vector field is \(u_w\partial_{u_w}+2\bar z_w\partial_{\bar z_w}\), with divergence \(3\) and acting on \(g\) by \(-4\). Thus there is no cancellation of this proper-face logarithm in the signed sum. The replay checks the radial logarithmic slope using the finite-cutoff first moments and heat radial function rather than their limiting forms.

Run `python subject/foundations/bv/marked/verify_real_three_loop_oriented_sum.py` for the independent finite-cutoff radial slope control. The sign and coefficient are obtained analytically above.
