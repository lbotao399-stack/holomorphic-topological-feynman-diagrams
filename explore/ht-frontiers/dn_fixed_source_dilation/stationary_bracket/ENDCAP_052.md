# Joint radial moment sharpening gives left stationary bracket (.052,.9)

Same actual fixed source a=-1 and normalized \(\mathcal A=(96\sqrt\pi/5)xF_H\), \(F=w^2\mathcal A\). For \(0<w\le13/250=.052\), \(F'/w^2>.0579\). Together with the certified negative [.9,1) shoulder this gives the left bracket (.052,.9), not a stationary count. No global log-convexity or log-concavity is asserted: positive pin averaging alone does not control the second log derivative of the phase-paired signed ear or the covariance terms.

Use the exact already proved phase regrouping and positive ear in [ENDCAP_015.md](ENDCAP_015.md) and [ENDCAP_027.md](ENDCAP_027.md). Let \(\beta=1-2w\). Do not drop active damping by replacing radial polynomials by their suprema. The angle-integrated undifferentiated Gaussian/primitive absolute numerators are bounded by 6 and 9, and their twice differentiated numerators (including derivatives of common damping) by \(36+108L+120L^2\) and \(36+170L+212L^2\), retaining the common factor \(e^{-(1-u)^2L}\) at differentiating width \(0\le u\le w\). These are the previously authenticated calculations in [ENDCAP_CONVEX.md](ENDCAP_CONVEX.md) before replacing \(e^{-(1-u)^2L}\) by \(e^{-9L/16}\). Since \((1-u)^2\ge\beta\), the joint budgets may adopt \(e^{-\beta(z+L)}\). At width zero in the pin/passive losses, retain \(e^{-z-L}\).

For \(j=0\) D and \(j=1\) P write \(K_j=z^4/(z+L)^{5-j}\). Use \(Z=z+L,\ v=L/Z\) and Jacobian \(Z\). The exact joint moment is
\[
 T_{s,q,j}(b)=\iint e^{-b(z+L)} z^sL^q K_j\,dz\,dL
 =\frac{\Gamma(s+q+1+j)B(q+1,s+5)}{b^{s+q+1+j}} .
\]
Here q is a nonnegative integer and 2s an integer; divide half-Gamma by \(\sqrt\pi\) and pair with \(\eta\sqrt\pi=1024/525\) when applicable. Let \(U_s(b)=6T_{s,0,0}(b)+9T_{s,0,1}(b)\), \(D_s(b)=\sum_q[(36,108,120)_q T_{s,q,0}+(36,170,212)_qT_{s,q,1}]\). In formulas below the actual half moments include their \(\sqrt\pi\); the code T divides it out for odd n=2s and inserts normalized \(\eta\sqrt\pi\) accordingly. The value loss from \(c_L\) is at most \(w(28/25)U_1(1)+w^2[\eta U_{3/2}(1)+\frac12\eta D_{1/2}(\beta)]\) using the exact \(\int X\rho_0=7/25\). For the derivative loss, \(M'/M\ge-2wz\) and \(M/w\le e^{-\beta z}(\eta\sqrt z+2wz^2)\). Since active \(U'_0=0\), use \(|U'_w|\le w\sup_{u\le w}|U''_u|\) with retained \(e^{-\beta L}\). The resulting derivative-loss factor multiplying \(w^2\) is at most
\[
\eta[D_{1/2}(\beta)+2U_{3/2}(\beta)]+2w[D_2(\beta)+2U_3(\beta)].
\]
All these upper expressions are nondecreasing with w; round half power by \(b^{-1/2}\le b^{-1}\), then evaluate rationally at \(w=13/250\), \(\beta=112/125\). Explicit upper values \(4.48,\ 6.415,\ 47.260,\ 168.968\) yield
\(F'/w^2>2[.6355-4.48(.052)-(6.415+47.260)(.052)^2]-168.968(.052)^2>.0579\).
Independent exact cross-products below. No numerical kernel integration is used in this endcap.


Run the independently checked [exact comparison script](endcap.cjs) with Node.js.
