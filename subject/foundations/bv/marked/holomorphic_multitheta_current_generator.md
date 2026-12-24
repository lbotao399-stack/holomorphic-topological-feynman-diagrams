# Dirichlet circuit-current generating function for the exact mixed multi-theta contact

This is a compact reorganization of the exact arbitrary-placement calculation, not a new physical Ward identity. Take an even number \(m\) of two-edge side paths; for odd \(m\) the contact is zero. Write \(\lambda_0,\lambda_i\) for the holomorphic test exponential coefficients at the central and side sites. Draw one conductance vector \(h=(h_0,h_1,\ldots,h_m)\) with law \(\mathrm{Dirichlet}(3/2,1/2,\ldots,1/2)\) and independent uniform \(\alpha_i\in[0,1]\). Define the common source \(L=\lambda_0+\sum_i\alpha_i\lambda_i\) and oriented scalar branch currents
\[
I_0=-h_0 L,\qquad
I_{i,1}=-(1-\alpha_i)\lambda_i-h_iL,\qquad
I_{i,2}=\alpha_i\lambda_i-h_iL.
\]
With \(C_{\mathrm{bare}}=-2i^{m+1}\pi^{2m+3/2}/(m+1)\) in the convention of [the exact-contact note](holomorphic_multitheta_arbitrary_placement_exact.md), the signed contact with holomorphic derivatives \(\mathbf k\) acts on the formal exponential test by
\[
C_{\mathrm{bare}}\Big(\prod_i\lambda_i\Big)
\mathbb E\!\left[I_0^{k_0}\prod_i I_{i,1}^{k_{i,1}} I_{i,2}^{k_{i,2}}\right].
\]
The exponential may be interpreted purely as a generating device for its single homogeneous Taylor jet that can pair with the specified derivatives. The rules \(I_{i,1}-I_{i,2}=-\lambda_i\) and \(I_0+\sum_i I_{i,2}=-\lambda_0\) are literal conservation identities before averaging, and give the coordinate chain-rule checks on edge decorations. Averaging the independent \(\alpha_i\) after introducing translation markers \(\eta_e\) yields, with \(\omega_i=\eta_{i,1}+\eta_{i,2}-\eta_0\) and \(H=\sum_i h_i\omega_i\), the generating expression
\[
C_{\mathrm{bare}}\prod_i\lambda_i\;
\mathbb E_h\left[
e^{-\eta_0\lambda_0-\sum_i\eta_{i,1}\lambda_i-H\lambda_0}
\prod_i\frac{e^{\lambda_i(\omega_i-H)}-1}{\lambda_i(\omega_i-H)}
\right],
\]
where the removable zero arguments are interpreted by the Taylor expansion. Differentiate in the markers at zero (equivalently, take their exponential-generating coefficient) to recover each ordered edge derivative.

To derive the expression, introduce the formal edge-translation markers using \(e^{\eta_e\partial_{z_e}}\). Pure vertex translations satisfy the simple chain rules of the companion proof, or equivalently solve the differential constraints in the markers on an exponential test. They turn off \(\eta_0,\eta_{i,1}\) at the cost of the explicit prefactor \(e^{-\eta_0\lambda_0-\sum_i\eta_{i,1}\lambda_i}\), leaving only the loop shifts \(\omega_i\) on the second edges. This does not require treating holomorphic translations at fixed conjugate coordinates as real changes of coordinates: the identities are formal consequences of integration by parts and hold coefficientwise.

In the side-first Schwinger evaluation of the selected central mark, conditional on \(x\), put \(z_{y_i}=\alpha_i z_x+\xi_i\). The shifted second edge contributes a real-Gaussian-independent source \(-p_i\omega_i\bar z_x+t_i\omega_i\bar\xi_i\), since \(t_i(1-\alpha_i)=p_i\). The alternating factor contributes \(-u_x\bar\xi_i\); the Gaussian exponential on that side supplies \(\lambda_i \xi_i+\alpha_i\lambda_i z_x\). The residual \(\bar\xi_i\)-pairing yields the bare variance factor times \(\lambda_i\) and the exponential \(e^{\alpha_i\lambda_i\omega_i}\), using \(2S_it_i=\alpha_i\) in rescaled units. The central complex Gaussian gives \(e^{-HL}\), because its rescaled variance pairing is \(2V_x=(1+\sum_i p_i)^{-1}\) and \(h_i=p_i/(1+\sum_j p_j)\). The real Gaussian and scalar determinant measure are unchanged relative to the bare graph. The conductance measure becomes the stated Dirichlet law by \(h_0=1/(1+\sum_i p_i)\), while the side auxiliary fractions remain independent uniform variables. The remaining normalization is exactly \(C_{\mathrm{bare}}\) from the central beta integral. This gives the formula coefficientwise, with domination already established in the exact placement proof.

Every normalized coefficient is therefore a rational expectation of a fixed polynomial in a Dirichlet vector with half-integer parameters and independent uniform fractions. In particular this family does not generate new zeta values after dividing out \(i^{m+1}\pi^{2m+3/2}\); that conclusion is specific to this family and signed local observable. The replay evaluates the three-line current formula by exact Dirichlet/uniform moments and compares with the previously derived factorial jet sums on 66 random labeled configurations.
