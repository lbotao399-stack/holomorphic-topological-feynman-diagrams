# Bounded observation derivative: exact reduction and remaining enclosure gap

This is an intermediate proof note, not a certificate of the sign of the physical observation derivative. The source-transversality result in MIXED_EAR_DN_GAUSSIAN_BOUNDED_SOURCE_TRANSVERSALITY.md is independent and exact.

For the physical Gaussian at fixed signed source \(a\), use the original separated native variables \(b,L\), put \(v=b/w,\ \delta=w-1,\ \alpha=(w-1)^2/w\). Write \(K_D=v^4/(v+L)^5\), \(K_P=v^4/(v+L)^4\), and let \(D_s=D_w/\sqrt L,\ P_s=P_w/\sqrt L\). Then \(U_w(v)=\int_0^\infty e^{-\delta^2L}(K_DD_s-K_PP_s)dL\), and the physically normalized value is \(\mathcal A=\int w^{-1}e^{-\alpha b}\mathcal B_w(b)U_w(b/w)db\). Differentiating at **fixed \(b,L\)** gives
\[
\mathcal A'=\int_0^\infty\frac{e^{-\alpha b}}w
\left\{\left[\partial_w\mathcal B_w(b)-\big(w^{-1}+(1-w^{-2})b\big)\mathcal B_w(b)\right]U
+\mathcal B_w(b)\dot U\right\}db.
\]
Here \(\dot U\) differentiates both the explicit \(w\) and \(v=b/w\) in the internal integral, with \(K_D'/K_D=(-4+5v/(v+L))/w\), \(K_P'/K_P=(-4+4v/(v+L))/w\), and the additional radial term \(-2\delta L\). The positive ratio factor \(w^{-1}e^{-\alpha b}\), its derivative, and the shape derivative must all be retained. In particular a negative derivative on a compact shape range does not suffice; beyond that range the radial derivative can contribute with the opposite sign.

For direct Gaussian ear derivatives put \(Q_*=L/(L+d)\), \(H_\pm=e^{-Q_*\mu_\pm^2}/\sqrt{L+d}\), \(h_\pm=\bar h_L(\mu_\pm)/\sqrt L\) with \(\mu_\pm=1-\theta\pm w\theta\). The derivatives are \(H_\pm'=\mp2Q_*\mu_\pm\theta H_\pm\), \(h_\pm'=\pm\theta H_\pm\); also differentiate the minus-ray damping \(e^{-4wL}\) and primitive coefficients \(1\pm w\). These formulas do not change the old measures or the fixed marker. Away from equality their absolute integrability on compact observation intervals follows from the same fixed positive radial damping and explicit Gaussian angle weights as the certified value checker; the extra powers of \(L,b\) in ordinary derivatives are integrable. This gives a valid starting point for a verified local derivative comparison, not just a difference quotient at equality.

For a finer outer-shape tail, if \(b\ge14\), active folded shape lies between
\[
\frac{4}{5\sqrt\pi}b^{-3/2}(1-15/(16b))
\quad\hbox{and}\quad
\frac{4}{5\sqrt\pi}b^{-3/2}+\frac{3}{16\sqrt\pi}b^{-7/2},
\]
from the Beta endpoint tangent and the other fair active endpoint. The mixed unpinned rate scalar is \(\le .56 b^{-2}+1.17 b^{-5/2}\) from the exact small-rate CDF. Thus the full shape is bracketed by active minus that scalar and active plus half that scalar; the shape derivative in modulus is bounded by \(.61/w\) times that scalar, using \(\sup_{z\ge0}|z\Phi'(z)|=e^{-1/2}<.61\) (critical points \(1/2,3\)). The compact correlated covariance expansion for \(\partial_w\mathcal B_w\) can use the same exact auxiliary pin mass bins as the value proof, with the bounded scalar \(T\)-integrand \(s e^{-s}\) instead of \(1-e^{-s}\); signed discarded phase tails need independent allowances.

Initial boxed trials using only the elementary B>14 tail enclosure are inconclusive for the **total** derivative near the suspected bounded root. The specific obstruction is the broad positive derivative tail envelope, not the known logarithmic cusp. No approximate w location, candidate derivative sign, or smaller-width bracket from these trials is certified here. Source transversality, finite exceptional-source set, and odd count of simple roots outside those exceptions remain the strongest verified local geometry.
