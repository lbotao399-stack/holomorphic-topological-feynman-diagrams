# Separated physical finite-ratio kernel and exact ear sign boundary for \(0<w\le1\)

This extends MIXED_EAR_DN_EQUAL_RATIO_SEPARATED_TWO_VARIABLE_KERNEL.md without specializing the observation ratio. It concerns the same original two actual equal-chord compensated DN physical labels in their common orientation and finite tanh scale \(\Delta=B/x>0\). It is not a sign certificate at a new ratio.

For \(w>0\) put \(\delta=w-1\), \(b=wt(1-R)\), \(L=tR\), so \(t=L+b/w\), \(R=L/(L+b/w)\). Define \(\mathcal B_w(b)=e^{-2b}[E_E\cosh(2bc)-E_P\{\Phi(wb/z)\cosh(2bc)\}]\). The finite correlated shape transforms are exactly those in MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md with scalar argument \(wb\) in the inner Wick transform, not \(b\) or \(w^2b\). Let \(\bar H_L,\bar h_L\) denote the same Gaussian convolution using \(\sqrt{\theta(1-\theta)/L}Y\), \(\mu_\pm=1-\theta\pm w\theta,\ F_\theta=1+a(1/2-\theta)\). Set
\[
\begin{split}
D_w(L)&=\frac12\int_0^1F_\theta^4[\bar H_L(\mu_+)+e^{-4wL}\bar H_L(\mu_-)]d\theta,\\
P_w(L)&=a\int_0^1F_\theta^3[(1-w)\bar h_L(\mu_+)+(1+w)e^{-4wL}\bar h_L(\mu_-)]d\theta .
\end{split}
\]
Then the entire physical oriented density is
\[
 xF_{\rm DN}(w)=\frac{5}{96\sqrt\pi}
 \int_0^\infty\!\!\int_0^\infty
 \frac{b^4}{\sqrt L(b+wL)^5}\,\mathcal B_w(b)
 e^{-\delta^2(L+b/w)}
 [D_w(L)-(L+b/w)P_w(L)]\,dL\,db .
\]
Indeed \(dt\,dR=db\,dL/(wt)\); \(t^{-1/2}R^{-1/2}(1-R)^4\) then gives \(b^4/[\sqrt L(b+wL)^5]\) exactly. The scalar passive phase factor \(e^{2b}\) has been extracted in \(\mathcal B_w\), while the ear phase gives the retained \(e^{-4wL}\) for its minus branch. At \(w=1\) the formula agrees exactly with the earlier equality master. For \(w\ne1\), the displayed damping is strictly exponential in \(b,L\), so omitted radial sectors admit elementary absolute bounds even without the equality-only sharp tail.

For \(0<w\le1,\ a>0\), both \(D_w(L)\) and \(P_w(L)\) are strictly positive. The plus primitive is manifestly nonnegative. For the minus primitive pair \(\theta\le1/2\) with \(1-\theta\): its first mean \(1-(1+w)\theta\) is nonnegative and at least the absolute value of the reflected mean whenever the latter is negative, since the paired means sum to \(1-w\ge0\). They have the same Gaussian variance, the smoothed primitive is odd and strictly increasing, and \(F_\theta^3>F_{1-\theta}^3\) on the interior half-domain. This gives a strictly positive paired primitive integral. Consequently at each \(L\) the exact ear changes sign at most once in b: it has a unique positive crossing iff \(w[D_w(L)/P_w(L)-L]>0\), and is otherwise strictly negative for \(b>0\). This statement does not force the exact scalar shape's sign or the sign of the amplitude.

One may subtract the known exact cusp \(C(a,\Delta)w\) **under the same physical \(b,L\) integral** if a future enclosure needs to resolve a small tuned sign without narrowing the source bracket extremely. With \(k=4E\sqrt X/\sqrt\pi=(4/\sqrt\pi)(256/525)\), the subtracted pin integrand, relative to the same radial measure and the same external prefactor \(5/(96\sqrt\pi)\), is
\[
 k\sqrt{wb}\,e^{-(L+b/w)}
 \int_0^1\left[F_\theta^4\bar H_L(1-\theta)
  -2a(L+b/w)F_\theta^3\bar h_L(1-\theta)\right]d\theta .
\]
This is precisely the leading pin loss \(k w\sqrt{t(1-R)}\) times the pin marker and uncanceled original radial Gamma exponential, written in the finite-observation variables. Thus seeking the sign of the tuned finite response is equivalent to bounding the difference of two exact integrands; it is not a numerical fit to a local Taylor coefficient.
