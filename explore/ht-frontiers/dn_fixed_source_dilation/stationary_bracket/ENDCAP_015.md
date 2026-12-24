# Improved analytic left endcap from exact phase regrouping

For unchanged fixed reflected Gaussian a=-1, \(H=e^{-p^2}\), \(\mathcal A=(96\sqrt\pi/5)xF_H\), put \(F_{\rm obs}=w^2\mathcal A\). Then \(F_{\rm obs}'/w^2>.111\) on \(0<w\le3/200=.015\); all left stationary points lie in \((.015,.9)\) using the previous .9 shoulder. This improves the small-width excluded width by 375. No middle-chart count.

Use the same scaling \(b=wz\), pin structure and angular ear as [ENDCAP_SMALL.md](ENDCAP_SMALL.md) and its second derivative in [ENDCAP_CONVEX.md](ENDCAP_CONVEX.md). The passive exact exponent combines with the Poisson damping:
\[
 \mathcal A=\int_0^\infty M(w,z)U_w(z)\,dz,\quad
 M=e^{-(1+w^2)z}S,\quad
 S=\sum_{j\ge0}(2wz)^{2j}R_j(w^2z)/(2j)! .
\]
Every term of \(S\) is nonnegative and nondecreasing in positive w (pin score nonnegative). For \(w\le.1\), the original actual small-width reflected-angle comparison in published certificates/ht-dn-minus-one-full-positive-width-root/BELOW_EQUALITY.md gives the physical primitive contribution to U positive and D positive, hence \(U_w>0\). The two angular rays of the actual active ear have weight \(e^{-(1+w^2)L}e^{\pm2wL}\) after including common damping. In \(D\) the mean parameters are \(1-\theta\pm w\theta\); in the signed primitive the coefficients are \(1\mp w\) with those same means. Thus under \(w\mapsto-w\) the two rays swap exactly in both pieces, leaving U even. Differentiating at zero is justified by exponential damping and the integrable angular \(d^{-1/2}\) bounds (one may use them in a signed neighborhood \(|w|\le.1\)); hence \(U'_0=0\). Prior actual ear bounds \(|U_w|\le1.5+3z\), \(|U_w''|\le96+210z\) hold on the positive interval, so \(|U'_w|\le w(96+210z)\), \(|U_w-U_0|\le w^2(96+210z)/2\).

As in the prior pin proof, \(0\le\eta\sqrt z-R_0(w^2z)/w\le4wz\), with \(\eta<1.2\). In the value lower bound retain only mode zero, since U is positive. Compare its integral to \(c_L=\int e^{-z}\eta\sqrt z U_0\,dz>.6355\), splitting the three separate differences into pin, passive exponent and ear. Use \(1-e^{-w^2z}\le w^2z\) and \(\eta\sqrt z\le.6(1+z)\). Moment bounds with the exact \(e^{-z}\) give respectively \(30w,\ 17.1 w^2,\ 246.6 w^2\), hence \(\mathcal A/w>.6355-30w-263.7w^2\).

For the derivative, \(M'\ge -2wz M\) and \(U>0\). It follows that
\[
 F_{\rm obs}'/w^2=2\mathcal A/w+\mathcal A'
 \ge 2\mathcal A/w-w^2\int (M/w)(96+213z+6z^2)\,dz .
\]
Positive higher source terms satisfy \(\sum_{n\ge2}\lambda^n/n!\le\lambda^2e^\lambda/2\) and \(R_j\le1\). Retaining the pin sqrt cap for mode zero yields \(M/w\le e^{-(1-2w)z}[.6(1+z)+2wz^2]\). At w≤.015 use β≥.97 and monotonicity in w of the nonnegative majorant. The integrated bound is strictly \(<624\), direct rational check of
\[
 57.6/\beta+185.4/\beta^2+2!(131.4+192w)/\beta^3
 +3!(3.6+426w)/\beta^4+4!(12w)/\beta^5
\]
at β=.97, w=.015. Thus the derivative lower exceeds \(2(.6355-30(.015)-263.7(.015)^2)-624(.015)^2=.111935>.111\). Every cutoff is for the same single physical source; no numerical kernel execution or GitHub write.
