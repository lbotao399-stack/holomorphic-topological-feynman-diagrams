# Equality amplitude as a separated two-variable kernel

The original compensated DN equality response (same orientation and normalization) admits the following separable integration architecture without added cutoffs. This is not an uncut sign result. Let \(\mathcal B_1(b)\) be the exact physical shape factor from the equality-tail note. Define strictly positive ear functions for \(L>0\)
\[
\begin{split}
D(L)&=\int_0^{1/2}(1+6u^2+u^4)
    [\bar H_L(1)+e^{-4L}\bar H_L(1-2\theta)]\,d\theta,\\
P(L)&=2a e^{-4L}\int_0^{1/2}(6u+2u^3)\bar h_L(1-2\theta)\,d\theta,
\qquad u=a(1/2-\theta).
\end{split}
\]
Here \(0<a<2\) and \(\bar H_L,\bar h_L\) use the same symmetric Gaussian displacement \(\sqrt{\theta(1-\theta)/L}Y\) as the compact equality proofs. These definitions retain the actual derivative and primitive, not just an angular majorant. The exact paired ear at fixed \(t,R\) is \(D(tR)-tP(tR)\).

Define \(b=t(1-R)\), \(L=tR\), so \(t=b+L,\ R=L/(b+L)\). The equality amplitude is
\[
xF_{\rm DN}(1)=\frac8{189\sqrt\pi}\frac{315}{256}
 \int_0^\infty\!\!\int_0^\infty
 \mathcal B_1(b)\,
 \frac{b^4}{\sqrt L\,(b+L)^5}\,[D(L)-(b+L)P(L)]\,dL\,db.
\]
Indeed the Gaussian radial measure, after extracting the shape and ear exponentials at equality, is \(t^{-1/2}R^{-1/2}(1-R)^4dt\,dR/\sqrt\pi\) times \(315/256\). The Jacobian is \(1/(b+L)\); cancellation of the two radial square roots gives the displayed kernel. The exact \(e^{-4L}\) is already in the ear definition. Absolute convergence follows from the already proved equality domination, so either integration order is legitimate.

For each fixed \(L>0\), the exact ear changes sign only at \(t=D(L)/P(L)\); in physical coordinates \(b>0\), this is the line section \(b=D(L)/P(L)-L\), if that section is positive. If the section is nonpositive the ear is strictly negative at every \(b>0\) on that slice. This is an exact statement about the ear; the fully physical signed integrand also contains \(\mathcal B_1(b)\), whose positivity is only certified on specified intervals and in its exact far-tail asymptotic. For future directed computations one can tabulate only the scalar correlated shape \(\mathcal B_1(b)\) and the two independent scalar ear functions \(D(L),P(L)\), instead of resolving \((t,R,\theta,Y)\) and old conductances jointly. Splitting at the exact ear zero on each slice avoids losing the local derivative/primitive cancellation before integration. The proved signed far-radial subtraction remains required for the complement of a finite domain.


For selecting sign-adapted integration domains the threshold has exact endpoint limits:
\[
\lim_{L\downarrow0}\frac{D(L)}{P(L)}
 =\frac{1+3a^2/4+3a^4/128}{3a^2/2+3a^4/32},
\quad
\lim_{L\to\infty}e^{-4L}\frac{D(L)}{P(L)}
 =\frac{H(1)\int_0^{1/2}(1+6u^2+u^4)d\theta}
 {2a\int_0^{1/2}(6u+2u^3)h(1-2\theta)d\theta}>0.
\]
For small \(L\), after division by \(\sqrt L\), the Gaussian derivative kernel tends to \(2\Delta/[\sqrt\pi\sqrt{\theta(1-\theta)}]\) at either fixed mean. The odd primitive after the same division tends to \(2\Delta p/[\sqrt\pi\sqrt{\theta(1-\theta)}]\) at mean \(p=1-2\theta\); this follows by integrating the derivative in its mean from 0 to p. Both limits have the integrable majorant \(C[\theta(1-\theta)]^{-1/2}\) from the Gaussian convolution and the finite derivative mass \(2\Delta\). Substitute \(v=1-2\theta\) and use the elementary arcsine moments \(1,1/2,3/8\) for \(1,v^2,v^4\) to obtain the first limit. At large \(L\) the displacement vanishes pointwise and the uniform marker bounds give the second. These do not assert monotonicity of the threshold between its endpoints.
