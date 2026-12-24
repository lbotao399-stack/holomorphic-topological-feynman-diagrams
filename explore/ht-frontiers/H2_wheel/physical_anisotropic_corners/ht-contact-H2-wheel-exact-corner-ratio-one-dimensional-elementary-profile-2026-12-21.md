# Exact one-dimensional profile of the outgoing corner cutoff

At b=1 in the actual physical wheel, each of the four critical beta terms admits an explicitly elementary one-dimensional distribution in the scalar \(s=Y+Z\). This applies to every \(a>0\) with the physical angular coefficients; no strong-ray limit is needed. Let \(J=j+k\) and let \(p_m\) be the coefficient of \(t^{2m}\) in \((1+t)^j(1-t)^k\). Put \(A(s)=1+s/4\). The exact pushed-forward density for \(Y^jZ^k/(Y+Z+YZ)^{11/2}\,dY\,dZ\) is
\[
 b_{jk}(s)=2^{-J}s^{J-9/2}\sum_{m=0}^{\lfloor J/2\rfloor}p_m A(s)^{m-5}
                  \sum_{v=0}^{4-m}\binom{4-m}{v}
                        \frac{(s/4)^v}{2m+2v+1}.
\]
Indeed \(Y=s(1+t)/2,Z=s(1-t)/2\) gives Jacobian \(s/2\), the denominator \(s^{11/2}A(s)^{11/2}(1-\kappa^2t^2)^{11/2}\) with \(\kappa^2=(s/4)/A(s)\), and only even powers of \(t\) contribute. The map \(u=t/\sqrt{1-\kappa^2t^2}\) turns the even term into \(u^{2m}(1+\kappa^2u^2)^{4-m}\); \(J\le7\) for all physical critical terms. Its endpoints are \(\pm\sqrt{A(s)}\). Integrating this polynomial gives the displayed density, positive because it is exactly the push-forward of a positive measure.

Under \(r=\sqrt s\), \(b_{jk}(s)ds\) is an even rational function of \(r\), with poles only at \(\pm2i\), and finite total mass. Its primitive consists of an odd rational function and a rational multiple of \(\arctan(r/2)\). Thus every sharp cut \(s>R\) has a completely elementary mass, directly computable at any positive \(R\); smooth \(\chi\) can either be integrated against \(b_{jk}\) or combined with the elementary sharp tails by the identity \(\chi(s/R)=\int_1^2 1_{\{s>tR\}}\chi'(t)dt\).

For the diagonal post-reduction cutoff, the response is therefore \(I_\mathrm{face}\) plus the explicit physical signed sum of four such measures, tested against \(\chi(asX/\tau)\) and averaged over \(\rho(X)\). This gives exact evaluation of the cutoff dependence equivalent to the original two-dimensional scaled-beta formula and a cheap directed evaluation at sharp comparison cuts. It does not make \(I_\mathrm{face}\) elementary at all finite outer shapes, or say anything about pre-ear regulators.

An independent cold replay from the source (or exact reduced beta moments for the elementary profile) reproduced all the exact assertions.
