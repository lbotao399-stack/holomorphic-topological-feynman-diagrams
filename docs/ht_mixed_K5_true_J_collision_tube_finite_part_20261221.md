# Finite δ⁵ coefficient after the true elliptic collision logarithm

This is a full equal-disk collision tube result for canonical mixed \(K_5\). It does not infer a new complete-period bound.

### Uniform first finite part of the actual elliptic factor

Let \(b=1-n\), \(\lambda=(1-m)/b\). For physical triangles \(0\le \lambda\le1\), since \(2h_{yu}\le L\) implies \(m\ge n\). For \(x=bv^2/(1-v^2)\), define
\[
 f_\lambda(x)=1-\frac{\sqrt{1+\lambda x}}{1+x},
 \quad c_\lambda=1-\lambda/2,\quad
 g_\lambda(x)=f_\lambda(x)-c_\lambda f_0(x)
             =\frac{1+\lambda x/2-\sqrt{1+\lambda x}}{1+x}.
\]
Changing variables gives
\[
 \frac{1-J(1-\lambda b,1-b)}b
 =c_\lambda\left(\frac{\operatorname{atanh}\sqrt{1-b}}{(1-b)^{3/2}}
                   -\frac1{1-b}\right)
  +\frac12\int_0^\infty
             \frac{g_\lambda(x)}{\sqrt{x}(x+b)^{3/2}}\,dx .
\]
The first term uses the exact \(\lambda=0\) evaluation. The other integrand is positive and bounded by \(g_\lambda(x)/x^2\). The square-root Taylor remainder gives \(g_\lambda(x)\le x^2/[8(1+x)]\); hence replacing \((1+b/x)^{-3/2}\) by one costs \(O(b(1+\log(1/b)))\) uniformly in \(\lambda\), by splitting \(x\) at \(b\) and \(1\) and using \(|1-(1+b/x)^{-3/2}|\le \min(1,3b/(2x))\). The exact elementary first term has the same error after expanding its logarithm and rational coefficient. Therefore
\[
 1-J=b\left[\frac{c_\lambda}{2}\log(1/b)+F(\lambda)\right]
       +O\big(b^2(1+\log(1/b))\big),
\quad
 F(\lambda)=c_\lambda(\log2-1)+\frac12\int_0^\infty\frac{g_\lambda(x)}{x^2}\,dx .
\]
The function is Lipschitz uniformly on \([0,1]\): bound its differentiated integral by
\(\min(x^2/4,x/2)/(x^2(1+x))\), which is integrable. Keeping \(g_\lambda/x^2\) positive also avoids cancellation at small \(\lambda\). Substituting \(q=\sqrt{1+\lambda x}\) gives the equivalent elementary rational integral
\[
 F(\lambda)=c_\lambda(\log2-1)
    +\frac{\lambda^2}{2}\int_1^\infty
       \frac{q}{(q+1)^2(q^2+\lambda-1)}\,dq
\]
for \(\lambda>0\), completed continuously at zero. In particular
\(F(0)=\log2-1\) and \(F(1)=\log2-3/4\). The latter case is the repeated \(x=y\) symmetry, \(m=n\), and the former the repeated \(y=u\) symmetry \(m=1\).

### Scaling the genuine four-real-dimensional collision tube

Put \(y=\exp_x(\delta A)\), \(u=\exp_x(\delta B)\) with \(|A|,|B|\le1\) in the tangent plane. Define
\[
 T=|A|+|B|,\qquad w=|A-B|,\qquad E=T+w .
\]
Uniformly, \(h_{xy}+h_{xu}=\delta T\) exactly,
\(h_{yu}=\delta w(1+O(\delta^2))\), and the product area has Jacobian
\(\delta^4(1+O(\delta^2))\). In normal hyperbolic polar coordinates this follows from the exact metric \(dr^2+\sinh^2r\,d\theta^2\): distances are bounded below by the Euclidean tangent-plane metric, and the straight segment inside the disk gives the upper. The area factor is \(\sinh r/r=1+O(\delta^2)\). Also
\(b=L+O(L^2)\) and \(\lambda=2h_{yu}/L+O(L)\) uniformly away from the zero denominator, with continuous extension for the resulting products. Since \(F\) is Lipschitz and \(T\le E\), the expansion integrates to
\[
 \int_{\substack{h_{xy}\le\delta\\h_{xu}\le\delta}}(1-J)\,dA_y dA_u
 =\frac{2\pi^2}{3}\delta^5\log(1/\delta)
   + C_{\mathrm{disk}}\delta^5
   +O(\delta^6(1+\log(1/\delta))) .
\]
The center \(x\) is arbitrary. The finite coefficient is exactly
\[
 C_{\mathrm{disk}}=\int_{|A|,|B|\le1}
 \left[E F(2w/E)-\frac{T}{2}\log E\right]\,d^2A\,d^2B .
\]
At \(A=B=0\) interpret the integrand as its continuous zero limit. The errors above remain uniform there because factors \(L\) multiply every shape direction and \(L^2|\log L|\) is bounded by the corresponding \(\delta^2(1+|\log\delta|)\).

### Exact two-dimensional finite coefficient

Split into the two exchange-symmetric regions according to which Euclidean tangent radius is greater. Write the greater radius \(r\), the other radius \(r\sigma\), \(0\le\sigma\le1\), and the relative angle \(\theta\in[0,2\pi]\). Define \(d=\sqrt{1+\sigma^2-2\sigma\cos\theta}\), \(e=1+\sigma+d\); then the radius-independent \(\lambda=2d/e\). The absolute angle and the exchange give factor \(4\pi\), and the measure apart from it is \(r^3\sigma\,dr\,d\sigma\,d\theta\). The remaining common radial integrals are \(\int_0^1r^4dr=1/5\) and \(\int_0^1r^4\log r\,dr=-1/25\). Hence
\[
 C_{\mathrm{disk}}
 =4\pi\int_0^1\sigma\,d\sigma\int_0^{2\pi}
 \left[
 \frac e5F(2d/e)-\frac{1+\sigma}{10}\log e+\frac{1+\sigma}{50}
 \right]d\theta .
\]
This compact exact formula has \(2\le e\le4\), \(0\le2d/e\le1\), and no singular corners. It supplies the actual unweighted collision tube finite coefficient; no arithmetic evaluation of it is asserted. For the full centered physical tube the same two leading coefficients multiply by \(128\sqrt\pi I_0\), with the diagonal profile mass \(I_0\) from the prior proof: the original weight differs from its diagonal profile relatively by \(O(\delta)\) uniformly in the center, which first affects the integrated defect at order \(\delta^6(1+\log(1/\delta))\).

