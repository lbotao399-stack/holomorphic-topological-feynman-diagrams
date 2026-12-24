# Quantitative separation of the two split stars on the real angular cut

For the original split cube let \(a,b\ne0\) be complex, \(T=a+b+ab\in(-1,0)\) real, and
\[
U=ab\,xy+a\,xz+b\,yz,\qquad V=U(1-x,1-y,1-z).
\]
Write \(m=\min(|a|,|b|,|ab|)\), \(M=|a|+|b|+|ab|\), and \(\tau=|T|\). The strict no-double-interior-zero result has the following effective form, including arbitrarily near the real-rate locus. For \(0<\delta\le1/2\) and every \(x,y,z\in[\delta,1-\delta]\),
\[
 \max(|U|,|V|)\ \ge\ \frac{m\,\tau^2\,\delta^4}{12M^2}.
\]
This controls the original real split integrand on trimmed charts. It does not control double zeros on the split boundary, and it is not a contour continuation or a statement about integrated monodromy.

## Complex rank-two estimate

Set \(C=(b,a,ab)\), \(A_i=1/z_i\), \(B_i=1/(1-z_i)\) for \(z=(x,y,z)\), and \(\varepsilon=\max(|U|,|V|)\). Since \(U=(xyz)\,C\cdot A\) and \(V=((1-x)(1-y)(1-z))\,C\cdot B\), both \(|C\cdot A|\) and \(|C\cdot B|\) are at most \(\varepsilon/\delta^3\). Regard \(C\) as a real \(2\times3\) matrix with complex entries written as real and imaginary rows. If its smaller singular value is \(\sigma>0\), the [whole-cut positive cone theorem](ht-contact-H2-wheel-angular-cut-forces-interior-split-star-zeros-2026-12-21.md) supplies a positive unit generator \(p\) of its kernel. Write \(A=\alpha p+e_A\), \(B=\beta p+e_B\) by orthogonal projection; both errors have Euclidean norm at most \(\varepsilon/(\sigma\delta^3)\). In the following, \(\lambda=\alpha/\beta>0\) is a \(p_i B_i\)-weighted mean of \(A_i/B_i=(1-z_i)/z_i\), so \(1+\lambda\le1/\delta\). Since \(A_i=1+A_i/B_i\) and \(B_i\ge1\),
\[
 |A_i-(1+\lambda)|
 =\left|\frac{e_{A,i}-\lambda e_{B,i}}{B_i}\right|
 \le \frac{\varepsilon}{\sigma\delta^4}.
\]
Sum over \(C_i\) and use \(\sum C_i=T\), \(1+\lambda\ge1\). This yields
\[
 \varepsilon\ \ge\ \frac{\tau\,\sigma\,\delta^4}{\sigma\delta+M}.
\]
This estimate alone degenerates at the real-rate locus; the next step covers it.

## Projection near rank one and combination

Let \(\sigma_1\) be the larger singular value. Because \(T\) is real, the column determinants obey
\[
 \tau|\Im C_i|=|\det(C_i,T)|
 \le\sqrt2\left(\sum_{j<k}\det(C_j,C_k)^2\right)^{1/2}
 =\sqrt2\,\sigma_1\sigma\le2M\sigma .
\]
The identity is real Cauchy–Binet for the \(2\times3\) coefficient matrix. If \(\sigma\le m\tau/(8M)\), including \(\sigma=0\), then \(|\Im C_i|\le m/4\) and \(|\Re C_i|\ge m/2\). Consequently \(\Re(ab)=\Re(a)\Re(b)-\Im(a)\Im(b)\) has the sign of \(\Re(a)\Re(b)\). Since the sum is \(T<0\), there is exactly one positive projected weight \(\gamma\) and two negatives of magnitudes \(\alpha_0,\beta_0>0\), with \(\alpha_0+\beta_0-\gamma=\tau\).

Relabel the split variables to put the positive reciprocal contribution on \(1/x\). Let \(A_0=\alpha_0/y+\beta_0/z\) and \(B_0=\alpha_0/(1-y)+\beta_0/(1-z)\). The harmonic function \(h(s,t)=st/(s+t)\) on the positive quadrant is \(1\)-Lipschitz in each input. Also
\[
 h(A_0,B_0)=\min_{0\le u\le1}\big(u^2A_0+(1-u)^2B_0\big)\ge\alpha_0+\beta_0;
 \qquad h(\gamma/x,\gamma/(1-x))=\gamma .
\]
The lower bound follows term by term, since \(u^2/y+(1-u)^2/(1-y)\ge1\). The two input differences have magnitudes at most \(\varepsilon/\delta^3\) by the real projections of the physical stars. Hence \(\varepsilon\ge\tau\delta^3/2\) in this near-real branch.

In the other branch \(\sigma\ge m\tau/(8M)\) and \(\sigma_1\le M\), so the rank-two estimate has denominator at most \(M(1+\delta)\le3M/2\). This proves the stated uniform lower bound there as well. In the near-real branch, it is weaker than the previous bound because \(m\tau\le M^2\) and \(\delta\le1/2\). No inequality uses numerical phase sampling.

Run `python ht-contact-H2-wheel-quantitative-trimmed-split-separation-on-angular-cut-2026-12-21-replay.py`. The independent replay checks the determinant/Cauchy–Binet and harmonic-minimizer identities, and stress-tests the final inequality over 50,760 exact rational cut-rate and trimmed-split fixtures. The fixtures use rational lower and upper proxies for \(m\) and \(M\), respectively, so the sample comparisons involve only exact rationals. The proof above, not the fixtures, is uniform.

## Quantitative local split charts

There is also a uniform sublevel estimate, useful when applying the separation to local integrals. In the original trimmed cube set \(Q=(xy,xz,yz)\), so \(U=(ab,a,b)\cdot Q\). The map \(Q\) is injective on the positive octant by the same square-root inverse used in the cone proof. Its Jacobian factors as
\[
 DQ=\operatorname{diag}(xy,xz,yz)
 \begin{pmatrix}1&1&0\\1&0&1\\0&1&1\end{pmatrix}
 \operatorname{diag}(1/x,1/y,1/z).
\]
The middle singular values are \(2,1,1\) and \(|\det DQ|=2xyz\). Thus \(DQ\) has least singular value at least \(\delta^2/(1-\delta)\). For complex rank two, \(DU\) has least nonzero singular value at least \(\sigma\delta^2/(1-\delta)\), uniformly over the trimmed cube. Irrespective of rank, since \(|\Re\sum C_i|=\tau\), \(\|\nabla\Re U\|\ge\tau\delta^2/(\sqrt3(1-\delta))\).

More explicitly, let \(\mathcal S_\epsilon=\{(x,y,z)\in[\delta,1-\delta]^3:|U|\le\epsilon\}\). The real bound holds even near rank one:
\[
 \operatorname{vol}(\mathcal S_\epsilon)\le
 \min\left(\frac{3\epsilon}{\tau\delta^3},
 \frac{18(1-\delta)\epsilon}{\tau\delta^2}\right).
\]
For the first inequality, some real coefficient of \(U=(ab,a,b)\cdot Q\) has modulus at least \(\tau/3\). On the enclosing \(Q\) unit cube its real strip has volume at most \(6\epsilon/\tau\). Pull back with inverse Jacobian at most \(1/(2\delta^3)\). For the second, at every point one of the three original coordinate derivatives of \(\Re U\) has modulus at least \(\tau\delta^2/(3(1-\delta))\). On each of the three regions where a designated derivative is this large, integrate along that coordinate: its derivative is independent of that coordinate and the real strip cuts an interval of length at most twice \(\epsilon\) divided by the lower bound. Sum the three strips.

If the complex rank is two there is the additional sharper-for-small-\(\epsilon\) estimate
\[
 \operatorname{vol}(\mathcal S_\epsilon)\le
 \frac{\pi\sqrt3\,\epsilon^2}{2\delta^3\sigma_1\sigma}.
\]
Indeed, after an orthogonal decomposition of the enclosing \(Q\) unit cube into the kernel line and its orthogonal plane, the admissible plane section lies over an ellipse of area \(\pi\epsilon^2/(\sigma_1\sigma)\). Each line fibre through the cube has length at most its diameter \(\sqrt3\). The same inverse Jacobian applies. The reflected star has identical bounds. These estimates do not construct a contour through the split boundary; they quantify why the two original singular chart families can be treated separately on the interior.
