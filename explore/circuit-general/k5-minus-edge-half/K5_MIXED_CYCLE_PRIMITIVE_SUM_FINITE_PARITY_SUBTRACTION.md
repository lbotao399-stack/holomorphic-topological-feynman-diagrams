# Jointly convergent parity subtraction for the mixed K5 primitive sum

Use the primitive sum and the positive quartic angle transformation of K5_MIXED_CYCLE_PRIMITIVE_SUM_RADIAL_STRUCTURE.md. For each fixed anchor \(\alpha=0,1\), write the contribution from its perimeter \(1/(s+r)\) as \(E_\alpha-O_\alpha\), where E is the even numerator \(s/(s^2-r^2)\) and O the odd numerator \(r/(s^2-r^2)\), including their corresponding positive angular and outer integration measures. This formal difference is integrable but E and O separately are not. The following common local subtraction makes them separately absolutely integrable, and the odd residual is evaluated in closed form.

## Elementary odd fiber and radial products

For one chosen anchor, let a and b be the distances of the two moving sites \(x=y_2,z=y_4\) to that anchor, and u,v their polar cosines towards the other fixed anchor. Set \(s=a+b\), \(D(a,u)=1+a^2-2au\), and similarly for b. The two transverse radii are \(a\sqrt{1-u^2}\), \(b\sqrt{1-v^2}\). If \(m=(A^2+B^2)/2\) in the relative-angle quartic notation, then
\[
 s^2-m=2ab(1+uv),\qquad
 \sqrt{(s^2-A^2)(s^2-B^2)}=2ab|u+v|.
\]
Hence the exact odd angular primitive is \(\pi ab\,K(u,v)\), where \(K(u,v)=1+uv-|u+v|\). Changing both outer variable pairs to these polar variables, the odd density (with \(da\,db\,du\,dv\)) is
\[
 O_\alpha=4\sqrt\pi\,K(u,v) A(a,u) B_\alpha(b,v),\qquad
 A(a,u)=\frac a{D(a,u)},\quad
 B_0(b,v)=\frac b{D(b,v)^2},\quad
 B_1(b,v)=\frac1{bD(b,v)}.
\]
The weaker anchor is index 0 and the strong anchor of doubled power four for z is index 1. A has a logarithmic radial divergence as \(a\to\infty\) for both anchors, in addition to the strong-anchor logarithm at \(b\to0\) for \(B_1\).

## Shared subtraction and proof of absolute convergence

Choose
\[
 \chi(a)=\mathbf 1_{a\ge2}/a,\quad
 \lambda_0(b)=0,\quad \lambda_1(b)=\mathbf 1_{b\le1/2}/b.
\]
Subtract the same local density from both parity terms:
\[
 C_\alpha=4\sqrt\pi K(u,v)\,[\chi(a)B_\alpha(b,v)+(A(a,u)-\chi(a))\lambda_\alpha(b)].
\]
The bracket is the inclusion–exclusion subtraction; the overlap \(-\chi\lambda_\alpha\) precisely prevents double subtraction of the simultaneous logarithms. In particular, \(O_\alpha-C_\alpha=4\sqrt\pi K(A-\chi)(B_\alpha-\lambda_\alpha)\).

The last product is absolutely integrable. At small a, \(A-\chi=O(a)\), and at large a it is \(O(a^{-2})\), uniformly in u. At small b, \(B_0=O(b)\) and \(B_1-\lambda_1=O(1)\); at large b both are \(O(b^{-3})\), uniformly in v. In the potentially singular ranges near an opposite fixed anchor, \(D(a,u)\) is comparable to \((a-1)^2+(1-u)\), and similarly for b. The absolute a integral grows at most as \((1-u)^{-1/2}\). For \(B_1\) the corresponding absolute b growth is at most \((1-v)^{-1/2}\). For \(B_0\) it is at most \((1-v)^{-3/2}\), which is made integrable by \(K(u,v)\le2(1-v)\). These bounds cover all simultaneous corners. Since \(E_\alpha-O_\alpha\) is exactly the original absolutely integrable positive perimeter contribution, \(E_\alpha-C_\alpha\) is also absolutely integrable. There is no subtraction-dependent rearrangement across divergent integrals: the subtraction is inserted pointwise after the relative angle integration.

## Closed evaluation of the finite odd residual

Put \(\ell=\log2\), \(\Phi(t)=\pi/2+\arcsin t\), \(k(t)=\sqrt{1-t^2}\), and \(F(t)=\ell+t\Phi(t)/k(t)\). The exact radial primitives give
\[
 \int_0^\infty(A(a,u)-\chi(a))\,da=F(u),\quad
 \int_0^\infty(B_1(b,v)-\lambda_1(b))\,db=F(v),\quad
 \int_0^\infty B_0(b,v)\,db=\frac12\frac{d}{dv}\frac{\Phi(v)}{k(v)}.
\]
For example the first integral is obtained by splitting \(a=(a-u)+u\) in the quadratic denominator; the second uses \(1/(bD)=1/b+(2v-b)/D\); the third follows by splitting \(b=(b-v)+v\) and the elementary primitive of \(D^{-2}\).

The remaining angular integration is elementary. Let \(G(u)=\int_{-1}^1 K(u,v)F(v)\,dv\). Then \(G''(u)=-2F(-u)\) and \(G(\pm1)=0\). In \(\theta=\Phi(u)\), so \(u=-\cos\theta\), its explicit solution is
\[
 G(u)=(\ell+3/2)\sin^2\theta
   +\frac{\pi^2}{4}(1+u)-\pi\theta+\frac{\theta^2}{2}
   +(\pi-\theta)\sin\theta\cos\theta.
\]
Integration by parts in v (the boundary terms vanish because K vanishes linearly) yields
\[
 \int_{-1}^1 K(u,v)\frac12\frac{d}{dv}\frac{\Phi(v)}{k(v)}\,dv
    =\frac14[(1-u)\pi^2-2(\pi-\theta)^2].
\]
Adding these cancels the entire quadratic expression in \(\theta\), leaving \((\ell+3/2)\sin^2\theta+(\pi-\theta)\sin\theta\cos\theta\). Since \(F(u)\,du=(\ell\sin\theta-\theta\cos\theta)\,d\theta\), the odd residual integral is
\[
 \sum_{\alpha}\int (O_\alpha-C_\alpha)
 =4\sqrt\pi\int_0^\pi
   (\ell\sin\theta-\theta\cos\theta)
   [(\ell+3/2)\sin^2\theta+(\pi-\theta)\sin\theta\cos\theta]\,d\theta
 =4\sqrt\pi\left[\frac43\ell^2+\frac{26}{9}\ell-\frac{10}{27}\right].
\]
For the last elementary step, the first three products reduce to \(\int\sin^3\theta=4/3\) using one integration by parts. The last is \(-\int\theta(\pi-\theta)\sin\theta\cos^2\theta\,d\theta=-28/27\), by \(\sin\theta\cos^2\theta=(\sin\theta+\sin3\theta)/4\) and two integrations by parts.

Thus an explicitly convergent decomposition of the whole primitive sum is
\[
 P+Q =\sum_{\alpha=0}^1\int (E_\alpha-C_\alpha)
       -4\sqrt\pi\left[\frac43\log^2 2+\frac{26}{9}\log2-\frac{10}{27}\right].
\]
The first term is a finite integral of quartic even-fiber expressions with elementary local subtractions. At generic fixed shape the unsplit even fiber retains the nonzero third-kind residue data described in the previous note. The decomposition makes no claim that the finite angle-integrated answer provably requires elliptic constants or functions.

