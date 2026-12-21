# A sum-specific positive angle reduction, and why its natural parity separation fails globally

Let \(P=J[2320212422]\) and \(Q=J[2322212402]\), the two surviving positive K5−e scalar masters. Position edge order is \(12,13,14,15,23,24,25,34,35,45\), and entries are doubled exponents. Their only difference is that P has edge 35 of power 2 and no edge 15, whereas Q has edge 15 of power 2 and no edge 35. Fix terminals 1 and 3 at \(0,e_1\) and integrate vertex 5 first. Both stars are normalized powers (1,1,1) in dimension five and have exact value \(\pi^{3/2}\) divided by their perimeter. By positivity and Tonelli the whole sum reduces to
\[
 P+Q=\pi^{3/2}\int_{\mathbb R^5\times\mathbb R^5}
 \frac{d^5x\,d^5z}{\pi^5}\,
 \frac{1}{|x|^2|x-e_1|^2|z|^2|z-e_1|^4\,r}
 \left(\frac1{s_0+r}+\frac1{s_1+r}\right),
\]
where \(x=y_2,z=y_4,r=|x-z|,\ s_0=|x|+|z|,\ s_1=|x-e_1|+|z-e_1|\). This is specific to the sum: the remaining kernel is common and the only difference is the choice of anchor entering the perimeter.

## Exact one-angle integral

Write \(x=(a,\rho\,n)\), \(z=(b,\sigma\,m)\), with \(\rho,\sigma>0\), \(n,m\in S^3\), and put \(A^2=(a-b)^2+(\rho-\sigma)^2\), \(B^2=(a-b)^2+(\rho+\sigma)^2\). The relative dot \(u=n\cdot m\) has density \(2\sqrt{1-u^2}/\pi\). Since \(r^2=(a-b)^2+\rho^2+\sigma^2-2\rho\sigma u\), its \(r\,dr\) Jacobian exactly cancels the factor \(1/r\) already present. Denote \(Y(r)=\sqrt{(r^2-A^2)(B^2-r^2)}\). Therefore
\[
 P+Q=\frac4{\sqrt\pi}\int_{\mathbb R^2\times(0,\infty)^2}
 \frac{\rho\sigma\, da\, db\, d\rho\, d\sigma}{|x|^2|x-e_1|^2|z|^2|z-e_1|^4}
 \int_A^B Y(r)\left(\frac1{s_0+r}+\frac1{s_1+r}\right)dr .
\]
The four distance factors and both s's visible outside the relative-angle operation depend only on the displayed four shape variables. By the triangle inequality \(s_i\ge B\), with both strict generically. This is an exact four-dimensional integral of one common angle master, not an evaluated arithmetic value.

## Fiber parity: exact elementary component and nonzero third-kind data

For each \(s>B\), write
\[
 \frac1{s+r}=\frac{s}{s^2-r^2}-\frac{r}{s^2-r^2}.
\]
The odd-in-r numerator component of the angular integral is exactly elementary:
\[
 \int_A^B\frac{rY(r)}{s^2-r^2}\,dr
 =\frac\pi2\!\left[s^2-\frac{A^2+B^2}{2}
 -\sqrt{(s^2-A^2)(s^2-B^2)}\right].
\]
This follows by setting \(u=r^2\) and using the elementary Stieltjes integral of a semicircle on \([A^2,B^2]\). The summed even-in-r differential on the smooth quartic has simple poles at \(r=\pm s_0,\pm s_1\) with residues respectively \(\mp Y(r)/2\) on each chosen sheet. They cannot cancel when \(A>0,\ B>A,\ s_0,s_1>B\), and \(s_0\ne s_1\). Exact nonempty control: take \(a=0,b=2,\rho=1,\sigma=2\). Then \(A=\sqrt5,B=\sqrt{13},s_0=1+2\sqrt2,s_1=\sqrt2+\sqrt5\) satisfy every strict condition. These nonzero residues exhibit third-kind data on generic fibers; they do not by themselves rule out logarithmic subidentities on special quartics or prove an elliptic contribution to the final arithmetic period.

## The parity split is not separately convergent over all shapes

Do not integrate the positive even and odd terms separately on the full shape domain: both diverge. Before relative-angle integration fix \(x\) in any sufficiently small compact open ball away from both anchors. Approach the strong anchor with \(z=e_1+\eta\omega\), \(\eta\downarrow0\) and restrict the direction \(\omega\) to a fixed positive-measure angular slice with \(|n_x\cdot\omega|\le1/2\), where \(n_x=(x-e_1)/|x-e_1|\). Write \(c=|x-e_1|\). Uniformly on this set,
\[
 r=c-\eta n_x\cdot\omega+O(\eta^2),\qquad
 s_1=c+\eta,\qquad
 s_1-r=\eta(1+n_x\cdot\omega)+O(\eta^2).
\]
Both \(s_1/(s_1^2-r^2)\) and \(r/(s_1^2-r^2)\) are then bounded below by a positive multiple of \(1/\eta\). All other factors in their corresponding positive integral, apart from \(|z-e_1|^{-4}\), stay bounded on both sides; that inverse power cancels the radial factor \(\eta^4\) in dimension five. Hence each bilateral component has at least a logarithmic divergence from \(\int d\eta/\eta\). Tonelli transfers this divergence to its parity-separated four-dimensional shape expression. The original difference, with kernel \(1/(s_1+r)\), is finite. In particular the apparent even fiber contribution cannot be promoted to a separately finite, positive elliptic part of the integrated P+Q without a common subtraction; the local third-kind observation is not an arithmetic separation theorem.

