# Full positive P+Q: controlled tail decomposition and exact scale elimination

This note uses the actual four-shape positive measure for the two unevaluated K5−e masters P and Q, not an extrapolation of the symmetric line or compact tube. It supplies a rigorous all-domain route, not an evaluated full period.

## Global separated majorants

In each of the two anchor polar charts from the quartic shape formula, write \(a,b\) for distances of x,z from the chosen anchor, \(u,v\) for polar cosines towards the other anchor, \(k(u)=\sqrt{1-u^2}\), \(D_a=1+a^2-2au,\ D_b=1+b^2-2bv\), \(\rho=ak(u),\sigma=bk(v)\), and \(s=a+b\). Let \(A,B\) be the minimum and maximum relative chord as the remaining angle varies. The positive angle integral is \(F_s=\int_A^B\sqrt{(r^2-A^2)(B^2-r^2)}/(s+r)\,dr\). The two physical densities in \(da\,db\,du\,dv\) are respectively
\[
  \frac4{\sqrt\pi}\frac{F_s}{D_aD_b^2}\quad(\text{anchor }0),\qquad
  \frac4{\sqrt\pi}\frac{F_s}{b^2D_aD_b}\quad(\text{strong anchor }1).
\]
Their sum integrates to P+Q after expressing each in its own anchor polar chart.

Since \(B^2-A^2=4\rho\sigma\), the quartic root is at most \(2\rho\sigma\). The width is at most \(2\min(\rho,\sigma)\) and also equals \(4\rho\sigma/(A+B)\), where the latter is understood off the harmless joint-zero corner. Moreover \(A+B\ge \rho+\sigma\ge\rho\). It follows that
\[
 F_s\le4\min(a,b)^2 k(u)k(v),\qquad
 F_s\le 8b^2 k(u)k(v)^2.
\]
For the second, use \(8\rho^2\sigma^2/[s(A+B)]\le8\rho\sigma^2/s\). Hence the two positive shape densities are bounded by separated products
\[
 \frac{32}{\sqrt\pi}\,\mathcal A(a,u)\mathcal B(b,v),\qquad
 \frac{16}{\sqrt\pi}\,\mathcal A(a,u)\mathcal A(b,v),
 \quad
 \mathcal A(a,u)=\frac{k(u)}{D_a},\quad
 \mathcal B(b,v)=\frac{b^2 k(v)^2}{D_b^2}.
\]
These marginals have exact full masses \(\pi,\pi^2/4\), respectively. Indeed \(\int_0^\infty da/D_a=\Phi(u)/k(u)\) for \(\Phi(u)=\pi/2+\arcsin u\), and \(\int_0^\infty b^2db/D_b^2=\Phi(v)/(2k(v)^3)+v/(2k(v)^2)\); their subsequent angular integrals are immediate. In particular the full positive sum is bounded above by \(8\pi^{5/2}+16\pi^{3/2}\). This is only an upper bound, not an arithmetic evaluation.

## Explicit tail and convergent compact cubature

Restrict to \(\epsilon\le a,b\le L\) and \(D_a,D_b\ge\epsilon^2\), with \(0<\epsilon\le1/4,L\ge2\). For one A marginal the omitted mass is at most
\[
 T_A=\frac{8\pi}{9}\epsilon+\frac{2\pi}{L}+\pi\sqrt2\,\epsilon^2,
\]
and for one B marginal it is at most
\[
 T_B=\frac{1024}{729}\epsilon^3+\frac{64}{3L}+\frac{25\pi}{8}\epsilon .
\]
For small/large radii use \(D\ge(1-\epsilon)^2\ge9/16\) and \(D\ge a^2/4\) (or \(b^2/4\)) respectively, together with \(\int k=\pi/2,\int k^2=4/3\). For a collision \(D<\epsilon^2\), let \(x=a-1\) (or \(b-1\)), \(y=1-u\) (or \(1-v\)). Then \(|x|<\epsilon,\ 0\le y<\epsilon^2,\ D\ge x^2+y,\ k^2\le2y\). For \(\mathcal A\), extend x to R and use \(\int dx/(x^2+y)=\pi/\sqrt y\). For \(\mathcal B\), additionally \(b^2\le25/16\) and \(\int dx/(x^2+y)^2=\pi/(2y^{3/2})\). This gives the displayed collision terms. Thus the omitted contribution of the entire positive sum satisfies
\[
 0\le\text{tail}\le
 \frac{32}{\sqrt\pi}\left[(\pi^2/4)T_A+\pi T_B+\pi T_A\right].
\]
For \(\epsilon=10^{-5},L=10^5\) this is less than 0.027; a direct rational majorant using \(\pi<22/7,\sqrt\pi>177/100,\sqrt2<10/7\) is \(20357261370763493/756367756347656250<27/1000\).

On the compact retained domain, set \(r=A+(B-A)y\) to express the exact positive angle integral as
\[
 F_s=(B-A)^2\int_0^1
    \frac{\sqrt{y(1-y)(r+A)(B+r)}}{s+r}\,dy.
\]
This has no divisions by a vanishing quartic endpoint radius or transverse radius, and is continuous even when A=0 or A=B. The denominators \(D_a,D_b,s\) of the complete compact integrand are bounded below. One can therefore use outward interval Riemann boxes in these five variables: discard boxes certified outside the retained domain, use upper/lower continuous bounds for interior boxes, and allow zero lower bound on boxes crossing its cutoff hypersurfaces. The algebraic cutoff boundaries have measure zero, so uniform refinement converges; together with the explicit tails this proves a complete enclosure procedure in principle. This is not a claim of practical high precision or that the compact cubature was run.

If the b-large tail is the concern, it can be improved to \(O(L^{-2})\) in both charts. For \(b\ge L\ge4,\ a\le b/2\), \(A+B\ge b/2\) gives \(F_s\le16a^2 k(u)^2k(v)^2\). Use \(\int_0^{b/2}\int a^2 k(u)^2/D_a\,du\,da\le\pi^2+8b/3\) by splitting at a=2. For \(a>b/2\) both quadratic denominators are bounded by their radius-squared estimates, and the first global F bound applies. The summed b-tail of the two charts is consequently at most
\[
 \frac{5120}{3\sqrt\pi}\left(\frac{\pi^2}{3L^3}+\frac4{3L^2}\right)
   +\frac{320\pi^{3/2}}{L^2}.
\]

## Exact elimination of the entire positive scale variable

Alternatively retain the pre-angular relative cosine \(\ell\) of the transverse directions and change radii to \(a=\lambda x,\ b=\lambda(1-x)\), \(0<x<1,\lambda>0\). With
\[
 \mu=uv+k(u)k(v)\ell,\quad
 \mathcal R=\sqrt{x^2+(1-x)^2-2x(1-x)\mu},\quad
 Q_y(\lambda,c)=1-2yc\lambda+y^2\lambda^2,
\]
one has \(r=\lambda\mathcal R\), \(s=\lambda\). Straight polar Jacobians (the relative cosine density is \(2\sqrt{1-\ell^2}/\pi\)) give the four-variable formula
\[
 J_\alpha=\frac8{\sqrt\pi}\int_0^1 dx\int_{[-1,1]^3}
 \frac{x^2(1-x)^{2-2\alpha}\,k(u)^2 k(v)^2\sqrt{1-\ell^2}}
      {\mathcal R(1+\mathcal R)}
 I_\alpha(x,u,v)\,du\,dv\,d\ell ,
\]
where \(J_0+J_1=P+Q\) and
\[
 I_\alpha=\int_0^\infty
 \frac{\lambda^{3-2\alpha}}
 {Q_x(\lambda,u)\,Q_{1-x}(\lambda,v)^{2-\alpha}}\,d\lambda,
 \qquad \alpha=0,1 .
\]
This is an elementary integral for every interior ratio and cosines, not just a fiber period conjecture. The quadratic roots are \((c\pm i\sqrt{1-c^2})/y\). For the rational integrand write \(\sum_{z,k} c_{z,k}(\lambda-z)^{-k}\), allowing repeated roots; coefficients follow by derivatives at z after clearing the pole. There is no polynomial part and \(\sum_z c_{z,1}=0\), because the integrand decays as \(\lambda^{-3}\). Hence the exact integral is
\[
 I_\alpha=
  -\sum_z c_{z,1}\operatorname{Log}(-z)
  +\sum_z\sum_{k\ge2}c_{z,k}\frac{(-z)^{1-k}}{k-1}.
\]
Use the logarithm continuous along the positive λ ray, equivalently its principal value at \(-z\) for these nonreal roots. Conjugate terms restore a real positive value. Coincident quadratics occur only at \(x=1/2,u=v\); the same formula with merged multiplicities works there, or continuous extension follows by uniform radial decay in an interior neighborhood. Thus one complete outer spatial scale is eliminated analytically even for the full mixed sum. The remaining four-variable integral is not evaluated here; the independent positive compact-tail decomposition above is available to control it without relying on cancellation of logarithms near any boundary.

Simple exact radial controls: at x=1/2, u=v=0 the coincident-quadratic formulas give I₀=4, I₁=2 by λ²/4 substitution. At x=1/3, u=v=0 they give I₀=9 log 2−27/8 and I₁=3 log 2 by the elementary two-quadratic partial fractions after y=λ²/9. These check both numerator degrees and the repeated-root convention.
