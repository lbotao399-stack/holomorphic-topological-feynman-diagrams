# Exact uniform angular mass in reciprocal width

After \(y=r^2\), set \(\epsilon=t^2r^2,\ K=1/4+\epsilon,\ x=|\theta-1/2|\) on either angular half, so \(D=K-x^2\). The exact primitive of \(D^{-3/2}\) gives a stable cell mass
\[
 r\int_{x_a}^{x_b}D^{-3/2}dx=
 \frac{(x_b^2-x_a^2)(r/\sqrt{D_b})}
 {\sqrt{D_a}(x_b\sqrt{D_a}+x_a\sqrt{D_b})}.
\]
That was implemented. However even exact mass on fixed θ cells encloses \(\rho=\epsilon/D\) by [0,1] in the boundary cell as \(r\downarrow0\); almost all of the angular measure in that cell is inside the actual \(\rho\)-layer, so the wide residual derivative ratios persist.

Instead substitute its normalized mass coordinate
\[
 s=\frac{2tr x}{\sqrt D}\in[0,1],\quad
 rD^{-3/2}dx=\frac{ds}{2tK},\quad
 x=\frac{s\sqrt K}{\sqrt{s^2+4\epsilon}},\qquad
 \rho=\frac{\epsilon+s^2/4}{K}.
\]
The last identity is regular at r=0 and across the whole uniform s-bin. In particular the old θ endpoint bin no longer simultaneously contains \(\rho=0,1\) at small y unless one deliberately uses the whole s range. Both θ branches \(\theta=1/2\pm x\) share this exact weight. In this coordinate the paired residual times \(dy\,d\theta\) is
\[
 \frac{F_\theta^4 e^{-(1+t^2)r^2-R}}{4K}
 \big[t A\cosh V-(1+tV)\sinh V\big]\,dr\,ds
\]
on each half, with \(R=\rho[\theta^2/t^2+(1-\theta)^2],\ V=2t r^2\rho,\ A=(1+t^2)r^2-1/2+R\). Explicit boundary terms from the preceding primitive-elimination proof are unchanged. This exact transform can be used to integrate the original fixed-θ derivative at the corresponding coordinate, or to differentiate the transformed expression itself with the following extra moving-angle terms.

At fixed r,s, denote \(Z_1=t\partial_t Z\). Then
\[
 K_1=2\epsilon,\quad
 x_1=x\left(\epsilon/K-\frac{4\epsilon}{s^2+4\epsilon}\right),\quad
 \rho_1=2\epsilon(1-\rho)/K,\quad \theta_1=\pm x_1,
\]
\[
 R_1=\rho_1[\theta^2/t^2+(1-\theta)^2]+2\rho[\theta\theta_1/t^2-\theta^2/t^2-(1-\theta)\theta_1],\quad
 V_1=V+2tr^2\rho_1,\quad A_1=2\epsilon+R_1.
\]
The t-Euler slope of the prefactor is \(4\theta_1/F_\theta-2\epsilon-R_1-2\epsilon/K\), while the bracket t derivative is
\(t(A+A_1)\cosh V+t A V_1\sinh V-t(V+V_1)\sinh V-(1+tV)V_1\cosh V\).
Both \(|x_1|\le x\le1/2\) and regular \(\rho,\rho_1\) keep the chart bounded at fixed positive t. The only branching corner \(r=s=0\) can be boxed with \(x\in[0,1/2]\); then \(\rho,\rho_1\to0\) independently. This is a materially different candidate, not another tighter mesh of the fixed θ interval method.
