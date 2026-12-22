# Second reciprocal value coefficient for the actual a=-1 Gaussian

Same physical fixed reflected source a=-1, H=e^-p², and \(\mathcal A=(96\sqrt\pi/5)xF_H\). Let \(I(t)=t^{-2}\mathcal A(1/t)\). The exact primitive-free reciprocal identity and uniform angular mass chart are in [the exact primitive elimination](RECIPROCAL_PRIMITIVE_FREE.md) and [the exact uniform mass coordinate](RECIPROCAL_UNIFORM_ANGULAR_MASS.md). This note derives the actual **second value coefficient** \(I(t)=c_R+c_1t+c_2t^2+o(t^2)\) by subtracting a nonuniform angular layer. The sign check and differentiated consequence are given below.

## The second matched layer

As before \(y=r^2,\epsilon=t^2y,\ K=1/4+\epsilon\). The angular mass coordinate \(s\in[0,1]\) gives \(\rho=(s^2+4\epsilon)/(1+4\epsilon)\) and \(\theta_\pm=1/2\pm s\sqrt K/\sqrt{s^2+4\epsilon}\). Define residual normalized by t on each branch:
\[
 L_\pm(t,y,s)=\frac{F_{\theta_\pm}^4 e^{-(1+t^2)y-R}}{4K}
 \left[A\cosh V-(1+tV)\frac{\sinh V}{t}\right],
\quad R=\rho[\theta_\pm^2/t^2+(1-\theta_\pm)^2],\
 A=(1+t^2)y-\tfrac12+R,\ V=2ty\rho .
\]
Thus total interior angular/radial residual is \(t\sum_\pm L_\pm\,drds\) before multiplying \(M K_P\). At fixed \(s>0\), plus branch vanishes as t→0, and minus branch tends to
\(L_0(y,s)=f_0 e^{-y-s^2}(y-\tfrac12+s^2-2ys^2)\), \(f_0=(1/2)^4\). Their t term integrates to previously exact c1.

For the next coefficient subtract L0 and set \(s=t\lambda\). At each fixed \(\lambda\) the branch angles tend to \(\vartheta_\pm=\tfrac12\pm\lambda/[2\sqrt{\lambda^2+4y}]\), and \(R_\pm\to y\vartheta_\pm^2/d(\vartheta_\pm)\) where \(d=\theta(1-\theta)\). Therefore
\[
 \sum L_\pm(t,y,t\lambda)-L_0(y,t\lambda)\ \longrightarrow\
 e^{-y}\left[\sum F_{\vartheta_\pm}^4 e^{-R_\pm}(y-\tfrac12+R_\pm)-f_0(y-\tfrac12)\right].
\]
This limit is integrable in λ, and is dominated uniformly after extending transformed integrands by zero for λ>1/t. Exact inequalities for the minus branch give
\[
 \theta_-\le\min(1/2,2y/\lambda^2),\quad
 |R-s^2|\le4y^2/(\lambda^2+4y)+8t^2y,\quad |\rho-s^2|\le4t^2y .
\]
For the first, rationalize \(1/2-x\); then \(\rho\theta_-\le2\epsilon\), yielding the latter two alongside \(\rho\theta_-^2/t^2\le4y^2/(\lambda^2+4y)\). The plus branch has \(R\ge (\lambda^2+4y)/[4(1+4\epsilon)]\), so \(e^{-R/2}\le\min(1,8(1+y)/\lambda^2)\) for t≤1/4. The Gaussian phase and hyperbolic functions may be compared to \(e^{-y-R}[y-\tfrac12+R-2y\rho]\) with error bounded by \(Ct^2(1+y)^4e^{-y/2}\), uniformly in angles: use \(|V|\le2ty\), \(\cosh V-1\le V^2e^V/2,\ |\sinh V - V|\le |V|^3e^{|V|}/6\), \((4K)^{-1}=1+O(\epsilon)\), and bounded \(R e^{-R/2}\). Since \(s=t\lambda\le1\), \(t^2\le \lambda^{-2}\) for nonzero λ. Combining these comparisons with the bounded Lipschitz functions \(e^{-R}, R e^{-R}\) bounds the full rescaled difference by \(C(1+y)^5e^{-y/2}\min(1,\lambda^{-2})\). This is integrable jointly against dr and the known K_P and outer M bounds. Thus the displayed λ-limit gives the actual second residual coefficient by dominated convergence, not interchange of an unregularized angular second derivative.

## Exact elementary scalar of the layer

Define
\[
 B(y)=\frac{\sqrt y}{2}\int_0^1 d^{-3/2}\left[F_\theta^4 e^{-y(1+\theta^2/d)}-f_0 e^{-y}\mathbf1_{\theta<1/2}\right]\,d\theta .
\]
Indeed λ=√y|1−2θ|/√d on the two branches, and \(|d\lambda/d\theta|=\sqrt y/(2d^{3/2})\). Thus the residual c2 contribution including dr=dy/(2√y) has inner radial density **\(-y B'(y)/(2\sqrt y)\)**. The derivative identity follows by differentiating this absolutely convergent finite-part angular subtraction; \(B\) already contains \(\sqrt y\). Equivalently integrate in y by parts after multiplying \(K_P\): it becomes
\[
 \int_0^\infty \frac{B(y)}{2\sqrt y}K_P(z,y)\Big[\tfrac12-\frac{4y}{z+y}\Big]\,dy .
\]
The dr-to-dy factor is essential; using \(K_P(1-4y/(z+y))B\) without it would give the wrong coefficient.

For closed form use \(u=\sqrt{\theta/(1-\theta)}\) and \((1+u^2)F_\theta^4/u^2=[u^{-2}+81-136/(1+u^2)+80/(1+u^2)^2-16/(1+u^2)^3]/16\). The subtraction gives \(\int [(e^{-yu^2}-\mathbf1_{u<1})/u^2-\mathbf1_{u<1}]du=-\sqrt{\pi y}\). For \(E_m=\int_0^\infty e^{-yu^2}(1+u^2)^{-m}du\), \(E_1=\pi e^y\operatorname{erfc}(\sqrt y)/2\), \(E_0=\sqrt\pi/(2\sqrt y)\), \(E_{m+1}=[(2m-1-2y)E_m+2yE_{m-1}]/(2m)\) by a single u integration by parts. Therefore
\[
 B(y)=\sqrt\pi e^{-y}(81/32+33y/16+y^2/4)
 -\frac{\pi}{16}\sqrt y(51+36y+4y^2)\operatorname{erfc}(\sqrt y).
\]
All terms at y=0 and infinity justify the previous radial integration by parts with \(\sqrt y K_P\) boundary factor vanishing.

## Assemble the actual c2

The original outgoing shape is \(M=e^{-z}R_0(z)+t^2e^{-z}[2z^2R_1(z)-zR_0(z)]+o(t^2)\); use its positive even cosine majorant with exponential to justify radial integration. The angular boundary density of the primitive-free transform has second coefficient \(-81\sqrt\pi\,g''(1)/(128\sqrt y)\), \(g(u)=u e^{-u^2 y}\), \(g''(1)=e^{-y}(4y^2-6y)\). The term proportional to \(\Phi(1)\) is odd in t and contributes only to c1 at this order; \(\Phi(1/t)-\sqrt\pi/2\) is exponentially small. The exact c2 is consequently the sum of:
- the just-derived residual radial coefficient, integrated against \(e^{-z}R_0(z)\);
- the boundary second coefficient times \(K_P\), integrated against the same \(e^{-z}R_0(z)\);
- \(\int e^{-z}(2z^2R_1-zR_0)\,[227\pi/512-\frac{81\sqrt\pi}{64}\int K_P(z,y)e^{-y}y^{-1/2}dy]dz\).

These are source-specific scalar combinations. The directed `node check_far_second_coefficient.cjs` replay bounds the scalar by \((-0.291042,-0.035218)\), using exact native source-bin integrals and an outward Gaussian tail. It proves a strict negative sign, not a finite stationary count. The value theorem alone does not justify differentiating the remainder.

## Differentiated consequence

Let \(R(t)=I(t)-c_R-c_1t-c_2t^2=o(t^2)\). The independently [bounded second derivative](FAR_CURVATURE_AND_GLOBAL_OBSTRUCTION.md) gives \(|R''|\le M\) near zero. For any fixed \(\delta>0\), take \(h=\delta t\). Then \(|R'(t)|\le |R(t+h)-R(t)|/h+Mh/2\). Divide by \(t\), take the limit superior and then \(\delta\downarrow0\) to obtain \(R'(t)=o(t)\). This proves \(F'(w)=-c_1w^{-2}-2c_2w^{-3}+o(w^{-3})\); the second contribution is positive. No moderate-width sign is inferred.
