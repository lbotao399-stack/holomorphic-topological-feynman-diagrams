# Linear derivative remainder with true radial moments: F′>0 for w≥500000

For actual fixed reflected Gaussian a=-1, \(H=e^{-p^2},\mathcal A=(96\sqrt\pi/5)xF_H,\ F=w^2\mathcal A,\ I(t)=F(1/t)\). Exact far slope \(c_1=-719\sqrt\pi[e^{-1}+\sqrt\pi\,\operatorname{erf}(1)]/277200<-.008\) in precisely that normalization. We improve the differentiated far error to
\[
 |I'(t)-c_1|<4000t\qquad (0<t\le1/4).
\]
Thus for **every \(w\ge500000\)**, \(F'(w)=-I'(1/w)/w^2>0\). it is not a moderate-width sign or a right stationary count. 

## Improved actual primitive angular derivative

Use source, kernels and exact paired Gaussian comparison from [the reciprocal Gaussian comparison](RECIPROCAL_GAUSSIAN_FAR_COMPARISON.md), retaining its coefficient list \( (230+676y+390y^2+96y^3)t e^{-y/2}\) for the Gaussian angular error before aiming for any uniform radial bound. Improve primitive angular comparisons as follows. Let \(A=t\sqrt y,\ q=y/(d+t^2 y),\rho=t^2 y/(d+t^2y),\ a=1-\theta,\ m_0=\pm\theta,\ m=m_0+ta\); \(H_\pm=y^{-1/2}\Phi(m\sqrt q)\), true primitive after angular measure. In the first term of
\[
 H'=e^{-qm^2}\left[a/\sqrt{d+t^2y}-mty/(d+t^2y)^{3/2}\right],
\]
the measure and q-shift errors separately cost ≤16A each as previously proved; mean shift now uses the exact identity \(q|m^2-m_0^2|\le 2ty+\rho\), since \(d=\theta a\) and \(a^2\le1\). Its contribution integrated against \(d^{-1/2}\) is ≤\(2\pi ty+16A <7ty+16A\). So the entire first-term difference from its t=0 limit is ≤48A+7ty.

For the second term, on the left half use \(|m|\le\theta+t\), \(d\ge\theta/2\). Then θ in the numerator integrates with \(\theta^{-1/2}\), costing ≤4ty; the t term costs \(\int_0^{1/2} t^2 yD^{-3/2}\le4A\). On the right θ≥1/2, \(|m|\ge3/8\) for both rays since \(t\le1/4\), and \(|m|\le1\). With \(u=1-\theta\), \(u/2+\epsilon\le D\le u+\epsilon\) and \(\epsilon=t^2 y\), bound the second term by \(3ty(u+\epsilon)^{-3/2}\exp(-9y/[64(u+\epsilon)])\). Its integral is at most \(3ty\sqrt{64\pi/(9y)}=8\sqrt\pi A<15A\). Thus \(\int|H'(t)-H'(0)|\le67A+11ty\le45t(1+y)\), using \(\sqrt y\le(1+y)/2\). Because \(\int|H'_0|<4\) and \(t\le1/4\), integration gives \(\int|H(t)-H(0)|\le16t(1+y)\).

Retained paired phase prefactors \(L_\pm=(t\mp1)e^{-(1\mp t)^2 y}\) have absolute bounds \(2e^{-y/2}\), \((1+6y)e^{-y/2}\), \((16y+14y^2)e^{-y/2}\) for value/first/second derivative as in the previous proof. After subtracting the exactly zero paired derivative at t=0, the four product terms give, before angular weight and sum over signs,
\[
t e^{-y/2}[4(16y+14y^2)+16(1+6y)(1+y)+4(1+6y)+90(1+y)] .
\]
Multiply by ≤4 from \(F_\theta^3\) and two signs: exact controlling primitive polynomial is \(t e^{-y/2}(880+2320y+1216y^2)\). No logarithm remains.

## Exact integration keeps original joint radial weights

Write \(K_j=z^4/(z+y)^{5-j}\), j=0 Gaussian and j=1 primitive. Exact \(T=z+y\), \(v=y/T\) change gives for all needed nonnegative integers
\[
 J(s,q,j)=\iint z^s y^q e^{-(z+y)/2}K_j\,dy\,dz
 =\Gamma(s+q+1+j)2^{s+q+1+j}B(q+1,s+5).
\]
All contributions to \(|I'-c_1|\), divided by t, are:
- Gaussian derivative-layer error with M≤e^-z/2: sum [230,676,390,96] times \(J(0,q,0)\), exactly 5764/21.
- Primitive angular derivative with this M bound: sum [880,2320,1216] times \(J(0,q,1)\), exactly 320576/105.
- \(M'\) multiplying undifferentiated angles: \(|M'|\le t(2z+4z²)e^{-z/2}\). Gaussian angular amplitude bound \(6e^{-y/2}\) by exact \(\int F_\theta^4/\sqrt d=227π/128<6\); primitive bound \(9e^{-y/2}\) by \(\int F_\theta^3/\sqrt d=11π/8\), \(|m|\le1\), phase contraction and \(|t-1|+|t+1|=2\). Therefore use \(6[2J(1,0,0)+4J(2,0,0)]+9[2J(1,0,1)+4J(2,0,1)] =4232/7\).
- \(M-M_0\) times limiting Gaussian derivative, from \(|M-M_0|\le t^2(z+2z²)e^{-z/2}\) and \(|e^{-y}F(0)^4\sqrt y J_{\rm left}|\le e^{-y/2}\), uses \(t^2\le t/4\): at most \([J(1,0,0)+2J(2,0,0)]/4=55/42\) after dividing by t.

Total \(826027/210<4000\). These are absolute inequalities at the actual paired signed integrand and preserve both exact far shape and damping. No stationary count is inferred from the far sign.


Replay the exact moment arithmetic with `node check_linear_far_moments.cjs`. The [far-source expansion](FAR_DERIVATIVE.md) fixes the normalized slope coefficient used here.
