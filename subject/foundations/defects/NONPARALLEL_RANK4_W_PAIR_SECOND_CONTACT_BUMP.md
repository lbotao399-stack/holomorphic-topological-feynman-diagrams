# A second exact contact coefficient with a two-moment-null bump

Continue the real-source c-only / z-only comparison of NONPARALLEL_RANK4_W_PAIR_REAL_SOURCE_CUSP_TEST.md, entirely independently of high-z waves. In the main assignment only c is N; all other edges are D and the three ears have no source. Let F be an even nonnegative continuous compactly supported profile separated from both u-anchor values \(+A,-A\). Keep the same oriented reflected-L w-pair kernel. This note isolates **two nonanalytic coefficients** of that real-source density rather than fitting a quadratic smooth part. The shifted bump construction cancels both the smooth constant and smooth quadratic moments (and automatically cancels the odd smooth powers).

## Exact second-order cusp extraction in the contracted density

Use signed non-tree alternatives \(\sigma_x,\sigma_y,\sigma_e\). The remaining conductances after exact integration of c are \(g_b,g_e,g_X,g_Y,g_L\) with shapes \(3/2,3/2,1/2,1/2,3/2\). Write \(P=g_b+g_X+g_Y,\ j=g_e,\ S=P+j,\ \beta=Pj/S,\ \Lambda=g_L+\beta\). As before \(z_e=u-\sigma_e w,\ z_L=A+w,\ z_b=A-u,\ z_X=A-\sigma_xu,\ z_Y=A-\sigma_yu\), and write \(z_\Sigma=z_e+z_b\), \(d=w-A\). For a compact notation let the integral symbol \(\langle H\rangle_w\) denote
\[
\sum_{\sigma_x,\sigma_y,\sigma_e}\sigma_x\sigma_y\sigma_e
\int_{\mathbb R}du\int_{(0,\infty)^5}
F(u)\,\frac{z_X z_Y}{S^2}\,
e^{-g_b z_b^2-g_e z_e^2-g_X z_X^2-g_Y z_Y^2-g_Lz_L^2}\,
H\,\prod_{i=b,e,X,Y,L}g_i^{\alpha_i-1}dg_i ,
\]
with the shapes just stated and \(P_0=-2A/\pi\) the already verified c-only signed prefactor. Then the exact local w-pair density is
\[
\mathcal D_F(w)=P_0\left\langle z_\Sigma I_2(d,\Lambda)
+2(Pz_b-\beta z_\Sigma) I_3(d,\Lambda)\right\rangle_w.
\]
This neither changes the original time order nor adds a signed local term. It is the earlier exact oriented one-c-conductance integral in a shorter notation.

The expansions with one extra absolute power, uniformly in \(\Lambda>0\), are
\[
\begin{split}
I_2(d,\Lambda)&=\frac{\pi}{2\sqrt\Lambda}-2\sqrt\pi|d|
+\frac{3\pi}{2}\sqrt\Lambda\,d^2-\frac{8\sqrt\pi}{3}\Lambda|d|^3
+O(\Lambda^{3/2}d^4),\\
I_3(d,\Lambda)&=\frac{\pi}{8\Lambda^{3/2}}-\frac{3\pi}{8\sqrt\Lambda}\,d^2
+\frac{4\sqrt\pi}{3}|d|^3+O(\sqrt\Lambda\,d^4).
\end{split}
\]
To see all constants without assuming termwise analytic differentiation, write \(f_m(c)=c^{1/2}(c+\Lambda)^{-m}\). For \(I_2\), extract \(c^{-3/2}(e^{-d^2c}-1)\), whose integral is \(-2\sqrt\pi|d|\). The finite regular coefficient follows by integrating \(c[c^{-3/2}-f_2(c)]\), which is \((3\pi/2)\sqrt\Lambda\) by a two-term Beta integral. The next nonanalytic term comes from \(-2\Lambda c^{-5/2}(e^{-d^2c}-1+d^2 c)\) with integral \(-2\Lambda\Gamma(-3/2)|d|^3\). The remainder is controlled by \(d^4\int c^2|f_2(c)-c^{-3/2}+2\Lambda c^{-5/2}|dc\), finite by the c→0 and infinity power bounds and scaling as \(\Lambda^{3/2}\). For \(I_3\) first take its finite c moment for the regular d² coefficient, then extract \(c^{-5/2}(e^{-d^2c}-1+d^2c)\); the difference has integrable weighted c² moment scaling as \(\sqrt\Lambda\). Finally \(\Gamma(-3/2)=4\sqrt\pi/3\). These operations apply to the already oriented physical group before w testing.

Consequently
\[
\mathcal D_F(w)=S_F(w)+J_1(w)|d|+J_3(w)|d|^3+O(d^4)
\]
locally, where \(S_F\) is the smooth part from the displayed constant and d² terms, and
\[
J_1(w)=-2\sqrt\pi P_0\langle z_\Sigma\rangle_w,\qquad
J_3(w)=\frac{8\sqrt\pi}{3}P_0\langle Pz_b-(g_L+2\beta)z_\Sigma\rangle_w.
\]
The prior support separation supplies uniform positive lower bounds on all remaining non-c residual moduli near w=A. Thus every smooth w derivative on the Gaussian gives only a conductance polynomial against a fixed exponential. The remaining zero-conductance bounds are unchanged from the leading-cusp proof; indeed the new error factors \(\Lambda^{3/2}\) and \(\sqrt\Lambda\) are softer. This makes \(S_F,J_1,J_3\) smooth and the stated integrated \(O(d^4)\) genuine for the fixed F. Without support separation this argument would not preclude extra shared-anchor scaling regions. In particular \(J_1(A)=-2V_F/A^2\) with \(V_F=\int V_{-,A}(u)F(u)du>0\).

A convergent closed expression for the second cusp-sensitive coefficient is
\[
J_*=\frac12 J_1''(A)+J_3(A)
=P_0\sqrt\pi\left\langle
-z_\Sigma[\mathcal L^2-2(j+g_L)]+2\sigma_e\mathcal L
+\tfrac83[Pz_b-(g_L+2\beta)z_\Sigma]
\right\rangle_{A},\quad
\mathcal L=2\sigma_e j z_e-4Ag_L.
\]
This differentiates the Gaussian and its affine residual \(z_\Sigma=A-\sigma_e w\) before setting w=A; in particular the \(2\sigma_e\mathcal L\) term accounts for the first derivative of that residual. Taking only the cubic Gamma term would miss the curvature of the leading cusp.

## A compact filter that isolates both contact coefficients

Define an even compact continuous test \(\psi_2\) by
\[
\psi_2(x)=x^2(1-x^2)(x^4-10x^2/11+5/33)\quad (|x|\le1),\qquad \psi_2=0\ \text{outside}.
\]
Its ordinary moments at degrees 0 and 2 are zero and \(\psi_2(0)=0\); its absolute first and third moments are \(-1/1980\) and \(+1/1980\). Form the compatible odd source \(G_\epsilon(w)=\psi_2((w-A)/\epsilon)-\psi_2((w+A)/\epsilon)\). The c atom vanishes by the centered zero, b/S1 and other atoms by \(F(A)=0\), the other pairs by the earlier structural table, so the whole amplitude tests this actual w-pair density. Oddness of the density doubles the positive bump. Ordinary even powers through degree two are annihilated, and odd powers integrate zero by parity of the bump, including the linear variation of \(J_1\). It follows that
\[
\boxed{\quad
K_{\mathrm{only}\ c=N}[F,G_\epsilon]
=-\frac{J_1(A)}{990}\epsilon^2+\frac{J_*}{990}\epsilon^4+O(\epsilon^5).
\quad}
\]
These are both contact-sensitive coefficients: the \(\epsilon^4\) coefficient is not an ordinary Taylor moment of any smooth density. This choice of bump is intentionally different from the earlier one-moment filter. In the complementary only-z-ear-N assignment the entire amplitude, including both coefficients, is exactly the negative for the same F and G (surviving segment and c return signs reverse, other groups still vanish).

## Definite nonzero second coefficient for far-supported profiles

The exact integral \(J_*\) need not have a universal sign for every separated F. It does have a rigorous sign for a class of such profiles: if F is supported sufficiently far from the origin, then \(J_*<0\) (while \(-J_1(A)>0\)). To see this let \(j_1(u),j_*(u)\) denote the local u kernels after removing F from the expressions. In the limit \(|u|\to\infty\), after setting w=A, scale \(g_b,g_e,g_X,g_Y\) by \(u^{-2}\), leaving \(g_L\) at its fixed Gamma law of shape 3/2 and rate \(4A^2\). All four other squared residuals divided by \(u^2\) tend to one, their Gaussian moments are uniformly dominated by \(e^{-c\sum g_i^{\rm scaled}}\) for \(|u|>2A\), and \(z_Xz_Y/u^2\to\sigma_x\sigma_y\), which cancels their two image weights. The factor \(S^{-2}\) after scaling has an integrable shape-four radial singularity. These facts justify taking the limit of the scaled kernels with the listed polynomial factors. Terms involving \(jz_e,\ Pz_b,\ j,\beta\) in the \(J_*\) bracket tend to zero (at worst O(1/|u|) after fixed normalized factors); \(\mathcal L\) tends to \(-4Ag_L\). The remaining radial factor is common and strictly positive.

Under the \(g_L\) law, \(E[g_L]=3/(8A^2)\) and \(E[g_L^2]=15/(64A^4)\). For e image \(\sigma=\pm1\), \(z_\Sigma=A(1-\sigma)\) at w=A. The surviving average of the \(J_*\) bracket equals
\[
-4z_\Sigma/A^2-3\sigma/A,
\]
namely \(-3/A\) for direct and \(-5/A\) for reflected. With their D image weights +,-, the sum is \(2/A\). The \(J_1\) bracket has e-weighted sum \(-2A\), accompanied by its prefactor \(-2\sqrt\pi P_0\), whereas \(J_*\) has \(\sqrt\pi P_0\). Thus
\[
\frac{j_*(u)}{j_1(u)}\longrightarrow\frac1{2A^2}.
\]
Equivalently the known V density tail gives \(j_1(u)\sim-\pi^2/(12A u^2)\) and the new second local kernel has \(j_*(u)\sim-\pi^2/(24A^3u^2)\). The sign conclusion holds for every nonzero nonnegative even F supported beyond a sufficiently large fixed radius (scalable with A). No explicit minimal radius is claimed. The \(\epsilon^4\) term is then proved strictly negative in c-only and positive under the z-only sign reflection. This is a second finite coefficient of the full contact-sensitive amplitude, not a numerical estimate at an isolated profile.


For comparison the original one-null-moment bump \(\psi=x^2(1-x^2)(x^2-3/7)\) has exact second coefficient \((32/2205)S_F''(A)\) at order \(\epsilon^3\), with \(S_F\) given explicitly by inserting the constant and d² parts of I2 and I3 into the finite conductance formula above. At order \(\epsilon^4\) its coefficient is \(J_*/35\), since \(\int|x|^3\psi(x)\,dx=1/70\). The new double-null filter is preferable for a second *contact-sensitive* coefficient because the smooth-background term is removed rather than assigned a sign.
