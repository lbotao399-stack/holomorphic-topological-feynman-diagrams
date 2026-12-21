# Opposite physical boundary: finite angular part has sharp Taylor radius π

Canonical mixed \(K_5\), true angular deficit with its physical moving exponential. Put \(T=h_{xy}+h_{xu}\) and \(d=h_{yu}\). This note treats the saturated physical ray \(T=d\), and gives a justified comparison to intermediate rays. It does not claim a full integrated period or tube expansion.

## Exact finite/log pair on the saturated ray

Write \(m=e^{-2d}\), \(n=m\). Define for \(0<z<1\) the complete elliptic integrals
\[
 {\bf K}(z)=\int_0^{\pi/2}(1-z\sin^2\theta)^{-1/2}d\theta,\quad
 {\bf E}(z)=\int_0^{\pi/2}(1-z\sin^2\theta)^{1/2}d\theta,
 \quad Q(z)={\bf E}(z)-(1-z){\bf K}(z).
\]
The exact physical deficit and its single-log multiplier are
\[
 D(d)=e^{-3d/2}-e^{d/2}Q(e^{-2d}),\qquad
 C(d)=\frac{e^{d/2}}{\pi}\,Q(1-e^{-2d}).
\]
For the first identity, substitute \(v=\sin\theta\) in \(J(m,m)\) to obtain \(Q(m)/m\), then use moving factor \(m^{3/4}\). For the second, on \(a=b=1-m\) the previously established coefficient series is
\(B(b,1)=(b/4)\,{}_2F_1(3/2,3/2;2;b)\). This equals \(2b{\bf K}'(b)/\pi=Q(b)/[\pi(1-b)]\); the first equality follows from the elementary binomial series for \({\bf K}\), and the second by differentiating the integral and integrating by parts. Multiplying by \(m^{3/4}\) proves the stated \(C\). In particular \(C(d)=d/2+O(d^2)\) at zero. The finite part is \({\cal A}(d)=D(d)+C(d)\log d\), with branch of \(\log d\) real on the positive ray.

## Sharp singularities at the first nonzero imaginary winding

Differentiation gives \(Q'(m)={\bf K}(m)/2\), then
\[
 Q''(m)=\frac{Q(m)}{4m(1-m)} .
\]
This ODE is symmetric in \(m,1-m\), with only finite singularities \(0,1\). At \(m=0\), the analytic solution \(Q(m)\) has expansion
\(Q(m)=(\pi m/4)(1+m/8+O(m^2))\).
The other solution, \(Q(1-m)\) normalized to value \(1\) at \(m=0\), satisfies the exact local connection formula
\[
 Q(1-m)=\text{holomorphic function of }m+\frac1\pi Q(m)\log m.
\]
To check the normalization and log coefficient without assuming a connection identity, use reduction of order \(Q(m)\int Q(m)^{-2}dm\). The integrand has expansion \((16/\pi^2)[m^{-2}-m^{-1}/4+O(1)]\). Multiplying this second solution by \(-\pi/4\) gives constant \(1\) and log term \(Q(m)\log m/\pi\). The actual complementary solution has constant \(1\) because \({\bf E}(1)=1\) and \((1-z){\bf K}(z)\to0\) as \(z\uparrow1\); adding any analytic \(Q(m)\) does not change the log coefficient. Thus the clockwise monodromy about zero is exactly \(Q(1-m)\mapsto Q(1-m)-2iQ(m)\).

In the open disk \(|d|<\pi\), the exponential \(m\) is never zero and only reaches \(1\) at \(d=0\). The analytic solutions can be continued on its punctured disk by the ODE, and their only loop is a winding about zero in the \(d\)-coordinate. There \(C(d)\) is analytic and the accepted local single-log decomposition has log multiplier exactly \(C\). It follows that \({\cal A}\) is single-valued and holomorphic on the whole open disk, including zero.

Now continue through the half-plane \(\Re d>0\) along \(d=\epsilon+it\), \(\epsilon>0\), \(0\le t\le\pi\). The image \(m=e^{-2\epsilon-2it}\) winds clockwise once around zero without enclosing one. The analytic \(Q(m)\) branch is unchanged, while the complementary branch gains the exact term above. Both exponential prefactors gain a factor \(i\). Thus near \(d_0=i\pi\), with \(\epsilon=d-d_0\) in the right half-ray, the continued functions are exactly
\[
 D_* = iD(\epsilon),\qquad
 C_* = iC(\epsilon)+\frac2\pi\big(e^{-3\epsilon/2}-D(\epsilon)\big).
\]
Consequently the finite part near \(d_0\) is a holomorphic expression plus
\([i-(2/\pi)\log(d_0+\epsilon)]D(\epsilon)\).
This multiplying factor has limiting value \(-(2/\pi)\log\pi\ne0\), since the continued \(\log(i\pi)=\log\pi+i\pi/2\). The actual \(D(\epsilon)\) has nonzero singular term \(-(\epsilon/2)\log\epsilon\). The finite part therefore has a nonzero coefficient \((\log\pi)/\pi\) on \(\epsilon\log\epsilon\). This proves a genuine singularity and the **sharp radius \(\pi\)**; the conjugate one occurs at \(-i\pi\). The exact repeated-site ray \(d=0\) instead has sharp radius \(2\pi\) in \(T\), so the two physical boundaries differ.

## Intermediate fixed rays: justified lower radius and the candidate endpoint

Let \(d=\kappa T\) with fixed \(0<\kappa<1\), \(a=1-m\), \(b=1-n\) and \(R_\kappa=2\pi/(1+\kappa)\). In the complex \(u\)-plane representation the moving points are the branch points \(0,-a,-1,\infty\) and pole \(-b\). Apart from the origin in \(T\), the first possible degeneracies are \(a=0\) at \(\pi i/\kappa\), \(b=0\) at \(2\pi i/(1+\kappa)\), and \(a=b\) at \(2\pi i/(1-\kappa)\), along with their multiples and conjugates. Neither \(a=1\) nor \(b=1\) occurs at finite \(T\). Thus on the punctured disk of radius \(R_\kappa\) all nonorigin configurations are noncolliding. The angular integral and the log residue may be analytically continued along all paths there: choose contours/deformed relative paths avoiding moving poles and branch points, locally fixed away from their endpoints, with the algebraic integrable behavior at \(0,\infty\) controlled in fixed local coordinates. On any compact noncolliding path this gives the required analytic continuation by finitely many such neighborhoods. The local, analytic-in-\(\lambda\) single-log decomposition applies at the origin since now \(\lambda\to2\kappa/(1+\kappa)>0\); it cancels the only disk loop. Hence the finite part has Taylor radius at least \(R_\kappa\).

At the candidate endpoint \(T_0=iR_\kappa\) along \(\Re T>0\) one has \(n\to1\), \(m\to m_0=e^{-4\pi i\kappa/(1+\kappa)}\ne1\). The actual angular integral has a square-root cusp there:
\[
 J(m,n)=J(m,1)-\frac{\pi}{2}\sqrt{1-m}\sqrt{1-n}+O(1-n),
\]
with roots continued from the right-hand approach. This is seen exactly after setting \(x=1-v^2\):
\[
 J(m,n)=\frac12\int_0^1
 \frac{\sqrt{x}\sqrt{a+(1-a)x}}
      {(b+(1-b)x)\sqrt{1-x}}\,dx .
\]
Near \(x=0\), replace its smooth numerator factor beyond \(\sqrt x\) by \(\sqrt a\); the residual has \(O(b)\) change from \(b=0\). The elementary cutoff integral of \(\sqrt x/(b+(1-b)x)\) has singular contribution \(-\pi\sqrt b\). Thus the true \(D\) is nonanalytic at the candidate endpoint. This does **not**, by itself, prove sharp radius for the *finite part* on generic intermediate rays, because analytic continuation of its log multiplier could also carry a square-root piece there. No generic cancellation or lack thereof is assumed here. On the saturated ray that issue is settled by the explicit monodromy above.

