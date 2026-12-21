# Finite physical δ⁷ collision term at the balanced unequal-disk radius

Canonical mixed \(K_5\), actual hyperbolic site and moving weights, true angular deficit \(1-J\), two centered geodesic disks of radii \(\delta a,\delta b\) at the labeled sites \(y,u\). This constructs the finite local \(\delta^7\) coefficient also at \(a=\rho_*,b=1\), the exact zero of the previous logarithmic cubic. It does not determine its sign or change the global period enclosure.

## 1. Exact third finite angular coefficient as a regularized scalar integral

For physical \(m,n\) put \(\epsilon=1-n\), \(\lambda=(1-m)/\epsilon\in[0,1]\),
\(c=1-\lambda/2\) and
\[
 H_\lambda(x)=\frac{\lambda^2}{2(1+\sqrt{1+\lambda x})^2(1+x)},\quad
 h_0=\lambda^2/8,\quad h_1=-h_0(1+\lambda/2).
\]
The exact angular remainder in \((1-J)/\epsilon\) after subtracting the elementary branch is \(\frac12\int_0^\infty H_\lambda(x)(1+\epsilon/x)^{-3/2}dx\).
Define the absolutely convergent integral
\[
 D_\lambda=\int_0^\infty
 \frac{H_\lambda(x)-(h_0+h_1x){\bf1}_{x\le1}}{x^2}\,dx .
\]
It is continuous in \(\lambda\), uniformly dominated: the numerator is \(O(x^2)\) on \(0<x\le1\) and \(O(1/x)\) for \(x\ge1\). It has a compact chart \(x=t/(1-t)\), split at \(t=1/2\); no finite-part distribution is meant by this ordinary subtracted integral.

The third finite angular coefficient as a function of \(\lambda\) is
\[
 H_3(\lambda)=c\left(\frac{15}{8}\log2-\frac{47}{32}\right)
 +\frac12\left[-\frac{15}{8}h_0+
       \left(\frac{15}{4}\log2-\frac{47}{16}\right)h_1
          +\frac{15}{8}D_\lambda\right].
\]
For a direct check, abbreviate \(k_\epsilon(x)=(1+\epsilon/x)^{-3/2}\). The first two step integrals have exact expansions
\[
\begin{split}
 \int_0^1(k_\epsilon-1)dx
 &=\epsilon[-\tfrac32\log(1/\epsilon)+\tfrac52-3\log2]
             -\tfrac{15}{8}\epsilon^2+O(\epsilon^3),\\
 \int_0^1x(k_\epsilon-1+3\epsilon/(2x))dx
 &=\epsilon^2[\tfrac{15}{8}\log(1/\epsilon)
                       +\tfrac{15}{4}\log2-\tfrac{47}{16}]
     +O(\epsilon^3).
\end{split}
\]
For the second, substitute \(x=\epsilon u\), \(t=\sqrt{u/(1+u)}\); an antiderivative of
\(\{u((u/(1+u))^{3/2}-1)+3/2\}\,du\) is
\[
 -2t+\frac{9t+8}{4(1+t)^2}+\frac{15}{8}\log\frac{1+t}{1-t}.
\]
The first identity follows analogously by its previous antiderivative plus the \(15/(8u^2)\) term in its large-\(u\) integrand. After removing the two steps from \(H\), the remaining kernel's second Taylor coefficient integrates exactly to \(15D_\lambda/8\); its third-order error is \(O(\epsilon^3(1+\log(1/\epsilon)))\) by splitting at \(\epsilon,1\) and using the uniform \(O(x^2)\) residual at zero. Finally the elementary branch's finite coefficient at \(\epsilon^3\) is \(c(15\log2/8-47/32)\) by expanding \(\operatorname{atanh}\sqrt{1-\epsilon}\). This proves the formula with uniform remainder \(O(\epsilon^4(1+\log(1/\epsilon)))\) in the deficit after retaining its third finite and logarithmic terms.

## 2. One finite compact tube formula

For tangent variables \(A\in a\mathbb D,\ B\in b\mathbb D\), let
\(r=|A|,\ s=|B|,\ T=r+s,\ d=|A-B|,\ L=T+d\), and
\(\lambda_0=2d/L\). Define the first finite physical term
\[
 U(T,d)=L F(\lambda_0)-\frac T2\log L .
\]
At \(L=0\) use continuous zero limits. Let \(P(\alpha,\beta)\) be the already verified cubic angular log polynomial in \(\alpha=1-m,\ \beta=1-n\):
\[
 P=\frac{\beta}2-\frac{\alpha}4+\frac34\beta^2-\frac38\alpha\beta
       -\frac3{32}\alpha^2+\frac{15}{16}\beta^3-\frac{15}{32}\alpha\beta^2
       -\frac{15}{128}\alpha^2\beta-\frac{15}{256}\alpha^3 .
\]
The finite flat moving-plus-angular term \(\Gamma(T,d)\) is the following explicit Taylor coefficient. For \(z>0\), put
\(\alpha(z)=1-e^{-2zd}\), \(\beta(z)=1-e^{-zL}\),
\(\lambda(z)=\alpha(z)/\beta(z)\). Then
\[
 \Gamma(T,d)=[z^3]\ e^{-z(T+d/2)}
 \left\{\beta(z)F(\lambda(z))+\beta(z)^2G(\lambda(z))
       +\beta(z)^3H_3(\lambda(z))
       +P(\alpha(z),\beta(z))\log\frac{z}{\beta(z)}\right\}.
\]
Here \(F,G\) are the previously audited finite functions; \([z^3]\) means the one-sided Taylor coefficient at zero after the displayed logarithmic separation. This coefficient exists uniformly on compact physical shape sets after division by the homogeneous powers with their ordinary logarithmic factors. For detail, \(\lambda(z)-\lambda_0=O(\lambda_0 zL)\) and stays comparable to \(\lambda_0>0\) when nonzero, \(\lambda=0\) remains identically zero on the repeated-site direction, \(F''(\lambda)=O(1+|\log\lambda|)\) and \(F'''(\lambda)=O(1/\lambda)\) on \(0<\lambda\le1\) by its positive residual integral. The latter follows by a change of variable \(\lambda x\) in the differentiated integral. Also \(G\) is \(C^2\) on \([0,1]\): twice differentiating its subtracted integral is bounded uniformly at both ends, since \(H_\lambda=\lambda^2 f(\lambda x)/(1+x)\) with \(f,y f',y^2f''\) bounded, and near \(x=0\) the derivatives preserve the \(O(x)\) subtraction. Finally \(H_3\) is uniformly continuous. These facts and the preceding uniform remainder give genuinely \(o(\delta^7)\) after integration and inclusion of the finite term.

Define the compact-kernel curvature correction by
\[
 {\cal X}(T,d,A,B)=
  -\frac{T-d}{2L}\,
      R(\lambda_0)\,\frac{|A\wedge B|^2}{6d},
 \qquad
 R(\lambda)=\int_0^1\left(1+\frac{\lambda t}{1-t}\right)^{-1/2}dt .
\]
Take the continuous zero limit wherever \(d=0\), using \(|A\wedge B|\le|A|\,d\). Indeed the exact derivative at fixed \(T\) from the curvature proof has, after scaling the three distances by \(\delta\), the limit \(-(T-d)R(\lambda_0)/(2L)\). To see this, the change \(x=\epsilon\eta\), \(\eta=v^2/(1-v^2)\), transforms its integral into
\[
 \epsilon\!\int_0^1
 \frac{\eta(1+\eta)}{\sqrt{1+(1-m)\eta}(1+\epsilon\eta)^2}\,dv
 =\frac12\int_0^\infty
       \frac{\sqrt{x/(x+\epsilon)}}{\sqrt{1+\lambda x}(1+x)^2}dx ;
\]
dominated convergence applies including \(\lambda_0=0\). The hyperbolic cosine law gives
\[
 h_{yu}^{\rm hyp}=\delta d+\delta^3 |A\wedge B|^2/(6d)+O(\delta^5 d)
\]
uniformly; to control near \(d=0\), first expand
\(\cosh h-1=\cosh(\delta(r-s))-1+\sinh(\delta r)\sinh(\delta s)(1-\cos\varphi)\), whose two summands are bounded by \(C\delta^2d^2\). The fourth term of \(h^2\) is \(+\delta^4|A\wedge B|^2/3\); the remaining terms are \(O(\delta^6d^2)\). The derivative of the extra moving factor contributes zero in the scale limit to this curvature term (the deficit itself tends to zero). The geometric difference is therefore \(\delta^3{\cal X}+o(\delta^3)\) before the area factor. The uniform derivative bound and \(|A\wedge B|\le|A|d\) justify integrated dominated convergence.

## 3. The center-integrated profile correction needs no new center moment

After common angular rotation and reflection of \(A,B\) in the two disks, the second Taylor profile times area factor is
\[
 {\cal W}_2(A,B)
 =\frac{r^2+s^2}{6}
   +\frac{S_y r^2+S_u s^2}{4}
   +\frac{S_{yu}}2 A\cdot B,\qquad
 S_y=-409/196,\quad S_u=-121/196,\quad S_{yu}=19/28.
\]
The first term is hyperbolic area; the separate profile Hessian traces reuse the diagonal center averages. Unlike the prior logarithm, the finite \(U(T,d)\) depends on the relative angle. Therefore the mixed gradient term must be kept: averaging the product \((\nabla\log w_y\cdot A)(\nabla\log w_u\cdot B)\) over common rotations yields one half of the dot-product contraction plus an antisymmetric term; reflection kills only the latter. The surviving center expectation is \(\langle\nabla\log w_y\cdot\nabla\log w_u\rangle_0=19/28\), from the same cutoff Busemann contractions:
\[
 \frac{49}{4}
 -2\left[\frac72\frac{36}{49}+5\frac9{14}\right]=\frac{19}{28}.
\]
All first-order site terms vanish by simultaneous central reflection, and uniform bounds on Busemann derivatives control the higher Taylor error relative to the finite \(I_0\).

Thus the centered, integrated, actual canonical physical finite \(\delta^7\) term has coefficient \(128\sqrt\pi I_0\) times the regularized compact shape integral
\[
 \boxed{
 \int_{a\mathbb D\times b\mathbb D}
 \big[\Gamma(T,d)+{\cal X}(T,d,A,B)+{\cal W}_2(A,B)U(T,d)\big]\,
     d^2A\,d^2B .}
\]
All relative integrals are over compact domains, with the scalar residual \(D_\lambda\) compactified as above and the explicitly controlled log limits at zero. At the previously certified balanced ratio \(a=\rho_*,b=1\), the actual \(\delta^7\log(1/\delta)\) coefficient is exactly zero; the displayed integral is the finite coefficient remaining after the known lower-order terms. No sign or arithmetic class is inferred for this integral, and no center information beyond \(I_0\) is required.

