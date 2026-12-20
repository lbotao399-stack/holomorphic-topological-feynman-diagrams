# Simultaneous x/y low momenta: additive logarithm, nonzero mixed homogeneous shape

Use the same nonparallel rank-four all-D graph and exact five-profile structural formula. Scale A to one, first keeping junction and z-ear profiles constant. Let \(S(k,\ell)=\mathcal S_1[1,\cos(kx),\cos(\ell y)]\), and
\[
\Delta S(k,\ell)=S(k,\ell)-S(k,0)-S(0,\ell)+S(0,0).
\]
For \(t\downarrow0\) and nonnegative compact direction sets,
\[
\Delta S(t\alpha,t\beta)=t\,\mathcal M(\alpha,\beta)+o(t)
\]
uniformly, with an exact compact angular representation below. In particular \(\Delta S\) has no term of degree \(t\log(1/t)\). The one-ear logarithms are additive in the full amplitude:
\[
K(t\alpha,t\beta)=-\frac{16\pi^2}{9}
+\frac{2\pi^3}{15}(\alpha+\beta)t\log(1/t)+O(t)
\]
uniformly for bounded directions (momenta here dimensionless, and \(0\log0=0\)). This does **not** mean the amplitude separates at next order: the axis-subtracted full amplitude is \(-8t\,\mathcal M+o(t)\), and
\[
\mathcal M(1,\beta)=\frac{\pi^3}{60}\,\beta\log(1/\beta)+O(\beta),\qquad \beta\downarrow0 .
\]
Thus a genuine mixed homogeneous term survives and is strictly nonzero in an open angular region. This is a two-ear result for the actual global positive-height amplitude, not a local contact or weighted test. No full coefficient of the un-subtracted O(t) term on the axes is required.

## Exact mixed integrand and its scaling

Start from the four-variable reduced star in NONPARALLEL_RANK4_FIVE_PROFILE_STRUCTURAL_FORMULA.md, with integrand
\[
\frac{\pi^2/16}{(D_+^*D_-^*)^{3/2}}\left[
h(s+\eta)\mathcal A_k\mathcal A_\ell
-\frac{h^2(s+\eta)^2}{2}(\mathcal B_k\mathcal A_\ell+\mathcal A_k\mathcal B_\ell)
+\frac{h^3(s+\eta)^3}{6}\mathcal B_k\mathcal B_\ell
\right]
\]
in \(du\,dh\,ds\,d\eta\). The arguments are s on the x-ear and \(\eta\) on y. The exact axis-subtracted integrand replaces each \(\mathcal A\) in this expression by its **single-source difference** \(\mathcal A_\nu-\mathcal A_0\); \(\mathcal B_0=0\) already. This is simple bilinearity, without subtracting time asymptotics.

Take \(u>0\) and double by evenness. Set \(u=U/t,\ h=H/t^2\) and polar variables \(U=\rho x,\ H=\rho^2(1-x^2)\), \(0<x<1,\ \rho>0\); the Jacobian \(dU\,dH=2\rho^2\,d\rho\,dx\). At fixed \(U>0,H\), \(t\,d_\tau=t-\tau U\), \(t^2 D_\tau^*=(t-\tau U)^2+H\), and \(t m_\tau=t(1-s)+\tau s U\), so the scaled ordinary ear difference tends to \(-2x D_\alpha\) and \(t^{-2}\mathcal B_{t\alpha}\) tends to \((\alpha/\rho)E_\alpha\), where
\[
C_\alpha=e^{-\alpha\sqrt{s(1-s)}\,\rho}\cos(\alpha s x\rho),\qquad
D_\alpha=C_\alpha-1,\qquad
E_\alpha=e^{-\alpha\sqrt{s(1-s)}\,\rho}\sin(\alpha s x\rho).
\]
Use s for \(\alpha\), \(\eta\) for \(\beta\) throughout. The t power from the h/u Jacobian and the denominator times the bracket is exactly one. Thus the limit is
\[
\begin{split}
\mathcal M={}&\frac{\pi^2}{4}\int_0^1dx\int_0^1 ds\,d\eta\int_0^\infty d\rho
\left[
\frac{4x^2(1-x^2)(s+\eta)}{\rho^2} D_\alpha D_\beta
+\frac{x(1-x^2)^2(s+\eta)^2}{\rho}
   (\alpha E_\alpha D_\beta+\beta E_\beta D_\alpha)\right.\\[-3pt]
&\hspace{155pt}\left.
+\frac{\alpha\beta(1-x^2)^3(s+\eta)^3}{6} E_\alpha E_\beta
\right].
\end{split}
\]
In particular the two derivative-source contributions must be kept with their indicated signs; the mixed shape is not just the positive ordinary-mode product.

## Uniform convergence on compact direction sets

First delete the compact physical interval \(|u|\le2\), which gives \(o(t)\) uniformly. For bounded u the ordinary difference in each A-slot costs \(C t(1+h)^{1/2}\) relative to its bounded Gaussian cosine prefactor (and the cosine change is \(O(t^2)\)), while each B slot costs \(C t^2/\sqrt{D_\tau^*}\) with its split damping. Near h=0 and either shifted anchor the same h numerator powers as in the earlier star proof give integrable \(h^{-1/2},1,h^{1/2}\) bounds for zero, one, two B slots. At large h, each A prefactor from its bounded \(|d_\tau|/\sqrt{D_\tau^*}\) supplies \(O(h^{-1/2})\). The two-A difference term is \(O(t^2 h^{-2})\); the one-B mixed term is \(O(t^3 h^{-3/2})\). For the two-B term, after split averaging its additional factor is bounded by
\(\min(t^2,h^{-1})^2\) up to fixed compact-direction constants, multiplied by \(h^{-1}\). Its integrated bound is \(O(t^4[1+\log(1/t)])\). All are \(o(t)\) on the bounded spatial interval.

For \(U\ge2t\), \((t-\tau U)^2+H\asymp\rho^2\) uniformly in both images, and \(|t(1-s)+\tau sU|\le C\rho\). The scaled single-source difference is bounded by \(C\min(1,\alpha\rho)\). The damped sine factors obey the split-integrated bound \(C/(1+\alpha^2\rho^2)\), and near zero retain an extra \(O(\alpha\rho)\) from the sine. This follows by comparing \(s(1-s)\) to the distance from its nearer endpoint and integrating the square-root variable. In particular
\[
\frac{\alpha}{1+\alpha^2\rho^2}\le \frac{1}{2\rho}
\]
uniformly down to \(\alpha=0\), with the corresponding scaled B term simply absent at zero. These bounds give a single integrable bound in \(\rho\) after splitting/averaging s,\(\eta\): at infinity each of the three mixed terms is \(O(\rho^{-2})\); at zero the ordinary term is \(O(1)\), the one-B term \(O(\rho)\), the two-B term \(O(\rho^2)\). The x weights are bounded and cause no denominator singularity. Pointwise at every \(U>0,H\), the elementary convergence is uniform over compact \((\alpha,\beta)\); one can take the sup of the integrated error over that compact and apply the same domination to it. This proves the asserted uniform limit and continuity of \(\mathcal M\), including the exact zero axes.

Alternatively, integrating the radial variable explicitly gives a compact three-variable angular integral. For \(a,b,c,d\ge0\) put
\(C_{a,b}=e^{-a\rho}\cos(b\rho)\), \(E_{a,b}=e^{-a\rho}\sin(b\rho)\); here \((a,b)=(\alpha\sqrt{s(1-s)},\alpha sx)\), \((c,d)=(\beta\sqrt{\eta(1-\eta)},\beta\eta x)\). The three radial kernels in order are
\[
\begin{aligned}
\int_0^\infty (C_{a,b}-1)(C_{c,d}-1)\,\frac{d\rho}{\rho^2}
&=\tfrac12\operatorname{Re}[\Phi(\lambda,\mu)+\Phi(\lambda,\overline\mu)],
\\
\Phi(\lambda,\mu)&=(\lambda+\mu)\log(\lambda+\mu)-\lambda\log\lambda-\mu\log\mu,\quad
\lambda=a-ib,\quad\mu=c-id,\\
\int_0^\infty E_{a,b}(C_{c,d}-1)\,\frac{d\rho}{\rho}
&=\tfrac12\left[\arctan\frac{b+d}{a+c}+\arctan\frac{b-d}{a+c}\right]-\arctan\frac ba,\\
\int_0^\infty E_{a,b}E_{c,d}\,d\rho
&=\tfrac12\left[
 \frac{a+c}{(a+c)^2+(b-d)^2}-\frac{a+c}{(a+c)^2+(b+d)^2}
 \right].
\end{aligned}
\]
These apply on interior split coordinates with \(\alpha,\beta>0\); endpoint cases are understood through the already proved integral domination, not separate singular assignments. Derive the first by differentiating in \(\lambda\) the exponentially damped difference integral and fixing \(\Phi(0,\mu)=0\); the others are elementary Laplace sine/cosine transforms. This is an exact angular specification of the homogeneous shape, with no remaining normal-position/Fourier integration.

## Strict non-cancellation near an axis

Fix \(\alpha=1\) and let \(\beta\to0^+\). On \(1<\rho<1/\beta\) the ordinary term is
\[
D_1D_\beta=(1-C_1)(1-C_\beta)
=(1-C_1)\big[\beta\sqrt{\eta(1-\eta)}\,\rho+O(\beta^2\rho^2)\big].
\]
Replacing \(1-C_1\) by 1 in the first term costs \(O(\beta)\), since its s-averaged error is \(O((1+\rho^2)^{-1})\). The quadratic error integrates to \(O(\beta)\), as do the ordinary parts below 1 or above \(1/\beta\) by the same bounds. The log coefficient is exactly
\[
\pi^2\int_0^1 x^2(1-x^2)dx\int_0^1ds\,d\eta\,(s+\eta)\sqrt{\eta(1-\eta)}
=\pi^2\frac2{15}\frac\pi8=\frac{\pi^3}{60}.
\]
The single-B term with E on the \(\alpha=1\) slot costs \(O(\beta)\): use its \((1+\rho^2)^{-1}\) averaged damping at large \(\rho\) and the \(\min(1,\beta\rho)\) other difference. That with E on the small \(\beta\) slot has integrated envelope \(C\beta\,\min(\beta\rho,(1+\beta^2\rho^2)^{-1})/\rho\), again \(O(\beta)\). The double-B term is \(O(\beta)\) by just the fixed-source split damping and bounded small-source sine. Thus the ordinary log coefficient cannot be canceled by the derivative-source slots; this proves the strictly positive leading angular asymptotic.

In the full graph, the other corner terms in an x/y double difference cost \(O(t^2)\) (return factors differ by \(O(t)\) and collapsed cosines by \(O(t^2)\)). The actual mixed coefficient is therefore \(-8\mathcal M\) universally at q,r=0 and p=0. The same formula with fixed q,r multiples has prefactor \(-8\cos(Aq)U(Ar)\). The additive logarithm follows by adding the two exact single-axis log laws and using the uniform \(O(t)\) mixed bound. There is no claim that the un-subtracted degree-t axis remainder is already evaluated. If \(pA=t\gamma\) one may insert \(\cos(\gamma\rho x)\) in the scaled M integral by the same domination; for fixed nonzero p the full mixed star divided by t instead tends to zero by Riemann–Lebesgue against its L1 limiting scaled density. These are statements about the x/y *axis-subtracted* variation, not the whole frequency plane.


### Named nonzero mixed direction

The near-axis remainder can be bounded with deliberately loose explicit constants. Write \(B_\alpha(\rho)=\int_0^1 e^{-\alpha\sqrt{s(1-s)}\rho}\,ds\); \(B_1(\rho)\le\min(1,8/\rho^2)\) by each endpoint substitution \(s\mapsto\sqrt{s/2}\). For \(0<\beta\le1\), \(|D_\beta|\le\min(2,2\beta\rho)\), and
\[
\left|1-C_\beta-\beta\sqrt{\eta(1-\eta)}\rho\right|\le(\beta\rho)^2
\]
on \(1\le\rho\le1/\beta\) (in fact globally by the two elementary Taylor remainder bounds). Below 1 or above \(1/\beta\), the \(D_1D_\beta/\rho^2\) integral costs at most \(4\beta\) on each side before the split weight. In the middle the Taylor error costs at most \(2\beta\) before the split weight, and replacing \(C_1\) by zero in the linear term costs at most \(4\beta\) after its split weight, thanks to \(\int_1^\infty 8\rho^{-3}d\rho=4\). Including the prefactors and \(s+\eta\le2\), these give an ordinary error below \(52\beta\).

For the two single-B terms, use the factor \((\pi^2/4)\int_0^1 x(1-x^2)^2dx=\pi^2/24<2/3\) and \((s+\eta)^2\le4\). The raw first single-B radial bound, on \(0<\rho<1,\ 1<\rho<1/\beta,\ \rho>1/\beta\), is at most \((1+16+8)\beta\) by \(\sin b\rho\le \min(1,|b|\rho)\), \(B_1\), and the difference bound. The second raw bound is at most \(10\beta\) by splitting at \(1/\beta\) and using \(\min(\beta\rho,8/(\beta\rho)^2)\). Their final contributions are below \(67\beta,27\beta\). The double-B term is below \(48\beta\), using \(\beta\int B_1\le9\beta\) and the rough prefactor \(16/3\). Thus the total remainder is below \(210\beta\). In particular the exact named direction \((\alpha,\beta)=(1,2^{-2000})\) has \(\log(1/\beta)>1000\) and \(\pi^3/60>0.45\), so \(\mathcal M(1,2^{-2000})>240\,2^{-2000}>0\). The large exponents are a loose error-budget choice, not a requirement on the mixed physics. This verifies a nonzero homogeneous coefficient on a fixed explicit ray without numerical quadrature or an extrapolated power law.
