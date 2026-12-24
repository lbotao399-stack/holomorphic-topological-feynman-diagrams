# Exact equality-ratio radial master and the adverse ear sector

For the same original physical compensated equal-chord DN labels, this note reduces the finite actual ratio \(w=1\), without extrapolation from \(w\ge2\). It does **not** claim the sign at equality. The calculation uses \(a=-\gamma>0,\Delta=B/x>0\) and physical \(F_\theta=1+a(1/2-\theta)\).

## Radial integral closed exactly at the physical marker

Keep the normalized \(R\sim{\rm Beta}(1/2,5)\), uniform \(\theta\), and the old shape \(c=1-2Q\) (active, \(Q\sim{\rm Beta}(3/2,7/2)\)) or \(c=1-2V,z\) (mixed native joint law). For \(\eta,\tau\in\{-1,+1\}\) define
\[
d=2\big(1-\eta(1-R)c-\tau R\big),\quad
\alpha=(1-R)/z\ \text{(mixed only)},\qquad
\mu_\tau=1-\theta+\tau\theta .
\]
All statements use \(0<R,\theta<1\). The two physical marker functions are \(h(p)=\Delta\tanh(p/\Delta)\), \(H=h'\). In the radial Gamma representation, substitute \(u=Y/\sqrt\lambda\) from the independent Gaussian \(Y\) of density \(e^{-Y^2}/\sqrt\pi\). The joint radial factor is then \(e^{-\lambda(d+u^2)}d\lambda\,du/\pi\); no radial power remains because \(dY=\sqrt\lambda\,du\). The physical marker argument is
\[
p=\mu_\tau+\sqrt{\theta(1-\theta)/R}\,u .
\]
For \(j=0,1\), the radial transfer of \(\lambda^j\) is elementary:
\[
A_j(D)=\frac{j!}{D^{j+1}},\qquad
P_j(D,\alpha)=\frac{j!}{(D+\alpha)^{j+1}}
  -\frac{2\alpha(j+1)!}{(D+\alpha)^{j+2}},\qquad D=d+u^2 .
\]
The actual density is \(8/(189\pi)\) times the signed difference (active minus mixed) of the expectations over \(R,\theta,\eta,\tau\) and the respective old shapes of
\[
\int_{\mathbb R}\left[F_\theta^4 H(p)\,T_0
         -2a(1-\tau) F_\theta^3 h(p)\,T_1\right]du ,
\]
where \(T_j=A_j\) in the active chart and \(T_j=P_j\) in the mixed chart. Here the ray signs are normalized independent fair signs, hence no extra sum factor. The exact signed Wick multiplier was \((1-2\lambda\alpha)e^{-\lambda\alpha}\); its removal is not part of this formula. Absolute integrability follows from the uniform equality-ratio domination already proved in MIXED_EAR_DN_TUNED_LARGE_RATIO_SIGN_REVERSAL.md (or integrate \(|H|\le1,\ |h|\le\Delta\) against the Cauchy-type transfer; the primitive is absent for \(\tau=+\), while for \(\tau=-\) the additive \(R\) damping survives as in that proof). Thus this two-ray rational transfer is valid at the endpoint, including the low-conductance region. For example \(P_0(D,\alpha)=(D-\alpha)/(D+\alpha)^2\) and \(P_1(D,\alpha)=(D-3\alpha)/(D+\alpha)^3\) have different signs on \(D\in(\alpha,3\alpha)\); they do not admit the same multiplicative positive replacement.

## An exact obstruction to the previous positive-core pairing at equality

Before radial integration and after the normal \(\eta\) shape fold, put \(L=\lambda R\). The common weight \(\mathcal A=\mathbb E_E\cosh(2\lambda(1-R)c)-\mathbb E_P[\Phi(\lambda(1-R)/z)\cosh(2\lambda(1-R)c)]\) does not depend on \(\theta\) or \(\tau\). The paired ear alone (the derivative plus primitive, before multiplication by \(\mathcal A\)) at \(w=1\) has a rigorously adverse sector \(L\) fixed, \(\lambda\to\infty\), i.e. \(R=L/\lambda\downarrow0\). This remains adverse after integration over \(\theta\); it cannot be eliminated by a pointwise ear positivity or reflection argument.

Indeed \(\tau=+\) has mean 1 and no primitive at all. For \(\tau=-\) the mean is \(1-2\theta\), the physical Gaussian scale is \(\sqrt{\theta(1-\theta)/L}\), and the primitive coefficient is \(-4a\lambda e^{-2L}F_\theta^3\). After pairing \(\theta\) and \(1-\theta\), its angular integral is exactly
\[
-2a\lambda e^{-2L}\int_0^{1/2}
   (F_\theta^3-F_{1-\theta}^3)\,
     \overline h_L(1-2\theta)\,d\theta ,
\]
where the factor \(1/2\) is from the fair \(\tau\) average, and the overline uses that symmetric Gaussian. The integral is strictly positive for each \(L>0\): both factors are strictly positive on \(0<\theta<1/2\) by \(a>0\) and odd strictly increasing \(h\). On any fixed compact \(L\)-interval bounded away from zero it has a positive uniform lower by continuity. Meanwhile the full derivative counterpart is bounded in absolute value by \((1+a/2)^4\cosh(2L)\), independent of \(\lambda\). Hence the exact \(\theta\)-integrated ear has a strictly negative order-\(\lambda\) contribution on this finite scaled-\(R\) sector. This is why the previous proof's advantageous \((1-\epsilon)e^{x_e}\) term disappears at equality. The conclusion concerns the ear only; the total amplitude still contains its exact signed covariance/Wick weight and native law, so neither the sign nor the existence of any new zero follows from this adverse sector.

A next defensible equality-specific bound must therefore keep the separate \(P_0,P_1\) transfers, and exploit the correlated native \(V,z\) integration (or dominate the \(\lambda R=O(1)\) adverse sector by distinct positive mass). A common upper box envelope for \(\Phi\) and a phase-only positive ear approximation lose precisely the sector above.


## Eliminate the first native old-shape variable analytically as well

The \(b\)-edge integration in the four-Beta native proof can be used here before any outer boxes. Conditional on the four remaining old conductances \(c_{\rm edge},d_{\rm edge},e_{\rm edge},f_{\rm edge}\), set \(T=bK/\tau_{\rm tree}\), \(U=P/\tau_0\), \(Z=\tau_0/(4c_{\rm edge}e_{\rm edge})\). Under the normalized mixed law \(T\sim{\rm Beta}(3/2,7/2)\) independently of the remaining conductances: after \(b=(\tau_0/K)T/(1-T)\), the \(b^{3/2}\tau_{\rm tree}^{-5}\,d\log b\) factor gives \(T^{1/2}(1-T)^{5/2}dT\) times the native outer weight. Exactly \(V=(1-T)U,\ z=Z/(1-T)\). Let \(L_0=u^2+2R(1-\tau)\) and \(\alpha_0=(1-R)/Z\). The two mixed affine rates \(D+\alpha\) become
\[
L_0+(1-R)(4U+1/Z)(1-T)\quad(\eta=+),
\]
\[
L_0+4(1-R)+(1-R)(1/Z-4U)(1-T)\quad(\eta=-).
\]
The remaining Wick numerator multiplies \(\alpha=\alpha_0(1-T)\). The active \(D\) is also affine in an independent Beta variable of precisely the same shapes. Thus all these conditional integrals are elementary square-root rational functions of their two rate endpoints \(A,B\). Explicitly, for \(T\sim{\rm Beta}(3/2,7/2)\), evaluate them as arcsine expectations with polynomial weight \((128/5)\,T(1-T)^3\); multiply this by one extra \(1-T\) for the Wick term. For each monomial \(T^k\) in that polynomial and \(n\ge1\), writing \(D_1=B-A\ne0\),
\[
E_{\rm arc}\frac{T^k}{(A+D_1T)^n}
=D_1^{-k}\sum_{i=0}^k \binom{k}{i}(-A)^{k-i}
 E_{\rm arc}(A+D_1T)^{i-n}.
\]
For a nonnegative exponent expand by the exact arcsine moments \(E_{\rm arc}T^\ell=\binom{2\ell}{\ell}/4^\ell\). For exponent \(-m<0\) use
\[
E_{\rm arc}(A+D_1T)^{-m}
=\left.\frac{(-1)^{m-1}}{(m-1)!}
  \partial_s^{m-1}[(A+s)(B+s)]^{-1/2}\right|_{s=0}.
\]
The case \(A=B\) is a constant rate times the Beta mass. For numerical continuation near \(A=B\), a convergent binomial series about \((A+B)/2\) is preferable to a cancellation of divided powers. Bulk \(A,B>0\) suffices for the formula; equality on a zero-measure boundary can be handled by positive limits of each primitive fraction before taking their signed difference. This is an exact additional dimension reduction, not a standalone sign enclosure.


## Actual negative tail sector after integrating the native shape, not just the ear

Write \(b=\lambda(1-R)\) and use the exact native positive shape law, including the potentially signed \(\Phi\). Then the common shape factor has the independent exact asymptotic
\[
e^{-2b} b^{3/2}\mathcal A(b)\longrightarrow \frac4{5\sqrt\pi}>0 .
\]
In fact the mixed shape, after removal of \(e^{2b}\), is \(O(b^{-7/4})\). This gives a genuine negative **fully shape- and split-integrated** tail sector at equality: for \(\lambda\) sufficiently large and \(\lambda R\in[L_1,L_2]\) with any \(0<L_1<L_2<\infty\), the remaining \((\lambda,R)\) integrand is strictly negative. It does not give the total sign.

For the active variable \(Q\sim{\rm Beta}(3/2,7/2)\), the two scaled exponentials are \(\tfrac12 e^{-4bQ}\) and \(\tfrac12 e^{-4b(1-Q)}\). Rescale \(Q\) by \(b\) in the first and use the positive endpoint density: its leading coefficient is \(\Gamma(3/2)/(16\,{\rm B}(3/2,7/2))=4/(5\sqrt\pi)\). The second is \(O(b^{-7/2})\). For the mixed term \(|\Phi|\le1\), leaving absolute upper \(\frac12 E(e^{-4bV}+e^{-4b(1-V)})\). Recall \(V=(1-T)U\), with independent \(T\sim{\rm Beta}(3/2,7/2)\), \(0<U<1\).

Here are the explicit integrability bounds needed to control conductance degenerations. The normalized four-edge law following the conditional \(b\) integration has density
\[
\frac{3}{\pi}\,P(cdef)^{3/2}\tau_0^{-7/2}\,d\log c\,d\log d\,d\log e\,d\log f .
\]
For \(1\le p<2\), to bound \(E U^{-p}\) insert \(\tau_0^p/P^p\) and use \(P^{1-p}\le[d(L+f)]^{1-p}\), where \(L=c+e\). Write \(D_0=L+ce\) as in the native law. The \(d\) integral yields \((fD_0)^{-1}[D_0+f(1+c)]^{p-5/2}{\rm B}(5/2-p,1)\). Bound \((L+f)^{1-p}\le L^{1-p}\) and integrate \(f\), obtaining an additional factor \(D_0^{p-2}(1+c)^{-1/2}{\rm B}(1/2,2-p)\) besides \(D_0^{-1}\). Next use \(L^{1-p}\le e^{1-p}\): the \(e\) integral is a convergent Beta with parameters \(5/2-p,1/2\); it leaves the \(c\) integrand a positive constant times \(dc/(1+c)^{3-p}\). In particular \(E U^{-7/4}<\infty\). At \(p=3/2\) these successive raw integrals give \(1,\pi,2,2\), hence \(E U^{-3/2}\le12\) with the stated normalization.

Similarly \(\tau_0-P=c[f(1+e)+d(e+f)]\), so \(1-U\ge ce/D_0\) by comparing the separate \(f\) and \(d\) coefficients (for the \(d\) ratio compare its endpoints in \(f\)). Therefore \((1-U)^{-1/4}\le(1+1/c+1/e)^{1/4}\). The positive \(d,f\) integrations in the original unweighted case \(p=0\) give an outer density bounded by a constant times \((ce)^{3/2}D_0^{-2}(1+c)^{-1/2}d\log c\,d\log e\): the three positive numerator types are \(eD_0^{-3}(1+c)^{-1/2}\), \(L D_0^{-3}(1+c)^{-1/2}\) and \(D_0^{-2}(1+c)^{-3/2}\). Each is bounded using \(e,L\le D_0\). For inserting \(c^{-p_c}e^{-p_e}\), with \((p_c,p_e)=(1/4,0)\) or \((0,1/4)\), the \(e\) integral is the Beta with parameters \(3/2-p_e,1/2+p_e\); after it the \(c\) log weight is \(c^{1-p_c-p_e}(1+c)^{-2+p_e}\), integrable at both ends. Thus \(E(1-U)^{-1/4}<\infty\).

Now \(E V^{-7/4}<\infty\), since the extra \(E(1-T)^{-7/4}\) from independence is finite. Hence \(E e^{-4bV}=O(b^{-7/4})\) by the boundedness of \(s^{7/4}e^{-s}\). For the other ray split \(U\le1/2\), whose contribution is exponentially small, from \(U>1/2\), on which \(1-V=(1-U)+UT\ge(1-U)+T/2\). Independence, the lower-T Beta shape \(3/2\), and \(E(1-U)^{-1/4}<\infty\) give \(E e^{-4b(1-V)}=O(b^{-3/2-1/4})\). These estimates treat the true joint law and require no artificial independence between \(z,V\). Finally \(b=\lambda-L\) when \(L=\lambda R\), so in the fixed compact \(L\)-interval the shape sign is eventually uniformly positive. The exact ear sector above then gives the stated negative tail sign with the native, untruncated physical weight.


## Exact signed full radial-tail coefficient

Let \(\mathcal T(M)\) denote the contribution of the original ray representation at \(w=1\) from \(\lambda\ge M\), with **all** \(R,\theta\), ray signs and native shapes integrated. Let
\[
I(L)=\int_0^{1/2}(F_\theta^3-F_{1-\theta}^3)\,
\mathbb E_Y h\!\left(1-2\theta+\sqrt{\theta(1-\theta)/L}\,Y\right)\,d\theta .
\]
Then
\[
\boxed{\quad \lim_{M\to\infty}\sqrt M\,\mathcal T(M)
 =-\frac{a}{6\pi}\int_0^\infty e^{-4L}L^{-1/2}I(L)\,dL <0.\quad}
\]
The notation \(\mathcal T\) includes the original physical dimensionless normalization \(xF_{\rm DN}\), not the raw core before \(8/189\). In particular the **whole** equality radial tail, not only the restricted scaled-\(R\) sector, approaches from the negative side with exponent \(M^{-1/2}\).

To check the limit, bound \(|\mathcal A(b)|\le C e^{2b}(1+b)^{-3/2}\) globally, from the preceding exact asymptotics and boundedness on compact \(b\). The derivative part is \(O(\lambda^{-2})\) as a radial density: \(e^{-2\lambda}e^{2\lambda R}|\mathcal A(b)|\le C(1+b)^{-3/2}\), and its normalized \(R\)-weight is proportional to \(R^{-1/2}(1-R)^4\), so the radial \(\lambda^{-1/2}\) times this integral is \(O(\lambda^{-2})\) by \((1+\lambda(1-R))^{-3/2}\le \lambda^{-3/2}(1-R)^{-3/2}\). Its integrated tail is \(O(M^{-1})\).

For the primitive, substitute \(L=\lambda R\), so \(R^{-1/2}dR=\lambda^{-1/2}L^{-1/2}dL\). The \(\tau=+\) primitive vanishes exactly. Its \(\tau=-\) paired factor is \(-2a\lambda e^{-2L}I(L)\). For \(L\le\lambda/2\), \(\lambda^{3/2} e^{-2b}|\mathcal A(b)|\) is uniformly bounded and converges pointwise to \(4/(5\sqrt\pi)\) for fixed \(L\). With the extra \(e^{-4L}\), \(L^{-1/2}\), and bounded \(I(L)\), dominated convergence applies. For \(L>\lambda/2\), the factor \(e^{-4L}\) gives an exponentially small contribution even with the coarser bound \(C\lambda^{3/2}\). The total normalized radial coefficient is therefore
\[
-\frac8{189}\frac1{\sqrt\pi}\frac{315}{256}
  \frac4{5\sqrt\pi}(2a)\int_0^\infty e^{-4L}L^{-1/2}I(L)\,dL
=-\frac{a}{12\pi}\int_0^\infty e^{-4L}L^{-1/2}I(L)\,dL.
\]
Integrating the resulting \(\lambda^{-3/2}\) density over \([M,\infty)\) gives the displayed limit. This signed tail still does not determine the total uncut amplitude; it identifies a slow negative contribution a finite-cutoff proof must account for.
