# The tuned physical DN quadratic is negative already at marker scale 128

For the same two actual DN labels and oriented normalization as MIXED_EAR_DN_TUNED_QUADRATIC_EXACT_BETA.md, \(B/x\ge128\) suffices for \(D_{\gamma_B,h_B}(x)<-2/10395\), where \(h_B(u)=B\tanh(u/B)\) and \(\gamma_B\) is the exact finite physical cusp-zero tuner. For an integrated old0 band the maximum \(x\) gives the sufficient threshold, and at the integrated cusp tuner the physical second coefficient is negative pointwise on the band (before integrating against its positive normalization). No finite positive ratio onset or global ratio sign is claimed.

Use \(\lambda=x/B\). For \(0\le s\le m=x(1-\theta)\), \(b=x\sqrt{\theta(1-\theta)/(tr)}\), and the usual \(Y\) of variance \(1/2\), boundedness of the tanh derivative and Jensen for the concave function \(\min(1,u)\) give
\[
0\le1-\mathbb E H_B(s+bY)
\le \min(1,\lambda^2[1+(8tr)^{-1}])
\le \lambda^2+\min(1,\lambda^2/(8tr)).
\]
The odd Gaussian primitive discrepancy is bounded by \(m\) times that same expression, by integrating the derivative discrepancy in \(s\) from zero. For \(r=R\sim\mathrm{Beta}(1/2,5)\) or \(r=U\sim\mathrm{Beta}(1/2,11/2)\) in the cusp law, the \(r\)-average is bounded by \(\lambda^2+2\lambda/\sqrt t\). Indeed \(\mathrm B(1/2,11/2)\ge\mathrm B(1/2,6)=512/693>1/\sqrt2\), and \(\int_0^\infty\min(1,a/r)r^{-1/2}dr=4\sqrt a\).

For \(|\gamma|\le1\), the two split-integrated prefactors satisfy
\[
\int F_\gamma^4\le A=121/80,\qquad 2|\gamma|\int (1-\theta)F_\gamma^3\le P=71/40.
\]
The second follows from \(\int(1-\theta)F_\gamma^3=1/2-\gamma/4+\gamma^2/8-\gamma^3/80\); both integrands are nonnegative apart from the factored sign of gamma.

Let \(L=40 C_{\gamma,\mathrm{lin}}\) denote the normalized linear cusp coefficient. The cusp radial law is exponential with unit scale; consequently its normalized discrepancy between finite and linear markers is bounded by
\[
E_C=(A+P)\lambda^2+2(9A/5+9P/10)\lambda=(263/80)\lambda^2+(216/25)\lambda
\]
using \(\sqrt\pi<9/5\). The derivative in gamma of that discrepancy is bounded by \(21\lambda^2+(252/5)\lambda\) from the pointwise prefactor bounds 7 and 14. Thus at \(\lambda\le1/128\), strict monotonicity and the opposite signs at \(\gamma=-1,0\) follow from their exact linear counterparts (normalized values \(-21/80,1\), derivative \(\ge1\)). In particular the finite zero is unique. At the tuner \(|L|\le E_C\); this also holds at the integrated tuner, using the maximum \(\lambda\), since \(L\) is independent of \(x\) and the common cusp weights are positive.

For the quadratic at fixed gamma, multiply by \(189/8\) to use the raw normalized expectation. The absolute weight outside \(Q_0\) is bounded by \((13/50)t^2+(21/25)t\), independently of \(R\). Define
\[
p_1=(21/25)A,\quad p_2=(13/50)A+(21/25)P,\quad p_3=(13/50)P.
\]
Then its discrepancy from the linear-marker raw quadratic is bounded by
\[
E_D=(p_1/2+3p_2/4+15p_3/8)\lambda^2+(6/5)(p_1+p_2+2p_3)\lambda.
\]
Here \(t\) has unit-scale Gamma shape \(1/2\), and its moments of orders \(k-1/2\) are \((k-1)!/\sqrt\pi\); use \(1/\sqrt\pi<3/5\).

The exact values \(C/M=17/100\), \(J/M=-7/25\) give the identity, at *any* gamma,
\[
(189/8)D_{\gamma,\mathrm{lin}}=-\frac3{55}\int F_\gamma^4-\frac9{55}L.
\]
This follows by integrating \(Q_{0,\mathrm{lin}}=F_\gamma^4+2\gamma t(1-\theta)F_\gamma^3\) in the two-scalar formula and expressing the result using \(L=\int F_\gamma^4+2\gamma\int(1-\theta)F_\gamma^3\). In particular it is unnecessary to estimate gamma displacement. Jensen gives \(\int F_\gamma^4\ge1\). At the physical tuner, the exact rational upper bounds \(E_D+(9/55)E_C<(631/100)\lambda+(346/100)\lambda^2<1/20\) for \(0<\lambda\le1/128\) imply \((189/8)D<-3/55+1/20=-1/220\). All inequalities use the actual bounded tanh and the original ungated observable.

For the integrated variant use the same scale in each of the preceding error terms and the band-wide bound on \(L\), which follows directly from the integrated cusp equation rather than from pointwise tuning.
