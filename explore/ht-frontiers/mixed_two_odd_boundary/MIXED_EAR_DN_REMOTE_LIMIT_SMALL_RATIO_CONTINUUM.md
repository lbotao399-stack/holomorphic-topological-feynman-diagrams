# Uniform positive remote limit on a small-ratio interval

For the physically tuned distant marker family, let \(A=35/1024\) and use \(G(w)=\lim_{P\to\infty}P^2xF_P(w)\) from [the exact fixed-ratio limit](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_EQUALITY_VALUE_SCALE.md). Then
\[
G(w)>A\,w^2/25\quad(0<w\le1/4).
\]
This is a continuous ratio interval, not sampled points. By the original coarea limit it gives positive actual sufficiently distant finite marker amplitudes uniformly on any closed subinterval away from \(w=0\). The separate [remote-support theorem](MIXED_EAR_DN_REMOTE_TAIL_PROFILE_SELECTION_RULE.md) supplies an explicit actual punctured near-zero interval; the limiting inequality alone does not bridge the two actual finite-width regions uniformly down to zero.

## Exact Taylor coefficients and two independent tails

In the fixed-ratio limit substitute \(b=w\beta\) and restore the old-shape phase \(e^{-2b}\) to the outer weight. This gives
\[
G(w)/A=\int_0^\infty e^{-(1+w^2)\beta}
(1/\beta-2+2w^2/3)
\left\{E_A\cosh(2w\beta c_A)-E_M[\Phi(w^2\beta/z)\cosh(2w\beta c_M)]\right\}d\beta .
\]
Here the covariance factors \(c_A,c_M\) use the native active and mixed laws, and the Wick argument \(w^2\beta/z\) is unchanged. Truncate **both** cosh expansions at \(j=J=10\) in their powers \(2j\), before any complex continuation. For each finite \(j\) the exact weighted pin law identifies the conditional entire transform \(\phi(w\sqrt{\beta X})\) integrated against \(D_j(X)=\sum_{k=0}^{2j}\binom{2j}k(-2)^k p_k(X)\), as in [the exact covariance-pin law](MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md). This identity is first applied on real \(w>0\), then analytically continued only for the finite auxiliary expression. It does not require a complex Wick transform against the unregularized original native density.

Let \(e_0=1,e_1=-2/\sqrt\pi,e_n=2e_{n-2}/n\), the Taylor coefficients of erfcx. The coefficients of \(\phi\) are \((n+1)e_n\). For \(j\ge0\), \(W_{j,0}=E_A c_A^{2j}-E_M c_M^{2j}\); for \(n>0\), \(W_{j,n}=-(n+1)e_n\int_0^1D_j(X)X^{n/2}dX\). Combine with \((-1)^m\beta^m/m!\) from \(e^{-w^2\beta}\) and the cosh coefficient \(2^{2j}\beta^{2j}/(2j)!\). At total power \(d=2j+n+2m\), set \(\sigma=2j+n/2+m\); the coefficient integral contributes \((1-2\sigma)\Gamma(\sigma)\), plus \((2/3)\Gamma(\sigma+1)\) at power \(d+2\). The only potentially singular \(\sigma=0\) term vanishes exactly by \(W_{0,0}=0\). Every odd \(n\) contributes \(1/\sqrt\pi\) canceled by its half-integer Gamma factor; hence all coefficients are rational. Constant and linear terms vanish exactly, and the normalized coefficient at order two is \(3/50\). The replay computes through degree 120 and converts the resulting degree-118 polynomial after division by \(w^2\) to exact Bernstein coefficients on \([0,1/4]\).

For real \(w\le1/4\), \(|\Phi|\le1\) and \(|c|\le1\). Both omitted cosh tails are therefore bounded by their scalar positive series. After the absolute weight \(|1/\beta-2+2w^2/3|\le1/\beta+2\) and radial integration, each order is at most \(6(2w)^{2j}\). After division by \(w^2\), its sum over \(j>J\) is at most \(24\,4^{-J}/(1-1/4)=1/32768\).

For the Taylor remainder of the finite-cosh primitive, use the complex circle \(|w|=1/2\). On that circle the elementary bound \(|\operatorname{erfc}x|\le1+2|x|e^{|x|^2}\), with \(x=w\sqrt{\beta X}\), gives \(|\phi(x)|\le3(1+\beta)^2 e^{\beta/2}\) and \(|\phi(x)-1|\le4\sqrt\beta(1+\beta)^2e^{\beta/2}\). The latter handles the canceled \(j=0\) term at \(\beta=0\). For \(j>0\) use the finite signed coefficient norm \(\sum_i |[X^i]D_j|/(i+1)\); for \(j=0\), the density \(p_0\ge0\) has unit mass. Combining with the Gaussian radial weight leaves \(e^{-\beta/4}\), and the absolute prefactor is at most \(1/\beta+3\). Consequently the replay upper bounds the full complex-circle norm through exact positive Gamma integrals, rounding half-integer \(\sqrt\pi\) upward to 2. This bound is \(M<7.60\cdot10^{20}\). Cauchy's coefficient estimate gives a remainder in the response divided by \(w^2\) at most \(32M/2^{121}<10^{-13}\) for the entire interval.

Run `node MIXED_EAR_DN_REMOTE_LIMIT_SMALL_RATIO_CONTINUUM_REPLAY.js` for the standalone rational check. The Bernstein minimum is above .04694576; deducting both independently bounded tails leaves greater than .04691525, and the checker asserts the exact lower \(1/25\). The finite physical sign statements use the existing coarea or near-zero theorems with their own scopes, not a commutation of \(P\to\infty\) and \(w\to0\).
